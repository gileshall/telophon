//! Byte-range reads and small object writes over local files, HTTP(S) and GCS.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Duration;

use anyhow::{Context, Result, anyhow, bail, ensure};
use bytes::Bytes;
use reqwest::StatusCode;
use tokio::sync::{OnceCell, Semaphore};

const GCS_API: &str = "https://storage.googleapis.com/storage/v1";
const GCS_UPLOAD: &str = "https://storage.googleapis.com/upload/storage/v1";
const GCS_SCOPE: &str = "https://www.googleapis.com/auth/devstorage.read_write";

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Location {
    Local(PathBuf),
    Http(String),
    Gcs { bucket: String, object: String },
}

impl Location {
    pub fn parse(s: &str) -> Result<Self> {
        if let Some(rest) = s.strip_prefix("gs://") {
            let (bucket, object) = rest.split_once('/').unwrap_or((rest, ""));
            ensure!(!bucket.is_empty(), "no bucket in {s}");
            Ok(Location::Gcs { bucket: bucket.to_string(), object: object.to_string() })
        } else if s.starts_with("http://") || s.starts_with("https://") {
            Ok(Location::Http(s.to_string()))
        } else {
            ensure!(!s.contains("://"), "unsupported URL scheme in {s}");
            Ok(Location::Local(PathBuf::from(s)))
        }
    }

    /// Append a suffix to the path or object name (e.g. ".crai").
    pub fn with_suffix(&self, suffix: &str) -> Self {
        match self {
            Location::Local(p) => Location::Local(PathBuf::from(format!("{}{suffix}", p.display()))),
            Location::Http(u) => match u.split_once('?') {
                Some((base, q)) => Location::Http(format!("{base}{suffix}?{q}")),
                None => Location::Http(format!("{u}{suffix}")),
            },
            Location::Gcs { bucket, object } => {
                Location::Gcs { bucket: bucket.clone(), object: format!("{object}{suffix}") }
            }
        }
    }

    /// Child of a directory-like prefix.
    pub fn join(&self, name: &str) -> Self {
        match self {
            Location::Local(p) => Location::Local(p.join(name)),
            Location::Http(u) => Location::Http(format!("{}/{name}", u.trim_end_matches('/'))),
            Location::Gcs { bucket, object } => {
                let object = if object.is_empty() {
                    name.to_string()
                } else {
                    format!("{}/{name}", object.trim_end_matches('/'))
                };
                Location::Gcs { bucket: bucket.clone(), object }
            }
        }
    }
}

impl std::fmt::Display for Location {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Location::Local(p) => write!(f, "{}", p.display()),
            Location::Http(u) => write!(f, "{u}"),
            Location::Gcs { bucket, object } => write!(f, "gs://{bucket}/{object}"),
        }
    }
}

/// An object opened for ranged reads, pinned to its size (and GCS generation).
#[derive(Debug, Clone)]
pub struct Object {
    pub loc: Location,
    pub size: u64,
    generation: Option<String>,
}

#[derive(Debug, Default)]
pub struct IoStats {
    pub requests: AtomicU64,
    pub retries: AtomicU64,
    pub bytes: AtomicU64,
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize, serde::Deserialize, PartialEq)]
pub struct IoCounters {
    pub requests: u64,
    pub retries: u64,
    pub bytes: u64,
}

impl IoStats {
    pub fn snapshot(&self) -> IoCounters {
        IoCounters {
            requests: self.requests.load(Ordering::Relaxed),
            retries: self.retries.load(Ordering::Relaxed),
            bytes: self.bytes.load(Ordering::Relaxed),
        }
    }
}

pub struct IoConfig {
    /// Maximum concurrent HTTP requests across all samples.
    pub max_requests: usize,
    pub max_attempts: u32,
    /// GCS requester-pays billing project.
    pub user_project: Option<String>,
}

pub struct Io {
    client: reqwest::Client,
    auth: OnceCell<Arc<dyn gcp_auth::TokenProvider>>,
    user_project: Option<String>,
    requests: Semaphore,
    max_attempts: u32,
    pub stats: IoStats,
}

enum Failure {
    /// Worth retrying (network errors, 408, 429, 5xx, short bodies).
    Transient(anyhow::Error),
    Permanent(anyhow::Error),
}

fn transient(e: impl Into<anyhow::Error>) -> Failure {
    Failure::Transient(e.into())
}

fn permanent(e: impl Into<anyhow::Error>) -> Failure {
    Failure::Permanent(e.into())
}

impl Io {
    pub fn new(cfg: IoConfig) -> Result<Self> {
        ensure!(cfg.max_requests > 0 && cfg.max_attempts > 0, "max_requests and max_attempts must be positive");
        let client = reqwest::Client::builder()
            .connect_timeout(Duration::from_secs(20))
            .read_timeout(Duration::from_secs(60))
            .pool_max_idle_per_host(cfg.max_requests)
            .build()?;
        Ok(Self {
            client,
            auth: OnceCell::new(),
            user_project: cfg.user_project,
            requests: Semaphore::new(cfg.max_requests),
            max_attempts: cfg.max_attempts,
            stats: IoStats::default(),
        })
    }

    async fn token(&self) -> Result<String> {
        let provider = self
            .auth
            .get_or_try_init(|| async { gcp_auth::provider().await.context("finding Google credentials") })
            .await?;
        let tok = provider.token(&[GCS_SCOPE]).await.context("fetching Google access token")?;
        Ok(tok.as_str().to_string())
    }

    fn gcs_query(&self, extra: &[(&str, &str)]) -> Vec<(String, String)> {
        let mut q: Vec<(String, String)> = extra.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
        if let Some(p) = &self.user_project {
            q.push(("userProject".into(), p.clone()));
        }
        q
    }

    /// Run `attempt` with exponential backoff on transient failures.
    async fn retry<T, F, Fut>(&self, what: &str, mut attempt: F) -> Result<T>
    where
        F: FnMut() -> Fut,
        Fut: Future<Output = Result<T, Failure>>,
    {
        let mut n = 0;
        loop {
            n += 1;
            match attempt().await {
                Ok(v) => return Ok(v),
                Err(Failure::Permanent(e)) => return Err(e.context(what.to_string())),
                Err(Failure::Transient(e)) if n < self.max_attempts => {
                    self.stats.retries.fetch_add(1, Ordering::Relaxed);
                    let base = 0.5 * 2f64.powi(n as i32 - 1);
                    let delay = base.min(32.0) * (0.5 + rand::random::<f64>());
                    log::warn!("{what}: attempt {n} failed, retrying in {delay:.1}s: {e:#}");
                    tokio::time::sleep(Duration::from_secs_f64(delay)).await;
                }
                Err(Failure::Transient(e)) => return Err(e.context(format!("{what}: giving up after {n} attempts"))),
            }
        }
    }

    /// Send one request; statuses outside `ok` become failures.
    async fn send(
        &self,
        build: impl Fn() -> reqwest::RequestBuilder,
        ok: &[StatusCode],
        gcs: bool,
    ) -> Result<reqwest::Response, Failure> {
        let mut req = build();
        if gcs {
            req = req.bearer_auth(self.token().await.map_err(transient)?);
        }
        let _permit = self.requests.acquire().await.expect("semaphore closed");
        self.stats.requests.fetch_add(1, Ordering::Relaxed);
        let resp = req.send().await.map_err(transient)?;
        let st = resp.status();
        if ok.contains(&st) {
            return Ok(resp);
        }
        let body = resp.text().await.unwrap_or_else(|e| format!("<body unreadable: {e}>"));
        let err = anyhow!("HTTP {st}: {}", body.chars().take(500).collect::<String>());
        if st == StatusCode::TOO_MANY_REQUESTS || st == StatusCode::REQUEST_TIMEOUT || st.is_server_error() {
            Err(Failure::Transient(err))
        } else {
            Err(Failure::Permanent(err))
        }
    }

    pub async fn open(&self, loc: &Location) -> Result<Object> {
        match loc {
            Location::Local(p) => {
                let size = tokio::fs::metadata(p).await.with_context(|| format!("stat {}", p.display()))?.len();
                Ok(Object { loc: loc.clone(), size, generation: None })
            }
            Location::Http(url) => {
                let what = format!("size of {url}");
                let size = self
                    .retry(&what, || async {
                        let resp = self
                            .send(
                                || self.client.get(url).header("Range", "bytes=0-0"),
                                &[StatusCode::PARTIAL_CONTENT],
                                false,
                            )
                            .await?;
                        let cr = resp
                            .headers()
                            .get("content-range")
                            .and_then(|v| v.to_str().ok())
                            .map(str::to_string)
                            .ok_or_else(|| permanent(anyhow!("no Content-Range in response")))?;
                        let total = cr
                            .rsplit_once('/')
                            .and_then(|(_, t)| t.parse::<u64>().ok())
                            .ok_or_else(|| permanent(anyhow!("bad Content-Range {cr}")))?;
                        resp.bytes().await.map_err(transient)?;
                        Ok(total)
                    })
                    .await?;
                Ok(Object { loc: loc.clone(), size, generation: None })
            }
            Location::Gcs { bucket, object } => {
                let (size, generation) =
                    self.gcs_metadata(bucket, object).await?.with_context(|| format!("{loc} not found"))?;
                Ok(Object { loc: loc.clone(), size, generation: Some(generation) })
            }
        }
    }

    /// GCS object (size, generation), or None if absent.
    async fn gcs_metadata(&self, bucket: &str, object: &str) -> Result<Option<(u64, String)>> {
        let url = format!("{GCS_API}/b/{bucket}/o/{}", encode(object));
        let what = format!("metadata of gs://{bucket}/{object}");
        let q = self.gcs_query(&[("fields", "size,generation")]);
        self.retry(&what, || async {
            let resp =
                self.send(|| self.client.get(&url).query(&q), &[StatusCode::OK, StatusCode::NOT_FOUND], true).await?;
            if resp.status() == StatusCode::NOT_FOUND {
                return Ok(None);
            }
            let body = resp.bytes().await.map_err(transient)?;
            let v: serde_json::Value = serde_json::from_slice(&body).map_err(permanent)?;
            let field = |k: &str| v.get(k).and_then(|x| x.as_str()).map(str::to_string);
            let size = field("size").and_then(|s| s.parse::<u64>().ok());
            match (size, field("generation")) {
                (Some(s), Some(g)) => Ok(Some((s, g))),
                _ => Err(permanent(anyhow!("metadata missing size or generation: {v}"))),
            }
        })
        .await
    }

    /// Read `[start, end)` of an opened object.
    pub async fn read(&self, obj: &Object, start: u64, end: u64) -> Result<Bytes> {
        ensure!(start <= end && end <= obj.size, "range {start}-{end} outside {} of size {}", obj.loc, obj.size);
        if start == end {
            return Ok(Bytes::new());
        }
        let want = (end - start) as usize;
        let b = match &obj.loc {
            Location::Local(p) => {
                let p = p.clone();
                tokio::task::spawn_blocking(move || -> Result<Bytes> {
                    use std::os::unix::fs::FileExt;
                    let f = std::fs::File::open(&p).with_context(|| format!("opening {}", p.display()))?;
                    let mut buf = vec![0u8; want];
                    f.read_exact_at(&mut buf, start).with_context(|| format!("reading {}", p.display()))?;
                    Ok(Bytes::from(buf))
                })
                .await??
            }
            Location::Http(url) => {
                let what = format!("bytes {start}-{end} of {url}");
                let range = format!("bytes={}-{}", start, end - 1);
                self.retry(&what, || async {
                    let resp = self
                        .send(|| self.client.get(url).header("Range", &range), &[StatusCode::PARTIAL_CONTENT], false)
                        .await?;
                    body_exact(resp, want).await
                })
                .await?
            }
            Location::Gcs { bucket, object } => {
                let url = format!("{GCS_API}/b/{bucket}/o/{}", encode(object));
                let what = format!("bytes {start}-{end} of {}", obj.loc);
                let range = format!("bytes={}-{}", start, end - 1);
                let generation = obj.generation.as_deref().expect("GCS objects carry a generation");
                let q = self.gcs_query(&[("alt", "media"), ("generation", generation)]);
                self.retry(&what, || async {
                    let resp = self
                        .send(
                            || self.client.get(&url).query(&q).header("Range", &range),
                            &[StatusCode::PARTIAL_CONTENT],
                            true,
                        )
                        .await?;
                    body_exact(resp, want).await
                })
                .await?
            }
        };
        self.stats.bytes.fetch_add(b.len() as u64, Ordering::Relaxed);
        Ok(b)
    }

    pub async fn read_all(&self, loc: &Location) -> Result<Bytes> {
        let obj = self.open(loc).await?;
        self.read(&obj, 0, obj.size).await
    }

    pub async fn exists(&self, loc: &Location) -> Result<bool> {
        match loc {
            Location::Local(p) => Ok(tokio::fs::try_exists(p).await?),
            Location::Http(_) => bail!("existence checks are not supported over HTTP: {loc}"),
            Location::Gcs { bucket, object } => Ok(self.gcs_metadata(bucket, object).await?.is_some()),
        }
    }

    /// Write a whole object; local writes go through a temp file and rename.
    pub async fn write(&self, loc: &Location, data: Bytes, content_type: &str) -> Result<()> {
        match loc {
            Location::Local(p) => {
                if let Some(dir) = p.parent() {
                    tokio::fs::create_dir_all(dir).await?;
                }
                let tmp = PathBuf::from(format!("{}.tmp{}", p.display(), std::process::id()));
                tokio::fs::write(&tmp, &data).await.with_context(|| format!("writing {}", tmp.display()))?;
                tokio::fs::rename(&tmp, p).await.with_context(|| format!("renaming to {}", p.display()))?;
                Ok(())
            }
            Location::Http(_) => bail!("writes are not supported over HTTP: {loc}"),
            Location::Gcs { bucket, object } => {
                let url = format!("{GCS_UPLOAD}/b/{bucket}/o");
                let q = self.gcs_query(&[("uploadType", "media"), ("name", object)]);
                let what = format!("upload of {loc}");
                self.retry(&what, || async {
                    let resp = self
                        .send(
                            || self.client.post(&url).query(&q).header("Content-Type", content_type).body(data.clone()),
                            &[StatusCode::OK],
                            true,
                        )
                        .await?;
                    resp.bytes().await.map_err(transient)?;
                    Ok(())
                })
                .await?;
                self.stats.bytes.fetch_add(data.len() as u64, Ordering::Relaxed);
                Ok(())
            }
        }
    }

    /// Names (relative to `dir`) of the objects directly under a prefix.
    pub async fn list(&self, dir: &Location) -> Result<Vec<String>> {
        match dir {
            Location::Local(p) => {
                let mut out = Vec::new();
                let mut rd = match tokio::fs::read_dir(p).await {
                    Ok(rd) => rd,
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(out),
                    Err(e) => return Err(anyhow!(e).context(format!("listing {}", p.display()))),
                };
                while let Some(e) = rd.next_entry().await? {
                    if e.file_type().await?.is_file() {
                        out.push(e.file_name().to_string_lossy().to_string());
                    }
                }
                out.sort();
                Ok(out)
            }
            Location::Http(_) => bail!("listing is not supported over HTTP: {dir}"),
            Location::Gcs { bucket, object } => {
                let prefix =
                    if object.is_empty() { String::new() } else { format!("{}/", object.trim_end_matches('/')) };
                let url = format!("{GCS_API}/b/{bucket}/o");
                let mut out = Vec::new();
                let mut page: Option<String> = None;
                loop {
                    let mut extra =
                        vec![("prefix", prefix.as_str()), ("delimiter", "/"), ("fields", "items(name),nextPageToken")];
                    if let Some(t) = &page {
                        extra.push(("pageToken", t.as_str()));
                    }
                    let q = self.gcs_query(&extra);
                    let what = format!("listing {dir}");
                    let v: serde_json::Value = self
                        .retry(&what, || async {
                            let resp = self.send(|| self.client.get(&url).query(&q), &[StatusCode::OK], true).await?;
                            let body = resp.bytes().await.map_err(transient)?;
                            serde_json::from_slice(&body).map_err(permanent)
                        })
                        .await?;
                    if let Some(items) = v.get("items").and_then(|i| i.as_array()) {
                        for it in items {
                            let name = it.get("name").and_then(|n| n.as_str()).context("list item without name")?;
                            out.push(name[prefix.len()..].to_string());
                        }
                    }
                    match v.get("nextPageToken").and_then(|t| t.as_str()) {
                        Some(t) => page = Some(t.to_string()),
                        None => break,
                    }
                }
                out.sort();
                Ok(out)
            }
        }
    }
}

async fn body_exact(resp: reqwest::Response, want: usize) -> Result<Bytes, Failure> {
    let b = resp.bytes().await.map_err(transient)?;
    if b.len() != want {
        return Err(transient(anyhow!("body has {} bytes, expected {}", b.len(), want)));
    }
    Ok(b)
}

/// Percent-encode a GCS object name for a URL path segment.
fn encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn locations() {
        assert_eq!(
            Location::parse("gs://b/x/y.cram").unwrap().with_suffix(".crai"),
            Location::Gcs { bucket: "b".into(), object: "x/y.cram.crai".into() }
        );
        assert_eq!(Location::parse("gs://b").unwrap().join("s.json").to_string(), "gs://b/s.json");
        assert_eq!(Location::parse("gs://b/out/").unwrap().join("s.json").to_string(), "gs://b/out/s.json");
        assert_eq!(
            Location::parse("https://h/a.cram?sig=1").unwrap().with_suffix(".crai").to_string(),
            "https://h/a.cram.crai?sig=1"
        );
        assert!(Location::parse("s3://b/k").is_err());
        assert_eq!(encode("a/b c+d"), "a%2Fb%20c%2Bd");
    }
}
