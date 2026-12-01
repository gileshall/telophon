//! Collect per-sample results into shard Parquet tables.

use std::collections::BTreeMap;
use std::sync::Arc;

use anyhow::{Context, Result, bail, ensure};
use arrow::array::{
    ArrayRef, BooleanBuilder, Float64Builder, Int64Builder, ListBuilder, NullArray, RecordBatch, StringBuilder,
    UInt64Builder,
};
use arrow::datatypes::{Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use serde_json::Value;

use crate::count::MOTIF_NAMES;
use crate::estimate::all_estimates;
use crate::scan::SampleResult;

enum Col {
    /// Type not known yet; holds the number of leading nulls.
    Unknown(usize),
    Str(StringBuilder),
    U64(UInt64Builder),
    I64(Int64Builder),
    F64(Float64Builder),
    Bool(BooleanBuilder),
    ListU64(ListBuilder<UInt64Builder>),
}

pub enum Val<'a> {
    Null,
    Str(&'a str),
    U64(u64),
    I64(i64),
    F64(f64),
    Bool(bool),
    ListU64(&'a [u64]),
}

/// Column-major table built row by row; columns appear in first-seen order and
/// absent cells are null.
#[derive(Default)]
pub struct Table {
    names: Vec<String>,
    cols: Vec<Col>,
    index: BTreeMap<String, usize>,
    rows: usize,
    row: Vec<bool>,
}

impl Col {
    fn null(&mut self) {
        match self {
            Col::Unknown(n) => *n += 1,
            Col::Str(b) => b.append_null(),
            Col::U64(b) => b.append_null(),
            Col::I64(b) => b.append_null(),
            Col::F64(b) => b.append_null(),
            Col::Bool(b) => b.append_null(),
            Col::ListU64(b) => b.append_null(),
        }
    }
}

impl Table {
    /// Table whose string columns exist even when it has no rows.
    pub fn with_string_columns(names: &[&str]) -> Self {
        let mut t = Table::default();
        for n in names {
            t.names.push(n.to_string());
            t.cols.push(Col::Str(StringBuilder::new()));
            t.row.push(false);
            t.index.insert(n.to_string(), t.cols.len() - 1);
        }
        t
    }

    pub fn set(&mut self, name: &str, v: Val) -> Result<()> {
        let i = match self.index.get(name) {
            Some(&i) => i,
            None => {
                self.names.push(name.to_string());
                self.cols.push(Col::Unknown(self.rows));
                self.row.push(false);
                self.index.insert(name.to_string(), self.cols.len() - 1);
                self.cols.len() - 1
            }
        };
        ensure!(!self.row[i], "column {name} set twice in one row");
        self.row[i] = true;
        let col = &mut self.cols[i];
        if let Col::Unknown(n) = *col {
            let mut c = match v {
                Val::Null => {
                    *col = Col::Unknown(n + 1);
                    return Ok(());
                }
                Val::Str(_) => Col::Str(StringBuilder::new()),
                Val::U64(_) => Col::U64(UInt64Builder::new()),
                Val::I64(_) => Col::I64(Int64Builder::new()),
                Val::F64(_) => Col::F64(Float64Builder::new()),
                Val::Bool(_) => Col::Bool(BooleanBuilder::new()),
                Val::ListU64(_) => Col::ListU64(ListBuilder::new(UInt64Builder::new())),
            };
            for _ in 0..n {
                c.null();
            }
            *col = c;
        }
        match (col, v) {
            (c, Val::Null) => c.null(),
            (Col::Str(b), Val::Str(s)) => b.append_value(s),
            (Col::U64(b), Val::U64(x)) => b.append_value(x),
            (Col::I64(b), Val::I64(x)) => b.append_value(x),
            (Col::I64(b), Val::U64(x)) => b.append_value(i64::try_from(x)?),
            (Col::F64(b), Val::F64(x)) => b.append_value(x),
            (Col::F64(b), Val::U64(x)) => b.append_value(x as f64),
            (Col::Bool(b), Val::Bool(x)) => b.append_value(x),
            (Col::ListU64(b), Val::ListU64(x)) => {
                b.values().append_slice(x);
                b.append(true);
            }
            _ => bail!("column {name} changes type"),
        }
        Ok(())
    }

    pub fn end_row(&mut self) {
        for (c, set) in self.cols.iter_mut().zip(self.row.iter_mut()) {
            if !*set {
                c.null();
            }
            *set = false;
        }
        self.rows += 1;
    }

    /// Flatten a JSON object into columns: nested objects become
    /// `prefix_key`, arrays of numbers become lists or `prefix_i` columns.
    pub fn set_json(&mut self, prefix: &str, v: &Value) -> Result<()> {
        match v {
            Value::Null => self.set(prefix, Val::Null),
            Value::Bool(b) => self.set(prefix, Val::Bool(*b)),
            Value::String(s) => self.set(prefix, Val::Str(s)),
            Value::Number(n) => {
                if let Some(u) = n.as_u64() {
                    self.set(prefix, Val::U64(u))
                } else if let Some(i) = n.as_i64() {
                    self.set(prefix, Val::I64(i))
                } else {
                    self.set(prefix, Val::F64(n.as_f64().context("non-finite number")?))
                }
            }
            Value::Array(a) => {
                for (i, x) in a.iter().enumerate() {
                    self.set_json(&format!("{prefix}_{i}"), x)?;
                }
                Ok(())
            }
            Value::Object(m) => {
                for (k, x) in m {
                    let name = if prefix.is_empty() { k.clone() } else { format!("{prefix}_{k}") };
                    self.set_json(&name, x)?;
                }
                Ok(())
            }
        }
    }

    pub fn finish(self) -> Result<RecordBatch> {
        let mut fields = Vec::new();
        let mut arrays: Vec<ArrayRef> = Vec::new();
        for (name, col) in self.names.into_iter().zip(self.cols) {
            let a: ArrayRef = match col {
                // Untyped all-null columns; readers promote them when merging.
                Col::Unknown(n) => Arc::new(NullArray::new(n)),
                Col::Str(mut b) => Arc::new(b.finish()),
                Col::U64(mut b) => Arc::new(b.finish()),
                Col::I64(mut b) => Arc::new(b.finish()),
                Col::F64(mut b) => Arc::new(b.finish()),
                Col::Bool(mut b) => Arc::new(b.finish()),
                Col::ListU64(mut b) => Arc::new(b.finish()),
            };
            ensure!(a.len() == self.rows, "column {name} has {} rows, table has {}", a.len(), self.rows);
            fields.push(Field::new(&name, a.data_type().clone(), true));
            arrays.push(a);
        }
        if fields.is_empty() {
            return Ok(RecordBatch::new_empty(Arc::new(Schema::empty())));
        }
        Ok(RecordBatch::try_new(Arc::new(Schema::new(fields)), arrays)?)
    }
}

pub fn to_parquet(batch: &RecordBatch) -> Result<Vec<u8>> {
    let props = WriterProperties::builder().set_compression(Compression::ZSTD(ZstdLevel::try_new(6)?)).build();
    let mut buf = Vec::new();
    let mut w = ArrowWriter::try_new(&mut buf, batch.schema(), Some(props))?;
    w.write(batch)?;
    w.close()?;
    Ok(buf)
}

#[derive(Default)]
pub struct Tables {
    pub samples: Table,
    pub estimates: Table,
    pub counts: Table,
    pub tel_locations: Table,
    pub background_slices: Table,
}

/// Run-wide settings every result in a shard must share.
#[derive(Debug, PartialEq)]
struct Config<'a> {
    schema_version: u32,
    telophon_version: &'a str,
    targets_md5: &'a str,
    background_fraction: f64,
    read_length_setting: &'a str,
}

impl Tables {
    pub fn add(&mut self, r: &SampleResult, ks: &[usize]) -> Result<()> {
        let id = r.sample_id.as_str();
        let t = &mut self.samples;
        t.set("sample_id", Val::Str(id))?;
        t.set("cram", Val::Str(&r.cram))?;
        t.set("cram_size", Val::U64(r.cram_size))?;
        t.set("telophon_version", Val::Str(&r.telophon_version))?;
        t.set("targets_md5", Val::Str(&r.targets_md5))?;
        t.set("background_fraction", Val::F64(r.background_fraction))?;
        t.set("n_read_groups", Val::U64(r.read_groups.len() as u64))?;
        let rg_samples: Vec<&str> = {
            let mut v: Vec<&str> = r.read_groups.iter().filter_map(|g| g.sample.as_deref()).collect();
            v.sort();
            v.dedup();
            v
        };
        t.set("rg_sample", Val::Str(&rg_samples.join(",")))?;
        t.set("requests", Val::U64(r.requests))?;
        t.set("read_length_setting", Val::Str(&r.read_length_setting))?;
        t.set("band_read_length", Val::U64(r.band_read_length as u64))?;
        let rl = crate::scan::read_length_summary(&r.read_lengths)?;
        t.set("modal_read_length", Val::U64(rl.modal as u64))?;
        t.set("modal_read_length_fraction", Val::F64(rl.modal_fraction))?;
        t.set("mean_read_length", Val::F64(rl.mean))?;
        t.set_json("plan", &plan_scalars(r))?;
        t.set_json("decode", &serde_json::to_value(r.decode)?)?;
        t.set_json("timing", &serde_json::to_value(&r.timing)?)?;
        t.end_row();

        for &k in ks {
            for e in all_estimates(r, k) {
                let t = &mut self.estimates;
                t.set("sample_id", Val::Str(id))?;
                let rg = r.read_groups.iter().find(|g| g.id == e.read_group);
                t.set("rg_library", rg.and_then(|g| g.library.as_deref()).map_or(Val::Null, Val::Str))?;
                t.set("rg_platform_unit", rg.and_then(|g| g.platform_unit.as_deref()).map_or(Val::Null, Val::Str))?;
                t.set_json("", &serde_json::to_value(&e)?)?;
                t.end_row();
            }
        }

        for row in &r.counts {
            let t = &mut self.counts;
            let c = &row.counts;
            t.set("sample_id", Val::Str(id))?;
            t.set("read_group", Val::Str(&row.read_group))?;
            t.set("class", Val::Str(&row.class))?;
            t.set("filter", Val::Str(&row.filter))?;
            t.set("reads", Val::U64(c.reads))?;
            t.set("bases", Val::U64(c.bases))?;
            t.set("duplicates", Val::U64(c.duplicates))?;
            t.set("no_seq", Val::U64(c.no_seq))?;
            t.set("mapq20_primary_nodup", Val::U64(c.mapq20_primary_nodup))?;
            t.set("mapq20_primary_nodup_bases", Val::U64(c.mapq20_primary_nodup_bases))?;
            t.set("cenpb_reads", Val::U64(c.cenpb_reads))?;
            for (m, h) in MOTIF_NAMES.iter().zip(&c.motif_hist) {
                t.set(&format!("{m}_hist"), Val::ListU64(h))?;
            }
            for (mi, m) in MOTIF_NAMES.iter().enumerate() {
                let v: Vec<u64> = c.motif_sum_by_tel.iter().map(|x| x[mi]).collect();
                t.set(&format!("{m}_sum_by_ttaggg"), Val::ListU64(&v))?;
            }
            t.set("gc_stock", Val::ListU64(&c.gc_stock))?;
            t.set("gc_stock_tel_gt16", Val::ListU64(&c.gc_stock_tel_gt16))?;
            t.set("gc_pct", Val::ListU64(&c.gc_pct))?;
            t.end_row();
        }

        for l in &r.tel_locations {
            let t = &mut self.tel_locations;
            t.set("sample_id", Val::Str(id))?;
            t.set("class", Val::Str(&l.class))?;
            t.set("contig", Val::Str(&l.contig))?;
            t.set("bin_start", Val::I64(l.bin_start))?;
            t.set("unmapped", Val::Bool(l.unmapped))?;
            t.set("ttaggg_hist", Val::ListU64(&l.hist))?;
            t.end_row();
        }

        for b in &r.background_slices {
            let t = &mut self.background_slices;
            t.set("sample_id", Val::Str(id))?;
            t.set("stratum", Val::Str(&b.stratum))?;
            t.set("cluster", Val::U64(b.cluster as u64))?;
            t.set("container_offset", Val::U64(b.container_offset))?;
            t.set("landmark", Val::U64(b.landmark))?;
            t.set("contig", b.contig.as_deref().map_or(Val::Null, Val::Str))?;
            t.set("start", b.start.map_or(Val::Null, Val::I64))?;
            t.set("span", b.span.map_or(Val::Null, Val::I64))?;
            t.set("bytes", Val::U64(b.bytes))?;
            t.set("ref_windows", Val::F64(b.ref_windows))?;
            t.set("ref_band_windows", Val::F64(b.ref_band_windows))?;
            t.set("records", Val::U64(b.records))?;
            t.set("gc_tel", Val::U64(b.gc_tel))?;
            t.set("gc_tel_primary", Val::U64(b.gc_tel_primary))?;
            t.set("primary_bases", Val::U64(b.primary_bases))?;
            t.set("mapq20_primary_nodup_bases", Val::U64(b.mapq20_primary_nodup_bases))?;
            t.set("ttaggg_hist", Val::ListU64(&b.tel_hist))?;
            t.set("ttaggg_hist_primary", Val::ListU64(&b.tel_hist_primary))?;
            t.set("control_hist", Val::ListU64(&b.control_hist))?;
            t.end_row();
        }
        Ok(())
    }
}

fn plan_scalars(r: &SampleResult) -> Value {
    let p = &r.plan;
    let mut m = serde_json::Map::new();
    for (k, v) in [
        ("containers_total", p.containers_total),
        ("slices_total", p.slices_total),
        ("target_slices", p.target_slices),
        ("target_slice_bytes", p.target_slice_bytes),
        ("containers_fetched", p.containers_fetched),
        ("ranges", p.ranges),
        ("bytes_fetched", p.bytes_fetched),
    ] {
        m.insert(k.to_string(), Value::from(v));
    }
    for s in &p.strata {
        m.insert(format!("{}_slices_total", s.class), Value::from(s.slices_total));
        m.insert(format!("{}_slices_sampled", s.class), Value::from(s.slices_sampled));
    }
    Value::Object(m)
}

/// Check that results share one configuration.
pub fn check_consistent(results: &[SampleResult]) -> Result<()> {
    fn cfg(r: &SampleResult) -> Config<'_> {
        Config {
            schema_version: r.schema_version,
            telophon_version: &r.telophon_version,
            targets_md5: &r.targets_md5,
            background_fraction: r.background_fraction,
            read_length_setting: &r.read_length_setting,
        }
    }
    let Some(first) = results.first() else { return Ok(()) };
    let c0 = cfg(first);
    for r in results {
        let c = cfg(r);
        ensure!(c == c0, "sample {} was scanned with {:?}, but {} with {:?}", r.sample_id, c, first.sample_id, c0);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::Array;
    use arrow::datatypes::DataType;

    #[test]
    fn table_nulls_and_types() {
        let mut t = Table::default();
        t.set("a", Val::Null).unwrap();
        t.set("b", Val::U64(1)).unwrap();
        t.end_row();
        t.set("a", Val::F64(2.5)).unwrap();
        t.set("c", Val::ListU64(&[1, 2])).unwrap();
        t.end_row();
        assert!(t.set("b", Val::Str("x")).is_err());
        let mut t2 = Table::default();
        t2.set_json("", &serde_json::json!({"x": {"y": 1}, "v": [0.5, 1.5], "n": null})).unwrap();
        t2.end_row();
        let b2 = t2.finish().unwrap();
        let names: Vec<String> = b2.schema().fields().iter().map(|f| f.name().clone()).collect();
        assert_eq!(names, vec!["n", "v_0", "v_1", "x_y"]);
        let mut t3 = Table::default();
        t3.set("a", Val::Null).unwrap();
        t3.end_row();
        t3.set("a", Val::F64(1.0)).unwrap();
        t3.end_row();
        t3.set("z", Val::Null).unwrap();
        t3.end_row();
        let b = t3.finish().unwrap();
        assert_eq!(b.column(1).data_type(), &DataType::Null);
        assert_eq!(b.column(0).data_type(), &DataType::Float64);
        assert!(b.column(0).is_null(0));
        assert!(!to_parquet(&b).unwrap().is_empty());
    }
}
