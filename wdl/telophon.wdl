version 1.0

# Targeted TelSeq over a cohort of indexed CRAMs.
#
# The manifest is a TSV with a header naming sample_id and cram, and
# optionally crai (default <cram>.crai). It is split into shards; each shard
# scans its samples on one VM, writing <sample_id>.json (or
# <sample_id>.error.json) under <results_prefix>/samples/<shard>/ as each
# finishes, so a preempted or rerun shard only scans what is missing. Each
# shard then assembles its results into Parquet tables.

workflow Telophon {
  input {
    File manifest
    # gs:// prefix for per-sample results; must be writable by the workflow
    # service account. Reusing a prefix resumes a previous run.
    String results_prefix
    Int shard_size = 1500

    File ref_fasta
    File ref_fasta_fai
    File targets_bed
    # From `telophon band-table` on ref_fasta.
    File band_table

    Float background_fraction = 0.01
    String ks = "7,10"
    # "auto" (each sample's modal read length) or an integer that every
    # sample must match.
    String read_length = "auto"
    # Billing project for requester-pays buckets.
    String? user_project
    # When true, shards whose scan finished with some samples failed still
    # assemble; the failures are listed in errors.parquet.
    Boolean allow_failed_samples = false
    # When true, a shard with failed samples exits with a status naming the
    # cause (see `telophon scan --help`) instead of 3.
    Boolean diagnostic_exit = false

    String docker = "us-central1-docker.pkg.dev/broad-dsde-methods/telophon/telophon:0.1.0-78a21fb"
    Int scan_cpu = 16
    Int scan_memory_gb = 32
    Int samples_in_flight = 32
    Int max_requests = 256
    Int preemptible = 3
    Int max_retries = 1
  }

  call SplitManifest {
    input:
      manifest = manifest,
      shard_size = shard_size,
      docker = docker
  }

  scatter (shard in SplitManifest.shards) {
    call ScanShard {
      input:
        manifest = shard,
        results_prefix = results_prefix,
        ref_fasta = ref_fasta,
        ref_fasta_fai = ref_fasta_fai,
        targets_bed = targets_bed,
        band_table = band_table,
        background_fraction = background_fraction,
        ks = ks,
        read_length = read_length,
        user_project = user_project,
        allow_failed_samples = allow_failed_samples,
        diagnostic_exit = diagnostic_exit,
        docker = docker,
        cpu = scan_cpu,
        memory_gb = scan_memory_gb,
        samples_in_flight = samples_in_flight,
        max_requests = max_requests,
        preemptible = preemptible,
        max_retries = max_retries
    }
  }

  output {
    Array[File] shard_tables = flatten(ScanShard.tables)
    Array[Int] shard_failed = ScanShard.failed
    Array[File] shard_errors = ScanShard.errors
  }
}

task SplitManifest {
  input {
    File manifest
    Int shard_size
    String docker
  }

  command <<<
    set -euo pipefail
    python3 - <<'PY'
    import csv, sys
    with open("~{manifest}", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    header, body = rows[0], [r for r in rows[1:] if r]
    if "sample_id" not in header or "cram" not in header:
        sys.exit(f"manifest header must name sample_id and cram, got {header}")
    if not body:
        sys.exit("manifest has no samples")
    ids = [r[header.index("sample_id")] for r in body]
    if len(set(ids)) != len(ids):
        sys.exit("manifest has duplicate sample_id values")
    size = ~{shard_size}
    for i in range(0, len(body), size):
        with open(f"shard_{i // size:05d}.tsv", "w", newline="") as out:
            w = csv.writer(out, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(body[i:i + size])
    PY
  >>>

  output {
    Array[File] shards = glob("shard_*.tsv")
  }

  runtime {
    docker: docker
    cpu: 1
    memory: "4 GB"
    disks: "local-disk 10 HDD"
    preemptible: 3
  }
}

task ScanShard {
  input {
    File manifest
    String results_prefix
    File ref_fasta
    File ref_fasta_fai
    File targets_bed
    File band_table
    Float background_fraction
    # Decode every slice; used for validation.
    Boolean full = false
    String ks
    String read_length
    String? user_project
    Boolean allow_failed_samples
    Boolean diagnostic_exit
    String docker
    Int cpu
    Int memory_gb
    Int samples_in_flight
    Int max_requests
    Int preemptible
    Int max_retries
  }

  String shard = basename(manifest, ".tsv")
  Int disk_gb = ceil(size(ref_fasta, "GB")) + 20

  command <<<
    set -euo pipefail
    export RUST_LOG="${RUST_LOG:-info}"
    results="~{sub(results_prefix, "/+$", "")}/samples/~{shard}/"
    # The FASTA index must sit next to the FASTA.
    ln -s "~{ref_fasta}" ref.fa
    ln -s "~{ref_fasta_fai}" ref.fa.fai

    rc=0
    telophon scan \
      --manifest "~{manifest}" \
      --fasta ref.fa \
      --targets "~{targets_bed}" \
      --band-table "~{band_table}" \
      --out "$results" \
      ~{if full then "--full" else "--background-fraction ~{background_fraction}"} \
      --read-length ~{read_length} \
      --samples-in-flight ~{samples_in_flight} \
      --max-requests ~{max_requests} \
      --errors-out scan_errors.tsv \
      ~{if diagnostic_exit then "--diagnostic-exit" else ""} \
      ~{"--user-project " + user_project} \
      || rc=$?
    # A non-empty error file: every sample was attempted and some failed.
    if [ "$rc" -ne 0 ] && [ -s scan_errors.tsv ] && [ "~{allow_failed_samples}" = "true" ]; then
      echo "scan finished with failed samples; continuing" >&2
    elif [ "$rc" -ne 0 ]; then
      exit "$rc"
    fi

    mkdir tables
    telophon assemble \
      --results "$results" \
      --manifest "~{manifest}" \
      --out tables \
      --name "~{shard}" \
      --k "~{ks}" \
      ~{"--user-project " + user_project} \
      2>&1 | tee assemble.log >&2
    sed -n 's/^\([0-9]*\) samples assembled, \([0-9]*\) failed$/\2/p' assemble.log > failed.txt
    [ -s failed.txt ]
  >>>

  output {
    Array[File] tables = glob("tables/*.parquet")
    Int failed = read_int("failed.txt")
    File errors = "scan_errors.tsv"
  }

  runtime {
    docker: docker
    cpu: cpu
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    preemptible: preemptible
    maxRetries: max_retries
  }
}
