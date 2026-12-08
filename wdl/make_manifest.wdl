version 1.0

# Resolve a list of samples against a cohort CRAM manifest and write the
# manifest the other workflows take: a TSV with a header and the columns
# sample_id, cram, crai, in the order the samples were listed.
#
# The cohort manifest is a CSV with a header naming person_id, cram_uri and
# cram_index_uri. The sample list is a text file with one person_id per
# line; blank lines and a leading "person_id" header line are ignored.
#
# It fails if a listed sample is missing from the cohort manifest, appears
# in it more than once, or is listed twice.

workflow MakeManifest {
  input {
    File cram_manifest
    File samples
    String docker = "us-central1-docker.pkg.dev/broad-dsde-methods/telophon/telophon:0.1.0-a45a0b7-dirty"
  }

  call ResolveSamples {
    input:
      cram_manifest = cram_manifest,
      samples = samples,
      docker = docker
  }

  output {
    File manifest = ResolveSamples.manifest
    Int sample_count = ResolveSamples.sample_count
  }
}

task ResolveSamples {
  input {
    File cram_manifest
    File samples
    String docker
  }

  Int disk_gb = ceil(size(cram_manifest, "GB") + size(samples, "GB")) + 10

  command <<<
    set -euo pipefail
    python3 - "~{cram_manifest}" "~{samples}" <<'PY'
    import csv, sys

    cohort_path, samples_path = sys.argv[1], sys.argv[2]

    with open(samples_path) as f:
        wanted = [line.strip() for line in f if line.strip()]
    if wanted and wanted[0] == "person_id":
        wanted = wanted[1:]
    if not wanted:
        sys.exit("sample list is empty")
    seen = set()
    repeated = sorted({s for s in wanted if s in seen or seen.add(s)})
    if repeated:
        sys.exit(f"sample list repeats {len(repeated)} ids, e.g. {repeated[:10]}")

    found = {}
    ambiguous = set()
    with open(cohort_path, newline="") as f:
        reader = csv.DictReader(f)
        need = {"person_id", "cram_uri", "cram_index_uri"}
        if not need <= set(reader.fieldnames or []):
            sys.exit(f"cohort manifest header must name {sorted(need)}, got {reader.fieldnames}")
        for row in reader:
            pid = row["person_id"]
            if pid in seen:
                if pid in found:
                    ambiguous.add(pid)
                found[pid] = (row["cram_uri"], row["cram_index_uri"])

    missing = [s for s in wanted if s not in found]
    if missing:
        sys.exit(f"{len(missing)} of {len(wanted)} samples are not in the cohort manifest, e.g. {missing[:10]}")
    if ambiguous:
        sys.exit(f"{len(ambiguous)} samples have more than one row in the cohort manifest, e.g. {sorted(ambiguous)[:10]}")
    empty = [s for s in wanted if not all(found[s])]
    if empty:
        sys.exit(f"{len(empty)} samples have an empty cram_uri or cram_index_uri, e.g. {empty[:10]}")

    with open("manifest.tsv", "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "cram", "crai"])
        for s in wanted:
            w.writerow([s, *found[s]])
    with open("sample_count.txt", "w") as out:
        out.write(f"{len(wanted)}\n")
    PY
  >>>

  output {
    File manifest = "manifest.tsv"
    Int sample_count = read_int("sample_count.txt")
  }

  runtime {
    docker: docker
    cpu: 1
    memory: "4 GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 3
  }
}
