#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 ENTEx_bam_manifest.tsv annotation.bed12 [output_dir]" >&2
  echo "Example: THREADS=8 JOBS=2 $0 reviewer4_qc_analysis/ENTEx_bam_manifest.tsv annotation/gencode.v19.basic.bed12 reviewer4_qc_analysis/ENTEx_recomputed_qc" >&2
  exit 1
fi

manifest="$1"
bed12="$2"
outdir="${3:-reviewer4_qc_analysis/ENTEx_recomputed_qc}"
threads="${THREADS:-8}"
jobs="${JOBS:-2}"

if ! [[ "$jobs" =~ ^[1-9][0-9]*$ && "$threads" =~ ^[1-9][0-9]*$ ]]; then
  echo "JOBS and THREADS must be positive integers." >&2
  exit 1
fi

command -v curl >/dev/null
command -v samtools >/dev/null
command -v read_distribution.py >/dev/null
command -v infer_experiment.py >/dev/null

mkdir -p \
  "$outdir/bam" \
  "$outdir/samtools/flagstat" \
  "$outdir/samtools/stats" \
  "$outdir/samtools/idxstats" \
  "$outdir/samtools/quickcheck" \
  "$outdir/rseqc/read_distribution" \
  "$outdir/rseqc/infer_experiment" \
  "$outdir/logs"

process_sample() {
  local sample="$1"
  local file_name="$2"
  local file_link="$3"
  local bam="$outdir/bam/$file_name"
  local log="$outdir/logs/${sample}.log"

  {
    echo "[$(date)] Start $sample"

    if [[ ! -s "$bam" ]]; then
      curl --fail --location --retry 5 --retry-delay 10 -C - -o "${bam}.part" "$file_link"
      mv "${bam}.part" "$bam"
    else
      echo "BAM exists, skipping download: $bam"
    fi

    if samtools quickcheck "$bam"; then
      echo "PASS" > "$outdir/samtools/quickcheck/${sample}.quickcheck.txt"
    else
      echo "FAIL" > "$outdir/samtools/quickcheck/${sample}.quickcheck.txt"
      echo "quickcheck failed for $sample" >&2
      return 1
    fi

    if [[ ! -s "${bam}.bai" && ! -s "${bam%.bam}.bai" ]]; then
      samtools index -@ "$threads" "$bam"
    fi

    samtools flagstat -@ "$threads" "$bam" > "$outdir/samtools/flagstat/${sample}.flagstat.txt"
    samtools stats -@ "$threads" "$bam" > "$outdir/samtools/stats/${sample}.stats.txt"
    samtools idxstats "$bam" > "$outdir/samtools/idxstats/${sample}.idxstats.txt"

    read_distribution.py \
      -i "$bam" \
      -r "$bed12" \
      > "$outdir/rseqc/read_distribution/${sample}.read_distribution.txt" \
      2> "$outdir/rseqc/read_distribution/${sample}.read_distribution.err"

    infer_experiment.py \
      -i "$bam" \
      -r "$bed12" \
      > "$outdir/rseqc/infer_experiment/${sample}.infer_experiment.txt" \
      2> "$outdir/rseqc/infer_experiment/${sample}.infer_experiment.err"

    echo "[$(date)] Done $sample"
  } &> "$log"
}

# Bash 3.2 (included with macOS) can wait for individual process IDs.
pids=()
failed=0
wait_for_batch() {
  local pid
  for pid in "${pids[@]}"; do
    if ! wait "$pid"; then
      failed=1
    fi
  done
  pids=()
}

while IFS=$'\t' read -r sample file_name file_link rest; do
  [[ "$sample" == "sample" ]] && continue
  process_sample "$sample" "$file_name" "$file_link" &
  pids+=("$!")
  if [[ "${#pids[@]}" -ge "$jobs" ]]; then
    wait_for_batch
  fi
done < "$manifest"

if (( ${#pids[@]} )); then
  wait_for_batch
fi
if (( failed )); then
  echo "One or more ENTEx samples failed. See $outdir/logs/." >&2
  exit 1
fi
echo "All ENTEx BAM QC jobs finished in: $outdir"
