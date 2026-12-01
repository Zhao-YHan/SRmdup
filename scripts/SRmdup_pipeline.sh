#!/usr/bin/env bash
set -euo pipefail

# Usage:
# bash scripts/SRmdup_pipeline.sh INPUT_BAM SAMPLE_NAME [OUTDIR] [THREADS]

# Example:
# bash scripts/SRmdup_pipeline.sh examples/example.bam EXAMPLE property_out 4

# Optional arguments after OUTDIR and THREADS: --eps --families-tsv --keep-intermediates

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 INPUT_BAM SAMPLE_NAME [OUTDIR] [THREADS] [--eps] [--families-tsv] [--keep-intermediates]"
  if [[ ${1:-} == --help ]]; then exit 0; fi
  exit 1
fi

INPUT_BAM="$1"
SAMPLE_NAME="$2"
OUTDIR="${3:-property_out}"
THREADS="${4:-4}"

mkdir -p "$OUTDIR"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRMDUP_PY="$SCRIPT_DIR/SRmdup.py"
READS_LEN_PY="$SCRIPT_DIR/Read_lengths.py"
PLOT_R="$SCRIPT_DIR/Properties_plot.R"

# -------- output files --------
AFTER_BAM="$OUTDIR/${SAMPLE_NAME}.after.bam"
STATS_TSV="$OUTDIR/stats.tsv"

# -------- temporary files --------
WORKDIR="$(mktemp -d)"
trap 'rm -rf -- "$WORKDIR"' EXIT

READS_BEFORE_TSV="$WORKDIR/read_lengths.before.tsv"
READS_AFTER_TSV="$WORKDIR/read_lengths.after.tsv"
COV_BEFORE_TSV="$WORKDIR/reads_coverage.before.tsv"
COV_AFTER_TSV="$WORKDIR/reads_coverage.after.tsv"

# -------- optional outputs --------
FAMILY_ARGS=()
PLOT_ARGS=()
KEEP_INTERMEDIATES=0
for opt in "${@:5}"; do
  case "$opt" in
    --families-tsv) FAMILY_ARGS=(--families-tsv "$OUTDIR/families.tsv") ;;
    --eps) PLOT_ARGS=(--eps) ;;
    --keep-intermediates) KEEP_INTERMEDIATES=1 ;;
    *) echo "Unknown option: $opt" >&2; exit 1 ;;
  esac
done

if [[ "$INPUT_BAM" -ef "$AFTER_BAM" ]]; then
  echo "Input and output BAM must be different." >&2
  exit 1
fi

echo "[1/4] Run duplicate filtering"
python3 "$SRMDUP_PY" \
  --bam "$INPUT_BAM" \
  --out-bam "$AFTER_BAM" \
  --stats-tsv "$STATS_TSV" \
  --tmp-dir "$WORKDIR/dedup" \
  --read-threads "$THREADS" \
  --write-threads "$THREADS" \
  "${FAMILY_ARGS[@]}"

echo "[2/4] Extract read lengths (before/after)"
python3 "$READS_LEN_PY" "$INPUT_BAM" "$READS_BEFORE_TSV"
python3 "$READS_LEN_PY" "$AFTER_BAM" "$READS_AFTER_TSV"

echo "[3/4] Calculate depth (before/after)"
samtools depth -@ "$THREADS"  "$INPUT_BAM" > "$COV_BEFORE_TSV"
samtools depth -@ "$THREADS"  "$AFTER_BAM" > "$COV_AFTER_TSV"

echo "[4/4] Draw a plot"
cp "$STATS_TSV" "$WORKDIR/stats.tsv"
Rscript "$PLOT_R" \
  --sample_label "$SAMPLE_NAME" \
  --qc_dir "$WORKDIR" \
  --out_dir "$OUTDIR" \
  --out_prefix "$SAMPLE_NAME" \
  "${PLOT_ARGS[@]}"

if [[ "$KEEP_INTERMEDIATES" == 1 ]]; then
  cp "$READS_BEFORE_TSV" "$READS_AFTER_TSV" "$COV_BEFORE_TSV" "$COV_AFTER_TSV" "$OUTDIR/"
fi

echo "All done."
echo "Before BAM : $INPUT_BAM"
echo "After BAM  : $AFTER_BAM"
echo "Stats TSV  : $STATS_TSV"
echo "Output dir : $OUTDIR"
