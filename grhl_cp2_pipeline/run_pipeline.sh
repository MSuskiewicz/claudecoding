#!/usr/bin/env bash
# Run the full GRHL/CP2 promoter motif pipeline end-to-end.
# Each step is independent and can be re-run if needed.
#
# Usage:
#   ./run_pipeline.sh            # run all steps
#   ./run_pipeline.sh --from 3   # restart from step 3

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

FROM_STEP=${2:-1}

run_step() {
    local step=$1; local label=$2; local script=$3
    if [[ $step -lt $FROM_STEP ]]; then
        echo "--- Skipping step $step ($label) ---"
        return
    fi
    echo ""
    echo "════════════════════════════════════════════════"
    echo "  STEP $step: $label"
    echo "════════════════════════════════════════════════"
    python3 "$script"
}

# Verify environment
echo "Checking Python environment …"
python3 -c "import requests" 2>/dev/null || { echo "ERROR: requests not installed"; exit 1; }

echo "Pipeline: GRHL/CP2 family promoter motif analysis"
echo "Genome: hg38  |  TFs: GRHL1, GRHL2, GRHL3, TFCP2, TFCP2L1"
echo ""

run_step 1 "Download ChIP-Atlas peaks"       01_download_chip_peaks.py
run_step 2 "Build promoter regions (GENCODE)" 02_get_promoters.py
run_step 3 "Find ChIP-bound promoters"        03_find_bound_promoters.py
run_step 4 "Download JASPAR motifs"           04_get_jaspar_motifs.py
run_step 5 "Fetch promoter sequences"         05_fetch_sequences.py
run_step 6 "Scan for motifs"                  06_scan_motifs.py
run_step 7 "Summarize results"                07_summarize_results.py

echo ""
echo "════════════════════════════════════════════════"
echo "  PIPELINE COMPLETE"
echo "  Results in: data/results/"
echo "    bound_promoters.bed   — promoters with ChIP evidence"
echo "    motif_hits.tsv        — per-position motif occurrences"
echo "    gene_hit_summary.tsv  — hit counts per gene"
echo "════════════════════════════════════════════════"
