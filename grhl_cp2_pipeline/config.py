"""
Central configuration for the GRHL/CP2 promoter motif pipeline.
Edit these values to adjust the analysis scope and thresholds.
"""

# ── TF family members to query ────────────────────────────────────────────────
# Keys are canonical gene symbols; values are aliases used in ChIP-Atlas/JASPAR.
TF_FAMILY = {
    "GRHL1":   ["GRHL1"],
    "GRHL2":   ["GRHL2"],
    "GRHL3":   ["GRHL3"],
    "TFCP2":   ["TFCP2", "CP2"],
    "TFCP2L1": ["TFCP2L1"],
}

# ── Genome assembly ──────────────────────────────────────────────────────────
ASSEMBLY = "hg38"

# ── Promoter window (bp relative to TSS) ────────────────────────────────────
PROMOTER_UPSTREAM   = 2000   # upstream of TSS
PROMOTER_DOWNSTREAM =  500   # downstream of TSS

# ── ChIP-Atlas peak quality threshold ────────────────────────────────────────
# Peaks are called at q-value < 10^-CHIP_THRESHOLD.
# 5 is permissive; 10 is stringent.
CHIP_THRESHOLD = 5

# ── Motif scanning ───────────────────────────────────────────────────────────
MOTIF_PVALUE = 1e-4     # p-value threshold for reporting a motif hit
BACKGROUND_GC = 0.41    # hg38 average GC content (used for background model)

# ── Paths ────────────────────────────────────────────────────────────────────
PEAK_DIR      = "data/peaks"
PROMOTER_DIR  = "data/promoters"
MOTIF_DIR     = "data/motifs"
SEQUENCE_DIR  = "data/sequences"
RESULT_DIR    = "data/results"

# ── Optional: path to a locally downloaded hg38 FASTA ────────────────────────
# If set, sequences are extracted locally (fast).
# If None, sequences are fetched from the Ensembl REST API (slow but no download).
GENOME_FASTA = None   # e.g. "/data/genomes/hg38/hg38.fa"

# ── Gencode annotation release ───────────────────────────────────────────────
GENCODE_RELEASE = "44"
