"""
Step 5 – Retrieve DNA sequences for bound promoter regions.

Two modes (chosen automatically):
  A. Local genome FASTA  –  fast, requires hg38.fa indexed with samtools faidx
                             or pyfaidx.  Set GENOME_FASTA in config.py.
  B. Ensembl REST API    –  no genome download needed; rate-limited to
                             ~15 req/s so can be slow for large sets.
                             Processes in batches of 50 regions.

Output: data/sequences/bound_promoters.fa  (multi-FASTA)
        Each record: >{gene_id}|{gene_name}|{chr}:{start}-{end}({strand})
"""

import sys
import time
import requests
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import GENOME_FASTA, RESULT_DIR, SEQUENCE_DIR

RESULT_DIR   = Path(RESULT_DIR)
SEQUENCE_DIR = Path(SEQUENCE_DIR)
SEQUENCE_DIR.mkdir(parents=True, exist_ok=True)

BOUND_PROMOTERS = RESULT_DIR / "bound_promoters.bed"
OUTPUT_FASTA    = SEQUENCE_DIR / "bound_promoters.fa"

ENSEMBL_REST = "https://rest.ensembl.org"
ENSEMBL_BATCH_SIZE = 50         # max regions per POST request
ENSEMBL_RATE_SLEEP = 0.07       # seconds between requests (~15/s)


# ── Record dataclass ─────────────────────────────────────────────────────────

class Region:
    __slots__ = ("chrom", "start", "end", "gene_id", "gene_name", "strand")

    def __init__(self, chrom, start, end, gene_id, gene_name, strand):
        self.chrom     = chrom
        self.start     = int(start)
        self.end       = int(end)
        self.gene_id   = gene_id
        self.gene_name = gene_name
        self.strand    = strand

    @property
    def fasta_id(self) -> str:
        return f"{self.gene_id}|{self.gene_name}|{self.chrom}:{self.start}-{self.end}({self.strand})"

    @property
    def ensembl_region(self) -> str:
        # Ensembl uses 1-based, inclusive coordinates
        strand_flag = 1 if self.strand == "+" else -1
        return f"{self.chrom}:{self.start + 1}..{self.end}:{strand_flag}"


def load_bound_promoters(path: Path) -> list[Region]:
    regions = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            regions.append(Region(*parts[:6]))
    return regions


# ── Mode A: local FASTA via pyfaidx ─────────────────────────────────────────

def fetch_sequences_local(regions: list[Region], genome_fa: str) -> list[tuple[str, str]]:
    from pyfaidx import Fasta
    genome = Fasta(genome_fa, sequence_always_upper=True)
    results = []
    for reg in regions:
        chrom = reg.chrom
        # pyfaidx uses 0-based half-open intervals
        try:
            seq = str(genome[chrom][reg.start:reg.end])
        except KeyError:
            # try without 'chr' prefix or with it
            alt = chrom.lstrip("chr") if chrom.startswith("chr") else f"chr{chrom}"
            try:
                seq = str(genome[alt][reg.start:reg.end])
            except KeyError:
                print(f"  WARNING: {chrom} not in genome FASTA — skipping {reg.gene_name}")
                continue
        if reg.strand == "-":
            seq = reverse_complement(seq)
        results.append((reg.fasta_id, seq))
    return results


# ── Mode B: Ensembl REST API ─────────────────────────────────────────────────

def fetch_sequences_ensembl(regions: list[Region]) -> list[tuple[str, str]]:
    results = []
    total = len(regions)

    for batch_start in range(0, total, ENSEMBL_BATCH_SIZE):
        batch = regions[batch_start : batch_start + ENSEMBL_BATCH_SIZE]
        print(f"  Fetching {batch_start + 1}–{min(batch_start + ENSEMBL_BATCH_SIZE, total)} / {total} …",
              end=" ", flush=True)

        payload = {"regions": [r.ensembl_region for r in batch]}
        try:
            resp = requests.post(
                f"{ENSEMBL_REST}/sequence/region/human",
                json=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
                timeout=60,
            )
            resp.raise_for_status()
            seqs = resp.json()   # list of {seq: "...", ...}
        except requests.RequestException as exc:
            print(f"FAILED ({exc}) — skipping batch")
            time.sleep(5)
            continue

        for reg, item in zip(batch, seqs):
            seq = item.get("seq", "")
            if reg.strand == "-" and "reverse_complement" not in item.get("desc", ""):
                seq = reverse_complement(seq)
            results.append((reg.fasta_id, seq))

        print("OK")
        time.sleep(ENSEMBL_RATE_SLEEP)

    return results


# ── Utility ──────────────────────────────────────────────────────────────────

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def write_fasta(records: list[tuple[str, str]], path: Path) -> None:
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


# ── Main ─────────────────────────────────────────────────────────────────────

def main() -> None:
    print("=== Step 5: Fetching promoter sequences ===")

    if not BOUND_PROMOTERS.exists():
        print(f"ERROR: {BOUND_PROMOTERS} not found. Run step 3 first.")
        sys.exit(1)

    regions = load_bound_promoters(BOUND_PROMOTERS)
    print(f"  Loaded {len(regions):,} bound promoters")

    if GENOME_FASTA:
        print(f"  Mode A: local genome FASTA ({GENOME_FASTA})")
        try:
            records = fetch_sequences_local(regions, GENOME_FASTA)
        except ImportError:
            print("  pyfaidx not installed (`pip install pyfaidx`); falling back to Ensembl API")
            records = fetch_sequences_ensembl(regions)
    else:
        print("  Mode B: Ensembl REST API (set GENOME_FASTA in config.py for faster local mode)")
        print("  NOTE: For >5,000 regions this may take 10–30 min due to rate limiting.")
        print("        Consider downloading hg38.fa instead:")
        print("          wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz")
        print("          gunzip hg38.fa.gz && samtools faidx hg38.fa")
        print("        Then set GENOME_FASTA = '/path/to/hg38.fa' in config.py")
        records = fetch_sequences_ensembl(regions)

    write_fasta(records, OUTPUT_FASTA)
    print(f"\n  Sequences written: {len(records):,}")
    print(f"  Output FASTA: {OUTPUT_FASTA}")


if __name__ == "__main__":
    main()
