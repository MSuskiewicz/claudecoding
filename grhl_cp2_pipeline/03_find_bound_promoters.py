"""
Step 3 – Intersect ChIP-seq peaks with promoter regions.

Identifies every promoter that overlaps at least one ChIP peak from any
GRHL/CP2 family member, using PyRanges (or a fallback pure-Python sweep
if PyRanges is not installed).

Input:  data/peaks/all_peaks_merged.bed
        data/promoters/promoters_hg38.bed
Output: data/results/bound_promoters.bed
        Columns: chr, start, end, gene_id, gene_name, strand
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import PEAK_DIR, PROMOTER_DIR, RESULT_DIR

PEAK_DIR     = Path(PEAK_DIR)
PROMOTER_DIR = Path(PROMOTER_DIR)
RESULT_DIR   = Path(RESULT_DIR)
RESULT_DIR.mkdir(parents=True, exist_ok=True)

PEAKS_FILE     = PEAK_DIR     / "all_peaks_merged.bed"
PROMOTERS_FILE = PROMOTER_DIR / "promoters_hg38.bed"
OUTPUT_FILE    = RESULT_DIR   / "bound_promoters.bed"


# ── Helpers ──────────────────────────────────────────────────────────────────

def load_bed(path: Path, ncols_min: int = 3) -> list[tuple]:
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < ncols_min:
                continue
            rows.append(tuple(parts))
    return rows


def intervals_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start < b_end and b_start < a_end


# ── PyRanges-based intersection (fast) ──────────────────────────────────────

def intersect_with_pyranges(peaks_path: Path, promoters_path: Path) -> list[tuple]:
    import pyranges as pr

    peaks     = pr.read_bed(str(peaks_path))
    promoters = pr.read_bed(str(promoters_path))

    # Rename BED6 columns so PyRanges can join
    promoters.columns = ["Chromosome", "Start", "End", "gene_id", "gene_name", "Strand"]

    hit = promoters.overlap(peaks)
    results = []
    for _, row in hit.df.iterrows():
        results.append((
            row["Chromosome"], int(row["Start"]), int(row["End"]),
            row.get("gene_id", "."), row.get("gene_name", "."), row.get("Strand", "."),
        ))
    return results


# ── Pure-Python sweep-line intersection (fallback) ───────────────────────────

def intersect_pure_python(peaks_path: Path, promoters_path: Path) -> list[tuple]:
    """
    O(N log N) coordinate-sorted sweep.  Works without any C extensions.
    """
    # Group peaks by chromosome → sorted list of (start, end)
    from collections import defaultdict
    import bisect

    peak_rows = load_bed(peaks_path, ncols_min=3)
    peaks_by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for row in peak_rows:
        chrom, start, end = row[0], int(row[1]), int(row[2])
        peaks_by_chrom[chrom].append((start, end))

    # Sort each chromosome's peak list by start
    for chrom in peaks_by_chrom:
        peaks_by_chrom[chrom].sort()

    promoter_rows = load_bed(promoters_path, ncols_min=6)
    results = []

    for row in promoter_rows:
        chrom  = row[0]
        p_start, p_end = int(row[1]), int(row[2])
        meta   = row[3:]   # gene_id, gene_name, strand

        chrom_peaks = peaks_by_chrom.get(chrom, [])
        if not chrom_peaks:
            continue

        # Binary search: find first peak whose start < p_end
        starts = [p[0] for p in chrom_peaks]
        idx = bisect.bisect_left(starts, p_end)

        # Look backwards for any peak whose end > p_start
        found = False
        for i in range(idx - 1, -1, -1):
            pk_start, pk_end = chrom_peaks[i]
            if pk_start >= p_end:
                continue
            if pk_end > p_start:
                found = True
                break
            if pk_end <= p_start:
                break  # all earlier peaks also end before p_start

        if found:
            results.append((chrom, p_start, p_end) + meta)

    return results


# ── Main ─────────────────────────────────────────────────────────────────────

def main() -> None:
    print("=== Step 3: Finding ChIP-bound promoters ===")

    for path in [PEAKS_FILE, PROMOTERS_FILE]:
        if not path.exists():
            print(f"ERROR: missing input file: {path}")
            print("       Run the previous pipeline step first.")
            sys.exit(1)

    try:
        import pyranges  # noqa: F401
        print("  Using PyRanges for intersection …")
        results = intersect_with_pyranges(PEAKS_FILE, PROMOTERS_FILE)
        method = "pyranges"
    except ImportError:
        print("  PyRanges not available; using pure-Python sweep …")
        results = intersect_pure_python(PEAKS_FILE, PROMOTERS_FILE)
        method = "pure-python"

    # De-duplicate (same promoter can be hit by multiple peaks)
    seen = set()
    unique_results = []
    for r in results:
        key = (r[0], r[1], r[2])
        if key not in seen:
            seen.add(key)
            unique_results.append(r)
    unique_results.sort(key=lambda x: (x[0], x[1]))

    with open(OUTPUT_FILE, "w") as fh:
        for row in unique_results:
            fh.write("\t".join(str(v) for v in row) + "\n")

    print(f"  Method: {method}")
    print(f"  Bound promoters: {len(unique_results):,}")
    print(f"  Output: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
