"""
Step 7 – Summarize and explore the motif scanning results.

Reads data/results/motif_hits.tsv and prints:
  - Number of bound promoters with ≥1 motif hit
  - Hit counts by motif
  - Top genes by motif hit count
  - Optionally plots a score distribution histogram (requires matplotlib)

Run at any point after step 6.
"""

import sys
from pathlib import Path
from collections import defaultdict

sys.path.insert(0, str(Path(__file__).parent))
from config import RESULT_DIR

RESULT_DIR = Path(RESULT_DIR)
HITS_FILE  = RESULT_DIR / "motif_hits.tsv"


def load_hits(path: Path) -> list[dict]:
    records = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == len(header):
                records.append(dict(zip(header, parts)))
    return records


def gene_name_from_seq_id(seq_id: str) -> str:
    # seq_id format: {gene_id}|{gene_name}|{chr}:{start}-{end}({strand})
    parts = seq_id.split("|")
    return parts[1] if len(parts) >= 2 else seq_id


def main() -> None:
    print("=== Step 7: Results summary ===\n")

    if not HITS_FILE.exists():
        print(f"ERROR: {HITS_FILE} not found. Run step 6 first.")
        sys.exit(1)

    hits = load_hits(HITS_FILE)
    print(f"Total motif hits: {len(hits):,}\n")

    # --- by motif ---
    hits_by_motif: dict[str, int] = defaultdict(int)
    for h in hits:
        key = f"{h.get('motif_id', '?')} ({h.get('motif_name', '?')})"
        hits_by_motif[key] += 1

    print("Hits per motif:")
    for motif, count in sorted(hits_by_motif.items(), key=lambda x: -x[1]):
        print(f"  {motif}: {count:,}")

    # --- by gene ---
    hits_by_gene: dict[str, int] = defaultdict(int)
    for h in hits:
        gene = gene_name_from_seq_id(h.get("seq_id", ""))
        hits_by_gene[gene] += 1

    print(f"\nPromoters with ≥1 hit: {len(hits_by_gene):,}")

    print("\nTop 20 promoters by number of motif hits:")
    for gene, count in sorted(hits_by_gene.items(), key=lambda x: -x[1])[:20]:
        print(f"  {gene}: {count}")

    # --- strand distribution ---
    strand_counts: dict[str, int] = defaultdict(int)
    for h in hits:
        strand_counts[h.get("strand", "?")] += 1
    print(f"\nHits by strand: + = {strand_counts.get('+', 0):,}  "
          f"– = {strand_counts.get('-', 0):,}")

    # --- optional histogram ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np

        scores = [float(h["score"]) for h in hits if h.get("score")]
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.hist(scores, bins=50, color="steelblue", edgecolor="white")
        ax.set_xlabel("PSSM log-odds score")
        ax.set_ylabel("Number of hits")
        ax.set_title("GRHL/CP2 motif score distribution in bound promoters")
        plot_path = RESULT_DIR / "score_distribution.png"
        fig.tight_layout()
        fig.savefig(plot_path, dpi=150)
        plt.close(fig)
        print(f"\nScore distribution plot → {plot_path}")
    except ImportError:
        print("\n(Install matplotlib to generate score distribution plot)")

    # --- write gene-level summary ---
    summary_path = RESULT_DIR / "gene_hit_summary.tsv"
    with open(summary_path, "w") as fh:
        fh.write("gene_name\tn_hits\n")
        for gene, count in sorted(hits_by_gene.items(), key=lambda x: -x[1]):
            fh.write(f"{gene}\t{count}\n")
    print(f"\nPer-gene summary → {summary_path}")


if __name__ == "__main__":
    main()
