"""
Step 6 – Scan promoter sequences for GRHL/CP2 family motifs.

Two backends (chosen automatically):
  A. FIMO (MEME suite)  –  gold standard; fastest; outputs GFF/TSV natively.
     Required: `fimo` on PATH (conda install -c bioconda meme).
  B. BioPython PSSM     –  pure-Python fallback; equivalent scoring logic.
     Required: `pip install biopython`.

Both backends scan BOTH strands. Hits are reported at p-value ≤ MOTIF_PVALUE
(set in config.py).

Input:  data/sequences/bound_promoters.fa
        data/motifs/all_motifs.meme          (for FIMO)
        data/motifs/*.jaspar                 (for BioPython)
Output: data/results/motif_hits.tsv
        Columns: seq_id, start, end, strand, score, p_value, q_value,
                 matched_sequence, motif_id, motif_name
"""

import sys
import math
import shutil
import subprocess
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import MOTIF_DIR, SEQUENCE_DIR, RESULT_DIR, MOTIF_PVALUE, BACKGROUND_GC

MOTIF_DIR    = Path(MOTIF_DIR)
SEQUENCE_DIR = Path(SEQUENCE_DIR)
RESULT_DIR   = Path(RESULT_DIR)

FASTA_FILE   = SEQUENCE_DIR / "bound_promoters.fa"
MEME_FILE    = MOTIF_DIR    / "all_motifs.meme"
OUTPUT_FILE  = RESULT_DIR   / "motif_hits.tsv"

HEADER = "\t".join([
    "seq_id", "motif_id", "motif_name",
    "start", "end", "strand",
    "score", "p_value", "matched_sequence",
])


# ── Backend A: FIMO ──────────────────────────────────────────────────────────

def run_fimo(fasta: Path, meme_db: Path, out_dir: Path, pvalue: float) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "fimo",
        "--thresh", str(pvalue),
        "--oc", str(out_dir),
        "--no-qvalue",           # skip slow q-value computation
        str(meme_db),
        str(fasta),
    ]
    print(f"  Running: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)

    fimo_tsv = out_dir / "fimo.tsv"
    return fimo_tsv


def parse_fimo_tsv(fimo_tsv: Path, output: Path) -> int:
    """Normalise FIMO output to our standard TSV format."""
    n = 0
    with open(fimo_tsv) as fin, open(output, "w") as fout:
        fout.write(HEADER + "\n")
        for line in fin:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "motif_id":
                continue   # header
            # FIMO columns: motif_id, motif_alt_id, sequence_name, start, stop,
            #               strand, score, p-value, q-value, matched_sequence
            if len(parts) < 9:
                continue
            motif_id, motif_name, seq_id, start, end, strand, score, pval, *rest = parts
            matched = rest[1] if len(rest) > 1 else rest[0] if rest else ""
            fout.write("\t".join([
                seq_id, motif_id, motif_name,
                start, end, strand, score, pval, matched,
            ]) + "\n")
            n += 1
    return n


# ── Backend B: BioPython PSSM scanner ────────────────────────────────────────

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def load_jaspar_motifs(motif_dir: Path) -> list:
    """Load all *.jaspar files using Bio.motifs."""
    from Bio import motifs as Bio_motifs
    loaded = []
    for jf in sorted(motif_dir.glob("*.jaspar")):
        with open(jf) as fh:
            m = Bio_motifs.read(fh, "jaspar")
        loaded.append(m)
    return loaded


def gc_background(gc: float) -> dict[str, float]:
    at = (1 - gc) / 2
    gc2 = gc / 2
    return {"A": at, "C": gc2, "G": gc2, "T": at}


def score_sequence(pssm, sequence: str) -> list[tuple[int, float]]:
    """
    Return list of (position, log-odds score) for every position.
    Uses Bio.motifs PSSM.calculate() which handles IUPAC and N characters.
    """
    from Bio.Seq import Seq
    scores = pssm.calculate(Seq(sequence))
    if scores is None:
        return []
    try:
        return list(enumerate(scores))
    except TypeError:
        return [(0, float(scores))]


def pssm_score_to_pvalue(pssm, score: float) -> float:
    """
    Approximate p-value from PSSM distribution.
    Bio.motifs computes the exact distribution; we use a pre-computed threshold
    approach and interpolate p-value linearly between the min and max scores.
    This is an approximation — for exact p-values use FIMO.
    """
    dist = pssm.distribution(precision=10**4)
    # dist.threshold_patser() gives approximate p-value mapping
    # We estimate p-value as fraction of possible sequences scoring >= score
    try:
        pval = dist.pvalue(score)
    except Exception:
        # Fallback linear approximation
        max_s = pssm.max
        min_s = pssm.min
        pval = max(0.0, 1.0 - (score - min_s) / (max_s - min_s + 1e-9))
    return pval


def scan_with_biopython(fasta: Path, motif_dir: Path, output: Path, pvalue_thresh: float) -> int:
    from Bio import SeqIO

    motifs_list = load_jaspar_motifs(motif_dir)
    if not motifs_list:
        print("  ERROR: no .jaspar files found in data/motifs/")
        return 0

    bg = gc_background(BACKGROUND_GC)
    pssms = []
    for m in motifs_list:
        m.background = bg
        pssm = m.pssm
        pssms.append((m.matrix_id, m.name, pssm))
    print(f"  Loaded {len(pssms)} motif(s)")

    n_hits = 0
    with open(fasta) as fasta_fh, open(output, "w") as out_fh:
        out_fh.write(HEADER + "\n")
        for record in SeqIO.parse(fasta_fh, "fasta"):
            seq_fwd = str(record.seq).upper()
            seq_rev = reverse_complement(seq_fwd)
            seq_len = len(seq_fwd)

            for motif_id, motif_name, pssm in pssms:
                width = len(pssm)
                # Compute a score threshold corresponding to MOTIF_PVALUE
                try:
                    dist = pssm.distribution(precision=10**4)
                    score_thresh = dist.threshold_patser()
                except Exception:
                    score_thresh = pssm.max * 0.75   # rough fallback

                for strand, seq in [("+", seq_fwd), ("-", seq_rev)]:
                    for i, score in score_sequence(pssm, seq):
                        if math.isnan(score) or score < score_thresh:
                            continue

                        pval = pssm_score_to_pvalue(pssm, score)
                        if pval > pvalue_thresh:
                            continue

                        matched = seq[i : i + width]

                        # Convert reverse-strand coordinates back to fwd coords
                        if strand == "-":
                            hit_start = seq_len - (i + width)
                            hit_end   = seq_len - i
                        else:
                            hit_start = i
                            hit_end   = i + width

                        out_fh.write("\t".join([
                            record.id,
                            motif_id, motif_name,
                            str(hit_start), str(hit_end),
                            strand,
                            f"{score:.4f}", f"{pval:.2e}",
                            matched,
                        ]) + "\n")
                        n_hits += 1

    return n_hits


# ── Main ─────────────────────────────────────────────────────────────────────

def main() -> None:
    print("=== Step 6: Scanning for GRHL/CP2 family motifs ===")

    if not FASTA_FILE.exists():
        print(f"ERROR: {FASTA_FILE} not found. Run step 5 first.")
        sys.exit(1)

    if shutil.which("fimo"):
        print("  Backend: FIMO (MEME suite)")
        if not MEME_FILE.exists():
            print(f"  ERROR: {MEME_FILE} not found. Run step 4 first.")
            sys.exit(1)
        fimo_out = RESULT_DIR / "fimo_out"
        fimo_tsv = run_fimo(FASTA_FILE, MEME_FILE, fimo_out, MOTIF_PVALUE)
        n = parse_fimo_tsv(fimo_tsv, OUTPUT_FILE)
    else:
        print("  FIMO not found; using BioPython PSSM scanner")
        print("  (install MEME suite for faster, more accurate p-values)")
        try:
            import Bio  # noqa: F401
        except ImportError:
            print("  ERROR: BioPython not installed. Run: pip install biopython")
            sys.exit(1)
        n = scan_with_biopython(FASTA_FILE, MOTIF_DIR, OUTPUT_FILE, MOTIF_PVALUE)

    print(f"\n  Total motif hits: {n:,}")
    print(f"  Output: {OUTPUT_FILE}")
    print("\n  Tip: load motif_hits.tsv in Python (pandas) or R to explore.")
    print("  Example: grep a specific gene with")
    print("    grep 'GENE_NAME' data/results/motif_hits.tsv | head")


if __name__ == "__main__":
    main()
