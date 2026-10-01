#!/usr/bin/env python3
"""
conservation_bfactor.py - a small ConSurf-like tool.

Takes a multiple sequence alignment (aligned FASTA) and a structure (PDB or
mmCIF, optionally .gz) and writes a copy of the structure in which the
B-factor column holds the conservation of each residue.

Conservation is computed from the input MSA only. The structure's own
sequence is *not* added to the MSA; it is only aligned to the MSA (sequence-
to-profile alignment) so that each structure residue can be assigned to an
MSA column. The structure can therefore be from a homologue that is not in
the MSA. If the structure is >=95% identical to one of the MSA sequences
(missing loops, tags and point mutations are fine), the residues are mapped
through that sequence instead.

Conservation score (per MSA column, 0..1)
-----------------------------------------
Weighted sum-of-pairs similarity (in the spirit of Valdar & Thornton 2001):

    score = occupancy * sum_{i != j} w_i w_j S(a_i, a_j) / sum_{i != j} w_i w_j

  * w_i         Henikoff position-based sequence weights (down-weight
                redundant sequences); pairs involving a gap are excluded.
  * S(a, b)     similarity taken from a substitution matrix M (BLOSUM62 by
                default; any other with --matrix, e.g. BLOSUM45, PAM250),
                normalised so that every amino acid matches itself with 1:
                    S(a, a) = 1
                    S(a, b) = min(1, k * max(0, M(a,b)) / sqrt(M(a,a) M(b,b)))
                Every pair of amino acids gets its matrix-derived similarity.
                With BLOSUM62, for example: I/V 0.75, I/L 0.50, L/M 0.45,
                V/L 0.25, F/Y 0.46, Y/W 0.23, K/R 0.40, D/E 0.37, E/Q 0.40,
                N/D 0.17, S/T 0.22, and pairs the matrix scores <= 0 (K/D, W/G,
                ...) get 0. An invariant column scores 1. A column split evenly
                between I and V scores ~0.87, between K and R ~0.70, and a
                column with unrelated residues ~0. Run with --show-matrix to
                print the full 20x20 table. k is set with --similarity
                (default 1; 0 = identity only, higher = more credit for
                similar substitutions).
  * occupancy   weighted fraction of sequences without a gap in the column,
                so mostly-gap columns (insertions) score low.

B-factor written: 100 * score (0..100) with --bfactor score (default), or a
ConSurf-like grade 1..9 (9 = most conserved) with --bfactor grade. Grades are
equal-count bins of the score over the MSA columns that are at least half
occupied (grade 9 = top ~11% most conserved columns). Residues that could not
be mapped, and all non-protein atoms, get --unmapped (default -1).

Example
-------
    python conservation_bfactor.py alignment.fasta model.pdb
    python conservation_bfactor.py aln.fa 1abc.cif -c A --tsv scores.tsv --pymol show.pml
"""
import argparse
import gzip
import os
import sys

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFIO, PDBIO, MMCIFParser, PDBParser

AA = "ACDEFGHIKLMNPQRSTVWY"
GAP = 20  # code for gap / unknown residue
CODE = np.full(256, GAP, dtype=np.int8)  # byte -> residue code lookup table
for _i, _a in enumerate(AA):
    CODE[ord(_a)] = _i

# ConSurf colour scale, grade 1 (variable) .. 9 (conserved)
CONSURF_RGB = [(10, 125, 130), (75, 175, 190), (165, 220, 230), (215, 240, 240), (255, 255, 255),
               (250, 235, 245), (250, 201, 222), (240, 125, 171), (160, 37, 96)]


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ----------------------------------------------------------------- alignment
def read_fasta(path):
    names, seqs = [], []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                names.append(line[1:].split()[0] if line[1:].strip() else f"seq{len(names) + 1}")
                seqs.append([])
            elif not seqs:
                sys.exit(f"Error: {path} does not look like FASTA (sequence before first '>')")
            else:
                seqs[-1].append(line)
    seqs = ["".join(s).upper().replace(".", "-") for s in seqs]
    if not seqs:
        sys.exit(f"Error: no sequences in {path}")
    if len({len(s) for s in seqs}) != 1:
        sys.exit("Error: MSA sequences have different lengths - is the FASTA file aligned?")
    return names, seqs


def encode(seqs):
    """(N sequences x L columns) int8 array; anything not one of the 20 amino acids -> GAP."""
    return CODE[np.frombuffer("".join(seqs).encode("ascii", "replace"), dtype=np.uint8)].reshape(len(seqs), -1)


def henikoff_weights(msa):
    n, length = msa.shape
    counts = np.stack([(msa == a).sum(0) for a in range(21)], axis=1)  # (L, 21)
    types = (counts[:, :GAP] > 0).sum(1)  # distinct residue types per column
    per_res = counts[np.arange(length)[None, :], msa] * types[None, :]  # (N, L)
    contrib = np.where(msa != GAP, 1.0 / np.maximum(per_res, 1), 0.0)
    w = contrib.sum(1)
    return w / w.sum() if w.sum() > 0 else np.full(n, 1.0 / n)


def load_matrix(name):
    """20x20 substitution matrix in AA order, from a Biopython matrix name or a file."""
    m = substitution_matrices.read(name) if os.path.isfile(name) else substitution_matrices.load(name.upper())
    return np.array([[m[a, b] for b in AA] for a in AA], dtype=float)


def similarity_matrix(blosum, strength):
    d = np.sqrt(np.outer(np.diag(blosum), np.diag(blosum)))
    s = np.clip(strength * np.maximum(blosum, 0) / d, 0.0, 1.0)
    np.fill_diagonal(s, 1.0)
    return s


def column_profile(msa, w):
    """Weighted residue counts V (L x 20) and sum of squared weights of non-gap sequences (L)."""
    v = np.stack([w @ (msa == a) for a in range(20)], axis=1)
    sw2 = (w ** 2) @ (msa != GAP)
    return v, sw2


def conservation_scores(v, sw2, sim):
    occ = v.sum(1)
    pair = np.einsum("ca,ab,cb->c", v, sim, v) - sw2  # sum over i != j of w_i w_j S(a_i, a_j)
    norm = occ ** 2 - sw2  # sum over i != j of w_i w_j
    sp = np.where(norm > 1e-12, pair / np.maximum(norm, 1e-12), 1.0)  # <2 residues: undefined -> 1
    return np.clip(sp, 0.0, 1.0) * occ, occ


def grades(scores, occ):
    ref = scores[occ >= 0.5]
    if ref.size == 0:
        ref = scores
    thresholds = np.quantile(ref, np.arange(1, 9) / 9.0)
    return 1 + np.searchsorted(thresholds, scores, side="right")


# ------------------------------------------- structure-to-MSA residue mapping
def align_to_profile(codes, prof, occ, gap_open=10.0, gap_ext=1.0):
    """
    Semi-global (free end gaps) affine-gap alignment of a sequence to an MSA profile.
    codes: residue codes of the sequence (n); prof: (21 x L) score of residue type vs column;
    skipping column c costs gap_open/gap_ext scaled by its occupancy, so gappy MSA columns are
    cheap to skip. Returns {sequence index: column index}.
    """
    n, m = len(codes), prof.shape[1]
    neg = -1e18
    sub = prof[codes]  # (n, m)
    col_open, col_ext = gap_open * occ, gap_ext * occ
    cum_ext = np.concatenate([[0.0], np.cumsum(col_ext)])
    cols = np.arange(m)

    tb_h = np.zeros((n + 1, m + 1), np.int8)    # H came from 0=M, 1=Ix, 2=Iy
    tb_hp = np.zeros((n + 1, m + 1), np.int8)   # max(M, Ix) came from 0=M, 1=Ix
    tb_ix = np.zeros((n + 1, m + 1), bool)      # Ix extended (True) or opened (False)
    tb_k = np.zeros((n + 1, m + 1), np.int32)   # Iy: column the horizontal gap started from
    h_prev = np.zeros(m + 1)
    ix_prev = np.full(m + 1, neg)
    last_col = np.zeros(n + 1)
    for i in range(1, n + 1):
        mt = np.full(m + 1, neg)
        mt[1:] = h_prev[:-1] + sub[i - 1]
        ix_open, ix_ext = h_prev - gap_open - gap_ext, ix_prev - gap_ext
        ix = np.maximum(ix_open, ix_ext)
        ix[0] = neg
        tb_ix[i] = ix_ext > ix_open
        hp = np.maximum(mt, ix)
        tb_hp[i] = ix > mt
        hp[0] = 0.0  # free leading gap
        # horizontal gap (skip columns k+1..j): Iy[j] = max_k(hp[k] - open[k+1] + E[k]) - E[j]
        t = hp[:m] - col_open + cum_ext[:m]
        run_max = np.maximum.accumulate(t)
        tb_k[i, 1:] = np.maximum.accumulate(np.where(t == run_max, cols, 0))
        iy = np.full(m + 1, neg)
        iy[1:] = run_max - cum_ext[1:]
        h = np.maximum(hp, iy)
        h[0] = 0.0
        tb_h[i] = np.where(iy > hp, 2, tb_hp[i])
        last_col[i] = h[m]
        h_prev, ix_prev = h, ix

    # free trailing gaps: best cell in the last row or last column
    jb, ib = int(np.argmax(h_prev)), int(np.argmax(last_col))
    i, j = (n, jb) if h_prev[jb] >= last_col[ib] else (ib, m)
    mapping, state = {}, "H"
    while i > 0 and j > 0:
        if state == "H":
            state = ("M", "Ix", "Iy")[tb_h[i, j]]
        elif state == "Hp":
            state = ("M", "Ix")[tb_hp[i, j]]
        if state == "M":
            mapping[i - 1] = j - 1
            i, j, state = i - 1, j - 1, "H"
        elif state == "Ix":
            state = "Ix" if tb_ix[i, j] else "H"
            i -= 1
        else:  # Iy
            j, state = int(tb_k[i, j]), "Hp"
    return mapping


def map_to_profile(codes, prof, occ, core_min=0.5):
    """
    Two-stage mapping. Sparse insertion columns (from single MSA sequences) would otherwise
    let the aligner open gaps cheaply, so first align to the 'core' columns (occupancy >=
    core_min), then place the remaining residues into the columns between consecutive anchors.
    """
    core = np.flatnonzero(occ >= core_min)
    if core.size == 0:
        core = np.arange(len(occ))
    mapping = {i: int(core[c]) for i, c in align_to_profile(codes, prof[:, core], occ[core]).items()}
    anchors = [(-1, -1)] + sorted(mapping.items()) + [(len(codes), len(occ))]
    for (i0, c0), (i1, c1) in zip(anchors, anchors[1:]):
        if i1 - i0 > 1 and c1 - c0 > 1:
            sub = align_to_profile(codes[i0 + 1:i1], prof[:, c0 + 1:c1], occ[c0 + 1:c1])
            mapping.update({i0 + 1 + i: c0 + 1 + c for i, c in sub.items()})
    return mapping


def near_identical_mapping(struct_seq, names, seqs, blosum62, min_identity=0.95, min_coverage=0.8):
    """
    If the structure is (nearly) the same protein as one of the MSA sequences, map through that
    sequence: it is more reliable than the profile alignment. Missing loops, tags and point
    mutants are tolerated. Returns ({structure index: column}, name) or (None, None).
    """
    k = 5
    kmers = {struct_seq[i:i + k] for i in range(len(struct_seq) - k + 1)}
    ungapped = [s.replace("-", "") for s in seqs]
    shared = [sum(u[i:i + k] in kmers for i in range(len(u) - k + 1)) for u in ungapped]
    aligner = PairwiseAligner(mode="global", substitution_matrix=blosum62, open_gap_score=-10,
                              extend_gap_score=-0.5, end_gap_score=0)
    clean = str.maketrans({c: "X" for c in "JOU*"})
    for idx in sorted(range(len(seqs)), key=lambda t: -shared[t])[:3]:
        if shared[idx] == 0:
            break
        aln = aligner.align(struct_seq.translate(clean), ungapped[idx].translate(clean))[0]
        pairs = [(i, j) for (a0, a1), (b0, b1) in zip(*aln.aligned) for i, j in zip(range(a0, a1), range(b0, b1))]
        ident = sum(struct_seq[i] == ungapped[idx][j] for i, j in pairs) / max(len(pairs), 1)
        if ident >= min_identity and len(pairs) >= min_coverage * len(struct_seq):
            cols = [c for c, ch in enumerate(seqs[idx]) if ch != "-"]
            return {i: cols[j] for i, j in pairs}, names[idx]
    return None, None


# ------------------------------------------------------------------ structure
def load_structure(path):
    low = path.lower().removesuffix(".gz")
    is_cif = low.endswith((".cif", ".mmcif", ".bcif"))
    parser = MMCIFParser(QUIET=True) if is_cif else PDBParser(QUIET=True)
    with open_text(path) as fh:
        return parser.get_structure("s", fh), is_cif


def protein_residues(chain):
    out = []
    for res in chain:
        aa = protein_letters_3to1_extended.get(res.get_resname().strip().upper())
        if aa is None or res.id[0] == "W" or (res.id[0] != " " and "CA" not in res):
            continue
        out.append((res, aa if aa in AA else "X"))
    return out


def write_pymol(path, structure_file, mode):
    lines = [f"load {os.path.abspath(structure_file)}, cons", "hide everything, cons",
             "show cartoon, cons", "show sticks, cons and hetatm and not resn HOH",
             "color grey70, cons"]
    lines += [f"set_color cs{g}, [{r}, {gr}, {b}]" for g, (r, gr, b) in enumerate(CONSURF_RGB, 1)]
    if mode == "grade":
        lines += [f"color cs{g}, cons and polymer.protein and b > {g - 0.5} and b < {g + 0.5}"
                  for g in range(1, 10)]
    else:
        lines.append("spectrum b, " + " ".join(f"cs{g}" for g in range(1, 10)) +
                     ", cons and polymer.protein and not b < 0, minimum=0, maximum=100")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


# ----------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Colour a structure by MSA conservation (B-factor column).",
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("msa", nargs="?", help="aligned FASTA (all sequences the same length; '-' or '.' = gap)")
    ap.add_argument("structure", nargs="?", help="PDB or mmCIF file (may be .gz)")
    ap.add_argument("-o", "--output", help="output structure (default: <structure>_conservation.pdb/.cif)")
    ap.add_argument("-c", "--chains", help="comma-separated chain IDs to colour (default: all protein chains)")
    ap.add_argument("--bfactor", choices=["score", "grade"], default="score",
                    help="score: 100*conservation (0-100, default); grade: ConSurf-like 1-9")
    ap.add_argument("--similarity", type=float, default=1.0,
                    help="weight of similar-residue substitutions (0 = identity only; default 1)")
    ap.add_argument("--matrix", default="BLOSUM62",
                    help="substitution matrix for similarity: a name known to Biopython (BLOSUM45, BLOSUM62, "
                         "BLOSUM80, PAM250, ...) or a matrix file in NCBI format (default BLOSUM62)")
    ap.add_argument("--show-matrix", action="store_true", help="print the normalised similarity table and exit")
    ap.add_argument("--no-weights", action="store_true", help="disable Henikoff sequence weighting")
    ap.add_argument("--unmapped", type=float, default=-1.0, help="B-factor for unmapped/non-protein atoms")
    ap.add_argument("--tsv", help="also write a per-residue table")
    ap.add_argument("--pymol", help="also write a PyMOL script that colours the output (ConSurf colours)")
    args = ap.parse_args()
    if args.show_matrix:
        sim = similarity_matrix(load_matrix(args.matrix), args.similarity)
        print(f"Similarity S(a,b) from {args.matrix} (k = {args.similarity:g})\n  " + " ".join(f"{x:>4}" for x in AA))
        for a, row in zip(AA, sim):
            print(a + " " + " ".join(f"{x:4.2f}" for x in row))
        return
    if not (args.msa and args.structure):
        ap.error("the MSA and structure files are required")

    # conservation from the MSA alone
    sim = similarity_matrix(load_matrix(args.matrix), args.similarity)
    names, seqs = read_fasta(args.msa)
    msa = encode(seqs)
    w = np.full(len(seqs), 1.0 / len(seqs)) if args.no_weights else henikoff_weights(msa)
    v, sw2 = column_profile(msa, w)
    b62 = substitution_matrices.load("BLOSUM62")  # used for the structure-to-MSA mapping
    blosum = np.array([[b62[a, b] for b in AA] for a in AA])
    scores, occ = conservation_scores(v, sw2, sim)
    grade = grades(scores, occ)
    consensus = [AA[k] if o > 0 else "-" for k, o in zip(v.argmax(1), occ)]
    prof = np.vstack([(v @ blosum).T, np.zeros(msa.shape[1])])  # (21 x L): residue type vs column
    print(f"MSA: {len(seqs)} sequences x {msa.shape[1]} columns, "
          f"effective no. of sequences {1.0 / np.sum(w ** 2):.1f}")

    structure, is_cif = load_structure(args.structure)
    model = next(iter(structure))
    wanted = set(args.chains.split(",")) if args.chains else None
    for res in structure.get_residues():  # include alternate locations
        for atom in res.get_unpacked_list():
            atom.set_bfactor(args.unmapped)

    rows, assigned = [], {}  # assigned: (chain id, residue id) -> value
    for chain in model:
        if wanted is not None and chain.id not in wanted:
            continue
        residues = protein_residues(chain)
        if not residues:
            continue
        seq = "".join(aa for _, aa in residues)
        mapping, src = near_identical_mapping(seq, names, seqs, b62)
        method = f"via near-identical MSA sequence '{src}'"
        if mapping is None:
            mapping = map_to_profile(CODE[np.frombuffer(seq.encode(), np.uint8)], prof, occ)
            method = "sequence-to-profile alignment"
        ident = np.mean([seq[i] == consensus[c] for i, c in mapping.items()]) if mapping else 0.0
        print(f"Chain {chain.id}: {len(seq)} residues, {len(mapping)} mapped ({method}); "
              f"identity to MSA consensus at mapped positions {100 * ident:.0f}%")
        if len(mapping) < 0.5 * len(seq) or ident < 0.2:
            print(f"  Warning: chain {chain.id} maps poorly - is it the protein in the MSA?", file=sys.stderr)
        for k, (res, aa) in enumerate(residues):
            c = mapping.get(k)
            if c is not None:
                value = 100.0 * scores[c] if args.bfactor == "score" else float(grade[c])
                assigned[(chain.id, res.id)] = value
            rows.append([chain.id, str(res.id[1]), res.id[2].strip(), res.get_resname(), aa,
                         "-" if c is None else str(c + 1), "-" if c is None else consensus[c],
                         "-" if c is None else f"{scores[c]:.3f}", "-" if c is None else str(grade[c]),
                         "-" if c is None else f"{occ[c]:.2f}"])
    if not assigned:
        sys.exit("Error: no protein residues could be mapped to the MSA")

    for mdl in structure:  # same values in every model
        for chain in mdl:
            for res in chain:
                value = assigned.get((chain.id, res.id))
                if value is not None:
                    for atom in res.get_unpacked_list():
                        atom.set_bfactor(value)

    base = os.path.basename(args.structure)
    base = base[:-3] if base.endswith(".gz") else base
    out = args.output or os.path.join(os.path.dirname(args.structure),
                                      os.path.splitext(base)[0] + "_conservation" + (".cif" if is_cif else ".pdb"))
    io = MMCIFIO() if out.lower().endswith((".cif", ".mmcif")) else PDBIO()
    io.set_structure(structure)
    io.save(out)
    print(f"Wrote {out} (B-factor = {'100 x conservation score' if args.bfactor == 'score' else 'grade 1-9'}, "
          f"unmapped = {args.unmapped:g})")

    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("chain\tresnum\ticode\tresname\taa\tmsa_column\tmsa_consensus\tscore\tgrade\toccupancy\n")
            fh.writelines("\t".join(r) + "\n" for r in rows)
        print(f"Wrote {args.tsv}")
    if args.pymol:
        write_pymol(args.pymol, out, args.bfactor)
        print(f"Wrote {args.pymol}")


if __name__ == "__main__":
    main()
