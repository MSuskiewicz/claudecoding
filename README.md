# claudecoding

## conservation_bfactor.py — ConSurf-like structure colouring

Colours a protein structure by sequence conservation. It takes an aligned FASTA MSA and a structure
(PDB or mmCIF, optionally `.gz`) and writes the conservation of each residue into the B-factor column.

```bash
pip install numpy biopython
python conservation_bfactor.py alignment.fasta structure.pdb            # -> structure_conservation.pdb
python conservation_bfactor.py aln.fa 1abc.cif -c A --tsv scores.tsv --pymol show.pml
python conservation_bfactor.py --show-matrix                            # print the similarity table
```

### How it works

* **The scores come only from the MSA.** The structure's sequence is never added to the alignment.
* **Mapping structure residues to MSA columns.** The structure can be a homologue that is not in the MSA:
  * If one MSA sequence is at least 95% identical to the structure, residues are mapped through that sequence.
    Missing loops, tags and point mutants are fine.
  * Otherwise the structure sequence is aligned to the MSA profile (BLOSUM62, affine gaps, free end gaps).
    It first aligns to well-occupied columns, then places the remaining residues into the sparse insertion
    columns between them.
* **Conservation score (0–1)**: a weighted sum-of-pairs similarity over each column, with Henikoff
  sequence weights. Gaps lower the score in proportion to the gapped fraction. The similarity of each
  amino-acid pair comes from a substitution matrix (BLOSUM62 by default; `--matrix BLOSUM45`, `PAM250`,
  or a matrix file). The matrix is normalised so that identity = 1 for every amino acid. Similar pairs get
  partial credit, e.g. I/V 0.75, I/L 0.50, L/M 0.45, F/Y 0.46, K/R 0.40, D/E 0.37, E/Q 0.40, S/T 0.22.
  Pairs the matrix scores ≤ 0 get 0.

  | column (50:50 mix) | score |
  |---|---|
  | invariant (any residue) | 1.00 |
  | I/V | 0.87 |
  | I/L | 0.74 |
  | F/Y | 0.72 |
  | K/R | 0.68 |
  | D/E | 0.67 |
  | S/T | 0.59 |
  | unrelated residues | ~0 |

  `--similarity k` scales the credit given to similar pairs: 0 = identity only, >1 = more lenient.

### Output

* B-factor = `100 × score` (default) or a ConSurf-like grade 1–9 with `--bfactor grade`
  (equal-count bins; 9 = most conserved).
* Residues that cannot be mapped, plus ligands and water, get `-1` (change this with `--unmapped`).
* `--tsv` writes a per-residue table: MSA column, consensus residue, score, grade and occupancy.
* `--pymol` writes a PyMOL script that uses ConSurf colours, with unmapped residues in grey.
  In ChimeraX, for example:
  `color byattribute bfactor palette 0,#0a7d82:50,white:100,#a02560; color @@bfactor<0 gray`
