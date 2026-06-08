"""
Step 2 – Build promoter regions from GENCODE annotation.

Downloads the GENCODE GTF, extracts the TSS of every protein-coding gene
(one canonical TSS per gene = the most 5' transcript), and expands each TSS
into a promoter window.

Output: data/promoters/promoters_hg38.bed
        Columns: chr, start, end, gene_id, gene_name, strand
"""

import gzip
import re
import sys
import requests
from pathlib import Path
from collections import defaultdict

sys.path.insert(0, str(Path(__file__).parent))
from config import (
    ASSEMBLY, GENCODE_RELEASE,
    PROMOTER_UPSTREAM, PROMOTER_DOWNSTREAM,
    PROMOTER_DIR,
)

PROMOTER_DIR = Path(PROMOTER_DIR)
PROMOTER_DIR.mkdir(parents=True, exist_ok=True)

GTF_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
    f"release_{GENCODE_RELEASE}/gencode.v{GENCODE_RELEASE}.annotation.gtf.gz"
)

# Chromosome size file is used to clamp promoter coordinates within bounds.
CHROM_SIZES_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"
)

CANONICAL_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def download_file(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 10_000:
        print(f"  [cache] {dest.name}")
        return dest
    print(f"  Downloading {dest.name} … ", end="", flush=True)
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(dest, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    print(f"OK ({dest.stat().st_size // 1_000_000} MB)")
    return dest


def parse_gtf_attribute(attr_string: str, key: str) -> str:
    m = re.search(rf'{key} "([^"]+)"', attr_string)
    return m.group(1) if m else ""


def load_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip().split("\t")
            if len(parts) >= 2:
                sizes[parts[0]] = int(parts[1])
    return sizes


def extract_tss_from_gtf(gtf_gz: Path) -> dict[str, dict]:
    """
    For each protein-coding gene, find the most 5' TSS across all transcripts.
    Returns a dict keyed by gene_id with fields: chrom, tss, strand, gene_name.
    """
    gene_info: dict[str, dict] = {}

    opener = gzip.open if str(gtf_gz).endswith(".gz") else open
    with opener(gtf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            feature = fields[2]
            if feature != "transcript":
                continue

            chrom  = fields[0]
            start  = int(fields[3]) - 1   # GTF is 1-based → convert to 0-based
            end    = int(fields[4])
            strand = fields[6]
            attrs  = fields[8]

            gene_type = parse_gtf_attribute(attrs, "gene_type")
            if gene_type != "protein_coding":
                continue

            if chrom not in CANONICAL_CHROMS:
                continue

            gene_id   = parse_gtf_attribute(attrs, "gene_id").split(".")[0]
            gene_name = parse_gtf_attribute(attrs, "gene_name")

            # TSS depends on strand
            tss = start if strand == "+" else end - 1

            if gene_id not in gene_info:
                gene_info[gene_id] = {
                    "chrom": chrom,
                    "tss": tss,
                    "strand": strand,
                    "gene_name": gene_name,
                }
            else:
                existing = gene_info[gene_id]
                # Keep the most 5' TSS (smallest start for +, largest end-1 for -)
                if strand == "+" and tss < existing["tss"]:
                    existing["tss"] = tss
                elif strand == "-" and tss > existing["tss"]:
                    existing["tss"] = tss

    return gene_info


def write_promoter_bed(
    gene_info: dict[str, dict],
    chrom_sizes: dict[str, int],
    out_path: Path,
) -> None:
    records = []
    for gene_id, info in gene_info.items():
        chrom  = info["chrom"]
        tss    = info["tss"]
        strand = info["strand"]

        if strand == "+":
            prom_start = max(0, tss - PROMOTER_UPSTREAM)
            prom_end   = tss + PROMOTER_DOWNSTREAM
        else:
            prom_start = max(0, tss - PROMOTER_DOWNSTREAM)
            prom_end   = tss + PROMOTER_UPSTREAM

        # Clamp to chromosome end
        if chrom in chrom_sizes:
            prom_end = min(prom_end, chrom_sizes[chrom])

        records.append((chrom, prom_start, prom_end, gene_id, info["gene_name"], strand))

    # Sort by coordinate
    records.sort(key=lambda x: (x[0], x[1]))
    with open(out_path, "w") as fh:
        for rec in records:
            fh.write("\t".join(str(v) for v in rec) + "\n")

    print(f"  Wrote {len(records):,} promoter regions → {out_path}")


def main() -> None:
    print("=== Step 2: Building promoter regions from GENCODE ===")

    gtf_gz = PROMOTER_DIR / f"gencode.v{GENCODE_RELEASE}.annotation.gtf.gz"
    chrom_sizes_path = PROMOTER_DIR / "hg38.chrom.sizes"

    download_file(GTF_URL, gtf_gz)
    download_file(CHROM_SIZES_URL, chrom_sizes_path)

    print(f"  Parsing GTF (promoter window: -{PROMOTER_UPSTREAM}/+{PROMOTER_DOWNSTREAM} bp) …")
    gene_info   = extract_tss_from_gtf(gtf_gz)
    print(f"  Found {len(gene_info):,} protein-coding genes")

    chrom_sizes = load_chrom_sizes(chrom_sizes_path)

    out_path = PROMOTER_DIR / "promoters_hg38.bed"
    write_promoter_bed(gene_info, chrom_sizes, out_path)
    print(f"\nDone. Promoter BED: {out_path}")


if __name__ == "__main__":
    main()
