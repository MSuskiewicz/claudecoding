"""
Step 1 – Download ChIP-seq peak files for GRHL/CP2 family TFs from ChIP-Atlas.

ChIP-Atlas (https://chip-atlas.dbcls.jp) aggregates all public ChIP-seq data
and provides merged, quality-filtered peak files per TF antigen.

Output: data/peaks/{TF}.bed  (one file per TF, BED3+ format)
        data/peaks/all_peaks_merged.bed  (all TFs combined)
"""

import os
import sys
import time
import gzip
import requests
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import TF_FAMILY, ASSEMBLY, CHIP_THRESHOLD, PEAK_DIR

PEAK_DIR = Path(PEAK_DIR)
PEAK_DIR.mkdir(parents=True, exist_ok=True)

# ChIP-Atlas public API
# Returns a BED file with peaks pooled across all experiments matching the query.
# Columns: chr, start, end, peak_id, score  (BED5, score = -log10(q-value)*10)
CHIP_ATLAS_PEAK_URL = (
    "https://chip-atlas.dbcls.jp/api/v2/peak/"
    "?assembly={assembly}&antigen={antigen}&cell=All&threshold={threshold}"
)


def download_peaks_for_tf(tf_name: str, aliases: list[str]) -> Path | None:
    """
    Try each alias in order; return the path to the saved BED file on success.
    Returns None if all aliases fail.
    """
    out_path = PEAK_DIR / f"{tf_name}.bed"
    if out_path.exists() and out_path.stat().st_size > 0:
        print(f"  [cache] {tf_name}: {out_path}")
        return out_path

    for alias in aliases:
        url = CHIP_ATLAS_PEAK_URL.format(
            assembly=ASSEMBLY,
            antigen=alias,
            threshold=CHIP_THRESHOLD,
        )
        print(f"  Querying ChIP-Atlas for {tf_name} ({alias}) …", end=" ", flush=True)
        try:
            resp = requests.get(url, timeout=120)
            resp.raise_for_status()
            content = resp.content

            # ChIP-Atlas may return gzip-compressed content
            if content[:2] == b"\x1f\x8b":
                content = gzip.decompress(content)
            text = content.decode("utf-8")

            lines = [l for l in text.splitlines() if l and not l.startswith("#")]
            if not lines:
                print(f"no peaks returned, trying next alias …")
                time.sleep(1)
                continue

            with open(out_path, "w") as fh:
                fh.write("\n".join(lines) + "\n")
            print(f"OK ({len(lines):,} peaks) → {out_path}")
            return out_path

        except requests.RequestException as exc:
            print(f"FAILED ({exc})")
            time.sleep(2)

    print(f"  WARNING: could not download peaks for {tf_name}. "
          f"Download manually from https://chip-atlas.dbcls.jp and save to {out_path}")
    return None


def merge_all_peaks(peak_files: list[Path], out_path: Path) -> None:
    """
    Concatenate all TF peak files and sort by coordinate.
    Produces a simple sorted BED3 file (chr, start, end).
    For proper genomic merging of overlapping peaks, run bedtools merge
    on the output afterwards if bedtools is available.
    """
    all_peaks: list[tuple[str, int, int]] = []
    for pf in peak_files:
        with open(pf) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                all_peaks.append((chrom, start, end))

    all_peaks.sort(key=lambda x: (x[0], x[1]))

    with open(out_path, "w") as fh:
        for chrom, start, end in all_peaks:
            fh.write(f"{chrom}\t{start}\t{end}\n")

    print(f"  Combined {len(all_peaks):,} peaks → {out_path}")

    # If bedtools is available, merge overlapping peaks in-place
    import shutil
    if shutil.which("bedtools"):
        import subprocess
        merged = str(out_path) + ".merged"
        subprocess.run(
            f"bedtools sort -i {out_path} | bedtools merge -i stdin > {merged}",
            shell=True, check=True,
        )
        os.replace(merged, out_path)
        with open(out_path) as fh:
            n = sum(1 for _ in fh)
        print(f"  After bedtools merge: {n:,} non-overlapping peaks")
    else:
        print("  NOTE: bedtools not found; overlapping peaks not merged. "
              "Run `bedtools sort -i all_peaks_merged.bed | bedtools merge -i stdin` "
              "on the output for cleaner intervals.")


def main() -> None:
    print("=== Step 1: Downloading ChIP-Atlas peaks ===")
    peak_files = []
    for tf_name, aliases in TF_FAMILY.items():
        pf = download_peaks_for_tf(tf_name, aliases)
        if pf is not None:
            peak_files.append(pf)

    if not peak_files:
        print("ERROR: No peak files downloaded. Check your network connection and TF names.")
        sys.exit(1)

    merged = PEAK_DIR / "all_peaks_merged.bed"
    print(f"\nMerging {len(peak_files)} TF peak files …")
    merge_all_peaks(peak_files, merged)
    print(f"\nDone. Per-TF peak files are in {PEAK_DIR}/")
    print(f"Combined peak file: {merged}")


if __name__ == "__main__":
    main()
