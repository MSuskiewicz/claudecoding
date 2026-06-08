"""
Step 4 – Download GRHL/CP2 family PWMs from the JASPAR 2024 database.

Searches JASPAR for each family member by gene symbol and saves the motif
in both JASPAR and MEME format (MEME format is required by FIMO).

Output: data/motifs/{TF}.jaspar
        data/motifs/all_motifs.meme  (combined MEME database for FIMO)
"""

import sys
import json
import time
import requests
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import TF_FAMILY, MOTIF_DIR

MOTIF_DIR = Path(MOTIF_DIR)
MOTIF_DIR.mkdir(parents=True, exist_ok=True)

JASPAR_API = "https://jaspar.elixir.no/api/v1"


def search_jaspar(tf_name: str) -> list[dict]:
    """Return all JASPAR matrices whose gene name matches tf_name."""
    url = f"{JASPAR_API}/matrix/?tf_name={tf_name}&tax_id=9606&format=json"
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    return data.get("results", [])


def fetch_matrix_jaspar_format(matrix_id: str) -> str:
    """Return the matrix in JASPAR plain-text format."""
    url = f"{JASPAR_API}/matrix/{matrix_id}/?format=jaspar"
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    return resp.text


def fetch_matrix_json(matrix_id: str) -> dict:
    """Return full matrix metadata including pfm."""
    url = f"{JASPAR_API}/matrix/{matrix_id}/?format=json"
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    return resp.json()


def pfm_to_meme_block(matrix: dict) -> str:
    """
    Convert a JASPAR matrix JSON object to a MEME motif block.
    Uses a uniform (0.25) background; FIMO's --bfile option can override this.
    """
    matrix_id   = matrix["matrix_id"]
    tf_name     = matrix["name"]
    pfm         = matrix["pfm"]   # dict with keys A, C, G, T
    width       = len(pfm["A"])

    # Convert counts to frequencies
    lines = []
    lines.append(f"MOTIF {matrix_id} {tf_name}")
    lines.append(f"letter-probability matrix: alength= 4 w= {width} nsites= 20 E= 0")
    for i in range(width):
        total = sum(pfm[nuc][i] for nuc in "ACGT")
        freqs = [pfm[nuc][i] / total for nuc in "ACGT"]
        lines.append(" ".join(f"{f:.6f}" for f in freqs))
    return "\n".join(lines)


def build_meme_header() -> str:
    return (
        "MEME version 4\n\n"
        "ALPHABET= ACGT\n\n"
        "strands: + -\n\n"
        "Background letter frequencies\n"
        "A 0.250000 C 0.250000 G 0.250000 T 0.250000\n"
    )


def main() -> None:
    print("=== Step 4: Downloading JASPAR motifs ===")

    all_meme_blocks: list[str] = []
    downloaded: dict[str, list[str]] = {}   # tf_name → list of matrix_ids

    for tf_name, aliases in TF_FAMILY.items():
        tf_matrices: list[dict] = []
        for alias in aliases:
            print(f"  Searching JASPAR for '{alias}' …", end=" ", flush=True)
            try:
                hits = search_jaspar(alias)
                if hits:
                    print(f"{len(hits)} matrix/matrices found")
                    tf_matrices.extend(hits)
                else:
                    print("not found")
                time.sleep(0.5)   # be polite to the API
            except requests.RequestException as exc:
                print(f"FAILED ({exc})")

        if not tf_matrices:
            print(f"  WARNING: no JASPAR matrices found for {tf_name}.")
            continue

        # De-duplicate by matrix_id
        seen_ids: set[str] = set()
        tf_matrices = [m for m in tf_matrices if not (m["matrix_id"] in seen_ids or seen_ids.add(m["matrix_id"]))]

        saved_ids = []
        for m in tf_matrices:
            mid = m["matrix_id"]
            jaspar_path = MOTIF_DIR / f"{tf_name}_{mid}.jaspar"

            # Fetch full matrix data (needed for MEME conversion)
            try:
                full = fetch_matrix_json(mid)
                time.sleep(0.3)
            except requests.RequestException as exc:
                print(f"  WARNING: could not fetch {mid}: {exc}")
                continue

            # Save JASPAR format
            try:
                jaspar_text = fetch_matrix_jaspar_format(mid)
                with open(jaspar_path, "w") as fh:
                    fh.write(jaspar_text)
                time.sleep(0.3)
            except requests.RequestException as exc:
                print(f"  WARNING: could not fetch JASPAR text for {mid}: {exc}")

            # Accumulate MEME block
            meme_block = pfm_to_meme_block(full)
            all_meme_blocks.append(meme_block)
            saved_ids.append(mid)
            print(f"  Saved {mid} ({full['name']}, width={len(full['pfm']['A'])})")

        downloaded[tf_name] = saved_ids

    # Write combined MEME file
    meme_path = MOTIF_DIR / "all_motifs.meme"
    with open(meme_path, "w") as fh:
        fh.write(build_meme_header() + "\n\n")
        fh.write("\n\n".join(all_meme_blocks) + "\n")
    print(f"\n  Combined MEME database → {meme_path}")

    print("\nSummary:")
    for tf_name, ids in downloaded.items():
        print(f"  {tf_name}: {', '.join(ids) if ids else 'NONE'}")

    if not all_meme_blocks:
        print("\nERROR: No motifs downloaded. Check JASPAR API access.")
        sys.exit(1)

    print(f"\nDone.  {len(all_meme_blocks)} motif(s) in {meme_path}")


if __name__ == "__main__":
    main()
