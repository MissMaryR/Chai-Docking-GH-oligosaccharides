#!/usr/bin/env python3
"""
prepare_inputs.py
=================
Reads a GH_oligo_info.txt file and a sequences folder, then generates
per-pair FASTA and restraints files for Chai-1 structure prediction.

Each pair = one GH3 enzyme co-folded with one oligosaccharide.
Pocket restraints anchor the glycan (chain B) within 8 Å of both the
catalytic Glu and Asp in the protein (chain A).

Sequences folder accepts two formats per enzyme:
  <id>.json  — AlphaFold3 / Chai JSON ({"sequences": [{"protein": {"sequence": "..."}}]})
  <id>.fasta — standard single-sequence FASTA

Usage
-----
python prepare_inputs.py \\
    --info     GH_oligo_info.txt \\
    --seqs_dir seqs/ \\
    --out_dir  inputs/

Output
------
inputs/<GH3>_<OLIGO>.fasta       — protein + glycan FASTA for Chai-1
inputs/<GH3>_<OLIGO>.restraints  — pocket restraints CSV
job_list.txt                     — one stem per line (consumed by SLURM array)
"""

import argparse
import json
import re
from pathlib import Path

from parse_gh_info import parse, OLIGO_GLYCAN_STRINGS

# ------------------------------------------------------------------
# Constants
# ------------------------------------------------------------------
RESTRAINT_HEADER = (
    "chainA,res_idxA,chainB,res_idxB,"
    "connection_type,confidence,min_distance_angstrom,max_distance_angstrom,"
    "comment,restraint_id\n"
)
POCKET_MAX_DIST = 8.0   # Å  — permissive pocket restraint for initial docking


# ------------------------------------------------------------------
# Sequence loading
# ------------------------------------------------------------------
def load_sequence(seqs_dir: Path, gh3_id: str) -> str:
    """Try <id>.json then <id>.fasta in seqs_dir. Returns the protein sequence."""
    json_path = seqs_dir / f"{gh3_id}.json"
    fasta_path = seqs_dir / f"{gh3_id}.fasta"

    if json_path.exists():
        with open(json_path) as f:
            data = json.load(f)
        return data["sequences"][0]["protein"]["sequence"]

    if fasta_path.exists():
        lines = fasta_path.read_text().splitlines()
        seq = "".join(l.strip() for l in lines if not l.startswith(">"))
        return seq

    raise FileNotFoundError(
        f"No sequence file found for '{gh3_id}' in {seqs_dir}. "
        f"Expected {json_path} or {fasta_path}."
    )


# ------------------------------------------------------------------
# FASTA / restraints builders
# ------------------------------------------------------------------
def make_fasta(gh3_id: str, sequence: str, oligo: str) -> str:
    glycan_str = OLIGO_GLYCAN_STRINGS[oligo]
    return (
        f">protein|name={gh3_id}_GH3\n"
        f"{sequence}\n"
        f">glycan|name={oligo}\n"
        f"{glycan_str}\n"
    )


def make_restraints(sequence: str, pos_glu: int, pos_asp: int) -> str:
    """Pocket restraints: glycan chain B near catalytic Glu and Asp in chain A."""
    aa_glu = sequence[pos_glu - 1]
    aa_asp = sequence[pos_asp - 1]
    res_glu = f"{aa_glu}{pos_glu}"
    res_asp = f"{aa_asp}{pos_asp}"

    rows = [
        f"B,,A,{res_glu},pocket,1.0,0.0,{POCKET_MAX_DIST},oligo-near-glu,restraint_0",
        f"B,,A,{res_asp},pocket,1.0,0.0,{POCKET_MAX_DIST},oligo-near-asp,restraint_1",
    ]
    return RESTRAINT_HEADER + "\n".join(rows) + "\n"


# ------------------------------------------------------------------
# Main
# ------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--info",     type=Path, required=True,
                   help="Path to GH_oligo_info.txt")
    p.add_argument("--seqs_dir", type=Path, required=True,
                   help="Folder containing <id>.json or <id>.fasta sequence files")
    p.add_argument("--out_dir",  type=Path, default=Path("inputs"),
                   help="Output directory for FASTA and restraints (default: inputs/)")
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # Parse info file
    info = parse(args.info)
    pairs     = info["pairs"]       # {gh3_id: [oligos]}
    positions = info["positions"]   # {gh3_id: (pos_glu, pos_asp)}

    job_stems = []

    for gh3_id, oligos in pairs.items():
        sequence = load_sequence(args.seqs_dir, gh3_id)
        pos_glu, pos_asp = positions[gh3_id]

        # Validate catalytic residues
        aa_glu = sequence[pos_glu - 1]
        aa_asp = sequence[pos_asp - 1]
        if aa_glu != "E":
            print(f"  WARNING: expected E at pos {pos_glu} of {gh3_id}, got {aa_glu}")
        if aa_asp != "D":
            print(f"  WARNING: expected D at pos {pos_asp} of {gh3_id}, got {aa_asp}")

        for oligo in oligos:
            stem = f"{gh3_id}_{oligo}"
            (args.out_dir / f"{stem}.fasta").write_text(
                make_fasta(gh3_id.upper(), sequence, oligo)
            )
            (args.out_dir / f"{stem}.restraints").write_text(
                make_restraints(sequence, pos_glu, pos_asp)
            )
            job_stems.append(stem)
            print(f"  Written: {stem}.fasta  +  {stem}.restraints")

    job_list_path = args.out_dir.parent / "job_list.txt"
    job_list_path.write_text("\n".join(job_stems) + "\n")

    total = len(job_stems)
    print(f"\n{'='*55}")
    print(f"  Total pairs : {total}")
    print(f"  Inputs in   : {args.out_dir}/")
    print(f"  Job list    : {job_list_path}")
    print(f"  Array range : 0-{total - 1}")
    print(f"{'='*55}")


if __name__ == "__main__":
    main()
