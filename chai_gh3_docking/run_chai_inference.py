#!/usr/bin/env python3
# Generated with Siegel Lab HIVE Cluster Skill v1.1
"""
run_chai_inference.py
=====================
Wrapper around Chai-1 run_inference for a single GH3 + oligosaccharide job.

Accepts a FASTA file (protein + glycan) and an optional restraints CSV,
then runs Chai-1 inference with the pocket restraints that guide the glycan
toward the catalytic Glu/Asp residues.

Based on:
  - /quobyte/jbsiegelgrp/software/chai-lab/  (Chai-1 install on HIVE)
  - Siegel Lab HIVE example: chai_with_msa.py
  - Chai-1 GitHub: examples/restraints/predict_with_restraints.py

Usage (called by SLURM array wrapper):
    python run_chai_inference.py \\
        --fasta      inputs/39_CL3.fasta \\
        --output_dir outputs/39_CL3 \\
        --restraints inputs/39_CL3.restraints \\
        [--msa_dir   msa/]
"""

import argparse
import logging
import sys
from pathlib import Path

import torch

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta",       type=Path, required=True,
                   help="Input FASTA (protein + glycan).")
    p.add_argument("--output_dir",  type=Path, required=True,
                   help="Directory to write prediction outputs.")
    p.add_argument("--restraints",  type=Path, default=None,
                   help="Pocket/contact restraints CSV (optional but recommended).")
    p.add_argument("--msa_dir",     type=Path, default=None,
                   help="Pre-computed MSA directory. If omitted, uses MSA server.")
    p.add_argument("--num_trunk_recycles",  type=int, default=3)
    p.add_argument("--num_diffn_timesteps", type=int, default=200)
    p.add_argument("--seed",        type=int, default=42)
    return p.parse_args()


def main():
    args = parse_args()

    # ------------------------------------------------------------------
    # Validate inputs
    # ------------------------------------------------------------------
    if not args.fasta.exists():
        log.error(f"FASTA file not found: {args.fasta}")
        sys.exit(1)

    if args.restraints and not args.restraints.exists():
        log.error(f"Restraints file not found: {args.restraints}")
        sys.exit(1)

    if args.msa_dir and not args.msa_dir.exists():
        log.error(f"MSA directory not found: {args.msa_dir}")
        sys.exit(1)

    # ------------------------------------------------------------------
    # Prepare output directory (Chai requires an empty dir)
    # ------------------------------------------------------------------
    args.output_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Import Chai — must be in the conda env already
    # ------------------------------------------------------------------
    try:
        from chai_lab.chai1 import run_inference
    except ImportError as e:
        log.error(
            "Could not import chai_lab. Make sure the 'chai' conda environment "
            "is activated:\n  conda activate /quobyte/jbsiegelgrp/software/envs/chai"
        )
        raise

    device = torch.device("cuda:0")
    use_msa_server = args.msa_dir is None

    log.info("=" * 60)
    log.info(f"Job:         {args.fasta.stem}")
    log.info(f"FASTA:       {args.fasta}")
    log.info(f"Output dir:  {args.output_dir}")
    log.info(f"Restraints:  {args.restraints or '(none)'}")
    log.info(f"MSA dir:     {args.msa_dir or '(using MSA server)'}")
    log.info(f"Device:      {device}  (GPU: {torch.cuda.get_device_name(0)})")
    log.info("=" * 60)

    # ------------------------------------------------------------------
    # Run inference
    # ------------------------------------------------------------------
    kwargs = dict(
        fasta_file=args.fasta,
        output_dir=args.output_dir,
        num_trunk_recycles=args.num_trunk_recycles,
        num_diffn_timesteps=args.num_diffn_timesteps,
        seed=args.seed,
        device=device,
        use_esm_embeddings=True,
        use_msa_server=use_msa_server,
        msa_directory=args.msa_dir,
    )

    # Add restraints if provided
    if args.restraints:
        kwargs["constraint_path"] = args.restraints

    candidates = run_inference(**kwargs)

    log.info("Inference complete.")
    log.info(f"Output CIF paths: {candidates.cif_paths}")

    # Print per-model aggregate scores for quick inspection
    import numpy as np
    log.info("Per-model aggregate scores:")
    for i, rd in enumerate(candidates.ranking_data):
        log.info(f"  model_{i}: aggregate_score = {rd.aggregate_score.item():.4f}")

    log.info(f"Done. Results saved to: {args.output_dir}")


if __name__ == "__main__":
    main()
