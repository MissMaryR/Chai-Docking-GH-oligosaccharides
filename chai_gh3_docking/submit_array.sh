#!/bin/bash --norc
# =============================================================================
# submit_array.sh
# Chai-1 GH3 + oligosaccharide docking — SLURM array job
# Siegel Lab, UC Davis HIVE cluster
#
# Prerequisites
# -------------
# 1. Run prepare_inputs.py to populate inputs/ and job_list.txt
# 2. Set BASE_DIR below to the absolute path of this repository on quobyte
#
# Submit
# ------
#   cd <BASE_DIR>
#   sbatch submit_array.sh
# =============================================================================

#SBATCH --job-name=gh3_chai_docking
#SBATCH --partition=low
#SBATCH --account=publicgrp
#SBATCH --requeue
#SBATCH --array=0-42%10        # update upper bound to (total_pairs - 1)
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --gres=gpu:1
#SBATCH --time=00:45:00
#SBATCH --output=logs/gh3_chai_%A_%a.out
#SBATCH --error=logs/gh3_chai_%A_%a.err

set -euo pipefail

# ---------------------------------------------------------------------------
# !! SET THIS to the absolute path of this repo on your quobyte storage !!
# ---------------------------------------------------------------------------
BASE_DIR="/quobyte/jbsiegelgrp/<username>/path/to/chai_gh3_docking"

# ---------------------------------------------------------------------------
# Derived paths (do not edit)
# ---------------------------------------------------------------------------
JOB_LIST="${BASE_DIR}/job_list.txt"
INFERENCE_SCRIPT="${BASE_DIR}/run_chai_inference.py"

mkdir -p "${BASE_DIR}/logs"

# Read stem for this task (e.g. "39_CL3")
mapfile -t JOBS < "${JOB_LIST}"
JOB_STEM="${JOBS[$SLURM_ARRAY_TASK_ID]}"

FASTA_FILE="${BASE_DIR}/inputs/${JOB_STEM}.fasta"
RESTRAINTS_FILE="${BASE_DIR}/inputs/${JOB_STEM}.restraints"
OUTPUT_DIR="${BASE_DIR}/outputs/${JOB_STEM}"

mkdir -p "${OUTPUT_DIR}"

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------
# Initialise conda from the path already available in the environment.
# Do NOT use "module load conda/latest" — it conflicts if CONDA_EXE is set.
module load cuda/12.6.2
eval "$($CONDA_EXE shell.bash hook)"
conda activate /quobyte/jbsiegelgrp/software/envs/chai

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
echo "======================================================"
echo "  Chai-1 GH3 Docking Array Job"
echo "======================================================"
echo "  SLURM job ID   : ${SLURM_JOB_ID}"
echo "  Array task     : ${SLURM_ARRAY_TASK_ID}"
echo "  Node           : $(hostname)"
echo "  GPU            : ${CUDA_VISIBLE_DEVICES:-unset}"
echo "  Job stem       : ${JOB_STEM}"
echo "  FASTA          : ${FASTA_FILE}"
echo "  Restraints     : ${RESTRAINTS_FILE}"
echo "  Output dir     : ${OUTPUT_DIR}"
echo "======================================================"

# ---------------------------------------------------------------------------
# Run inference
# ---------------------------------------------------------------------------
python "${INFERENCE_SCRIPT}" \
    --fasta        "${FASTA_FILE}" \
    --output_dir   "${OUTPUT_DIR}" \
    --restraints   "${RESTRAINTS_FILE}" \
    --seed         42 \
    --num_trunk_recycles    3 \
    --num_diffn_timesteps  200

echo "Done. Results in ${OUTPUT_DIR}"
echo "======================================================"
