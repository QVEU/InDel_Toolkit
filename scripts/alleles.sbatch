#!/usr/bin/env bash
#SBATCH --job-name=indel-alleles
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=indel-alleles-%j.log

set -euo pipefail

# Usage: sbatch scripts/alleles.sbatch /absolute/assay.json SAMPLE /absolute/new_output
# Activate the Toolkit environment before sbatch. Five allocated CPUs = four
# worker processes plus the streaming/SQLite coordinator, with BLAS threads off.
# Start with the default 100,000-pair pilot; MAX_PAIRS=0 explicitly selects all.
: "${INDEL_TOOLKIT_DIR:=${SLURM_SUBMIT_DIR:?Submit from the Toolkit checkout or set INDEL_TOOLKIT_DIR}}"
: "${MODE:=call}"
: "${MAX_PAIRS:=100000}"
if [[ $# -ne 3 ]]; then
    printf 'Usage: sbatch scripts/alleles.sbatch MANIFEST SAMPLE NEW_OUTPUT\n' >&2
    exit 2
fi
case "$MODE" in audit|call|insertions|deletions) ;; *) printf 'Invalid MODE\n' >&2; exit 2;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
CPUS=${SLURM_CPUS_PER_TASK:-5}
WORKERS=$((CPUS > 1 ? CPUS - 1 : 1))
ARGS=()
if [[ "$MAX_PAIRS" != 0 ]]; then ARGS+=(--max-pairs "$MAX_PAIRS"); fi
cd "$INDEL_TOOLKIT_DIR"
python -m indel_toolkit "$MODE" "$1" --sample "$2" -o "$3" --workers "$WORKERS" "${ARGS[@]}"
