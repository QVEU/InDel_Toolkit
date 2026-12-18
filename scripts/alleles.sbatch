#!/usr/bin/env bash
#SBATCH --job-name=indel-alleles
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=indel-alleles-%j.log

set -euo pipefail

# Usage from the Toolkit checkout:
# sbatch scripts/alleles.sbatch -1 R1.fastq.gz -2 R2.fastq.gz -t ref.fasta -o new_output
# Older MANIFEST SAMPLE OUTPUT submissions remain supported.
# Activate the Toolkit environment before sbatch. Five allocated CPUs = four
# worker processes plus the streaming/SQLite coordinator, with BLAS threads off.
# Direct submissions run all pairs unless --max-pairs or MAX_PAIRS is supplied.
: "${INDEL_TOOLKIT_DIR:=${SLURM_SUBMIT_DIR:?Submit from the Toolkit checkout or set INDEL_TOOLKIT_DIR}}"
: "${MODE:=call}"
if [[ $# -eq 0 ]]; then
    printf 'Usage: sbatch scripts/alleles.sbatch -1 R1 -2 R2 -t REFERENCE -o OUTPUT\n' >&2
    exit 2
fi
case "$MODE" in audit|call|insertions|deletions) ;; *) printf 'Invalid MODE\n' >&2; exit 2;; esac
# Keep the working SQLite database on node-local disk; shared filesystems such as GPFS
# make its per-batch inserts I/O bound. It is moved into the output directory at the end.
export INDEL_TOOLKIT_SCRATCH="${INDEL_TOOLKIT_SCRATCH:-${TMPDIR:-/tmp}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
CPUS=${SLURM_CPUS_PER_TASK:-5}
WORKERS=$((CPUS > 1 ? CPUS - 1 : 1))
if [[ $# -eq 3 && "$1" != -* ]]; then
    # Preserve the original manifest-based submission and its pilot default.
    ARGS=("$1" --sample "$2" -o "$3")
    : "${MAX_PAIRS:=100000}"
else
    ARGS=("$@")
    : "${MAX_PAIRS:=0}"
fi
if [[ "$MAX_PAIRS" != 0 ]]; then ARGS+=(--max-pairs "$MAX_PAIRS"); fi
cd "$INDEL_TOOLKIT_DIR"
python -m indel_toolkit "$MODE" "${ARGS[@]}" --workers "$WORKERS"
