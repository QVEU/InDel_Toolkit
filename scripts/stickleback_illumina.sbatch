#!/bin/bash
#SBATCH --job-name=stickleback_illumina
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=OUT/%x_%j.out
# Paired-end insertion-site mapping for one sample.
# USAGE: sbatch scripts/stickleback_illumina.sbatch R1.fastq.gz R2.fastq.gz QUERY template.fasta out/prefix [extra options]
#   extra options are passed through, e.g. --circular, --max-dist 2, --flank 16
# Many samples: one job each, e.g.
#   for r1 in fastq/*_R1_001.fastq.gz; do
#     s=$(basename "$r1" _R1_001.fastq.gz)
#     sbatch scripts/stickleback_illumina.sbatch "$r1" "${r1/_R1_/_R2_}" QUERY template.fasta "out/$s" --circular
#   done
set -euo pipefail
if [ $# -lt 5 ]; then
    echo "USAGE: sbatch $0 R1.fastq.gz R2.fastq.gz QUERY template.fasta out/prefix [extra options]" >&2
    exit 1
fi
R1=$1; R2=$2; QUERY=$3; TEMPLATE=$4; OUT=$5; shift 5

# Environment: the "indel-toolkit" conda env (see environment.yml); set STICKLEBACK_ENV to use another.
# If your cluster provides conda as a module, load it first, e.g. module load miniconda3
set +u   # conda's activation scripts reference unset variables
if command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"
    conda activate "${STICKLEBACK_ENV:-indel-toolkit}"
else
    echo "conda not found; falling back to the cluster python module" >&2
    module load python
    module load pigz 2>/dev/null || true
fi
set -u

mkdir -p "$(dirname "$OUT")"
# Submit from the repository root, or set INDEL_TOOLKIT_DIR to its absolute path.
TOOLKIT_DIR=${INDEL_TOOLKIT_DIR:-$SLURM_SUBMIT_DIR}
# R1 and R2 are each decompressed by pigz in parallel with the Python process, which maps the
# reads in SLURM_CPUS_PER_TASK - 1 worker processes (its own default; raise --cpus-per-task to
# allocate more workers, then measure whether throughput improves).
python "$TOOLKIT_DIR/lib/stickleback_illumina.py" -1 "$R1" -2 "$R2" -q "$QUERY" -t "$TEMPLATE" -o "$OUT" \
    --threads 2 "$@"
