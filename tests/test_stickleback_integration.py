"""Check Toolkit paths, external working directories, and the Slurm launcher."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "stickleback"
QUERY = "AGCGGGAGACCGGGGTCTCTGAGCG"


@pytest.mark.parametrize("workers", [1, 2])
def test_toolkit_cli_from_another_directory(tmp_path, workers):
    prefix = tmp_path / "results with spaces" / "calls"
    subprocess.run([
        sys.executable, str(ROOT / "lib" / "stickleback_illumina.py"),
        "-1", str(EXAMPLES / "R1.fastq"), "-2", str(EXAMPLES / "R2.fastq"),
        "-q", QUERY, "-t", str(EXAMPLES / "template.fasta"),
        "-o", str(prefix), "--procs", str(workers),
    ], cwd=tmp_path, check=True, capture_output=True, text=True)
    assert Path(str(prefix) + "_sites.csv").read_text() == (EXAMPLES / "expected_sites.csv").read_text()


@pytest.mark.parametrize("override", [False, True])
def test_slurm_launcher_resolves_toolkit_paths(tmp_path, override):
    """Emulate conda and Python; no scheduler or cluster installation is needed."""
    binaries = tmp_path / "bin"
    binaries.mkdir()
    conda = binaries / "conda"
    conda.write_text("#!/bin/bash\nif [ \"$1\" = shell.bash ]; then\n"
                     "  echo 'conda() { printf \"%s\\n\" \"$*\" > \"$ACTIVATION_LOG\"; }'\nfi\n")
    python = binaries / "python"
    python.write_text(f"#!{sys.executable}\nimport json, os, sys\n"
                      "with open(os.environ['ARGV_LOG'], 'w') as handle:\n"
                      "    json.dump(sys.argv[1:], handle)\n")
    conda.chmod(0o755)
    python.chmod(0o755)
    activation_log, argv_log = tmp_path / "activation.txt", tmp_path / "argv.json"
    env = os.environ.copy()
    for key in ("INDEL_TOOLKIT_DIR", "STICKLEBACK_ENV", "BASH_ENV", "ENV"):
        env.pop(key, None)
    env.update(PATH=str(binaries) + os.pathsep + env.get("PATH", ""),
               SLURM_SUBMIT_DIR=str(ROOT), ACTIVATION_LOG=str(activation_log),
               ARGV_LOG=str(argv_log))
    toolkit_dir, environment = ROOT, "indel-toolkit"
    if override:
        toolkit_dir, environment = tmp_path / "toolkit with spaces", "custom-env"
        env.update(INDEL_TOOLKIT_DIR=str(toolkit_dir), STICKLEBACK_ENV=environment)
    output = str(tmp_path / "results with spaces" / "sample")
    subprocess.run([
        "bash", str(ROOT / "scripts" / "stickleback_illumina.sbatch"),
        "reads 1.fastq.gz", "reads 2.fastq.gz", QUERY, "template with spaces.fa",
        output, "--circular", "--procs", "2",
    ], cwd=tmp_path, env=env, check=True, capture_output=True, text=True)
    assert activation_log.read_text().strip() == f"activate {environment}"
    assert json.loads(argv_log.read_text()) == [
        str(toolkit_dir / "lib" / "stickleback_illumina.py"),
        "-1", "reads 1.fastq.gz", "-2", "reads 2.fastq.gz", "-q", QUERY,
        "-t", "template with spaces.fa", "-o", output,
        "--threads", "2", "--circular", "--procs", "2",
    ]
