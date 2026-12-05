# Smelt performance measurements

For insertion mapping, see the separate [Stickleback performance measurements](benchmark/stickleback/PERFORMANCE.md).

Measured on 2026-12-05 using the included Linux x86-64 Conda environment (Python 3.12.16). The shared host exposed 9 logical CPUs. Each setting was run three times, alternating the upstream baseline and corrected code. Process startup and file I/O are included. No profiler was active during these measurements.

Baseline commit: `af12833cfc3644979bdbd20434a078dcc76d0bd0`. The fixed code is the version in this change; its SHA-256 and all raw runs are recorded in [the benchmark JSON](benchmark/results_2026-12-05.json).

| Mode | Version | Median seconds | Range (seconds) | Peak RSS (MiB) | Called records/pairs |
|---|---|---:|---:|---:|---:|
| 3-nt deletion | baseline | 12.74 | 12.68–13.12 | 70.4 | 5,000 |
| 3-nt deletion | fixed | 1.05 | 1.05–1.13 | 41.8 | 5,000 |

RSS is the maximum reported by `os.wait4` across the three runs. For multiprocessing this is **not total concurrent memory summed across workers**. Wall times on the shared host vary; small differences should not be interpreted as a stable speedup. These synthetic timings do not establish real-data accuracy or extrapolated runtimes for much larger datasets.

## Interpretation

On this 100,000-record, 150-base-read SAM with 5% 3-nt deletions, median runtime fell from 12.74 s to 1.05 s (**12.2× faster**) and peak RSS from 70.4 to 41.8 MiB (**about 41% lower**). Both versions called all 5,000 target records. Raw deletion coordinates were compared separately; the corrected normalized codon columns intentionally use the coordinate conventions documented in the README.

The main changes are early CIGAR filtering, translating only candidate coding windows, linear-time prefix/suffix peptide comparison, and removing pandas/numpy imports from Smelt. SAM input remains streamed; there is no in-memory table of all reads.

## Reproduce with this version

```bash
python benchmark/generate_reads.py --out results/benchmark --reads 100000 --seed 11
python benchmark/time_run.py --repeats 3 -- python lib/smelt.py \
  results/benchmark/reads.sam 3 results/benchmark/calls.tsv \
  results/benchmark/template.fasta
```

Omitting the CDS interval here deliberately matches the legacy frame used for the baseline comparison; it prints a warning on ordinary runs. For scientific analyses, provide the annotated CDS coordinates. The timing wrapper suppresses command stdout and reports JSON.

For the baseline, extract `lib/smelt.py` from the commit above into a separate file and run that file with the same arguments, interpreter, and dataset. Do not change your checked-out source to benchmark it.
