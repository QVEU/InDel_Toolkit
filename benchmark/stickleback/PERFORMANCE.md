# Stickleback performance measurements

These measurements were carried over from [QVEU/stickleback commit 5953d1b](https://github.com/QVEU/stickleback/commit/5953d1b0e3c56a18f5fc568f407971ec9178b519). The mapper and generator are byte-for-byte identical in Toolkit. These are historical measurements, not a new benchmark of the integration. The original environment lock in that source commit differs from Toolkit’s combined lock only by the absence of Biopython.

Measured on 2026-12-05 using the included Linux x86-64 Conda environment (Python 3.12.16). The shared host exposed 9 logical CPUs. Each setting was run three times, alternating the upstream baseline and corrected code. Process startup and file I/O are included. No profiler was active during these measurements.

Baseline commit: `7d713e7bebfdf54d3b3f5d02c5df8688b0e1df02`. The fixed code is the version in this change; its SHA-256 and all raw runs are recorded in [the benchmark JSON](results_2026-12-05.json).

| Mode | Version | Median seconds | Range (seconds) | Peak RSS (MiB) | Called records/pairs |
|---|---|---:|---:|---:|---:|
| max-dist 0, 1 worker(s) | baseline | 1.47 | 1.02–1.94 | 33.8 | 59,581 |
| max-dist 0, 1 worker(s) | fixed | 1.57 | 1.29–1.92 | 34.4 | 59,581 |
| max-dist 0, 4 worker(s) | baseline | 1.25 | 0.71–1.26 | 51.8 | 59,581 |
| max-dist 0, 4 worker(s) | fixed | 1.25 | 0.82–1.61 | 51.0 | 59,581 |
| max-dist 2, 1 worker(s) | baseline | 1.39 | 1.33–1.46 | 36.3 | 61,844 |
| max-dist 2, 1 worker(s) | fixed | 1.67 | 1.56–2.88 | 36.1 | 61,755 |
| max-dist 2, 4 worker(s) | baseline | 1.52 | 1.01–3.22 | 51.9 | 61,844 |
| max-dist 2, 4 worker(s) | fixed | 2.37 | 1.04–2.50 | 52.2 | 61,755 |

RSS is the maximum reported by `os.wait4` across the three runs. For multiprocessing this is **not total concurrent memory summed across workers**. Wall times on the shared host vary; small differences should not be interpreted as a stable speedup. These synthetic timings do not establish real-data accuracy or extrapolated runtimes for much larger datasets.

## Interpretation

The dataset contains 100,000 paired 150-base reads with 70% clean-insert category and 30% no-insert category, the generator's default 0.2% substitution error, and a 5,000-base template containing a tandem duplication. Both versions used pigz 2.8 with two requested threads per input.

Exact mode produced identical site counts before and after the fixes: 59,581 placed pairs. Fuzzy mode now places 61,755 instead of 61,844 pairs; 130 pairs are explicitly ambiguous, including 89 previously counted placements. All retained counts are a subset of the baseline counts. One and four workers give identical results within each version/mode.

No general throughput speedup is claimed for the corrected Illumina mapper. Input validation and ambiguity checks do additional work. Profiling identified FASTQ parsing as a bottleneck; compiled sequence/quality validators, avoiding error-message construction on valid records, and a fast path for ordinary `+` separators reduce that overhead. Existing bounded block queues, per-worker template indexes, pigz support, and the fuzzy seed prefilter are retained.

More workers do not guarantee faster processing: this small shared-host benchmark has substantial variance, especially for fuzzy mode. Compare `--procs 1` and `--procs 4` on representative data before choosing a larger allocation. Memory increases with workers and queued blocks, not with the total number of input records.

## Reproduce with this version

```bash
python benchmark/stickleback/simulate_reads.py --out results/benchmark --n-pairs 100000 --seed 11 \
  --query AGCGGGAGACCGGGGTCTCTGAGCG --weights clean=0.7,no_insert=0.3
python benchmark/time_run.py --repeats 3 -- python lib/stickleback_illumina.py \
  -1 results/benchmark/R1.fastq.gz -2 results/benchmark/R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t results/benchmark/template.fasta \
  -o results/benchmark/calls --procs 1 --max-dist 0 --progress 0
```

Repeat with `--procs 4` and/or `--max-dist 2`. For the baseline in the standalone repository, extract `stickleback_illumina.py` from the commit above into a separate file and run it with the same environment and input. The wrapper reports JSON and suppresses mapping stdout.
