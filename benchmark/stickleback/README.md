# Stickleback synthetic benchmark

Run these commands from the InDel Toolkit repository root. The generator and scorer
are imported unchanged from [QVEU/stickleback commit 5953d1b](https://github.com/QVEU/stickleback/commit/5953d1b0e3c56a18f5fc568f407971ec9178b519).

```bash
python benchmark/stickleback/simulate_reads.py --out results/stickleback/simulated \
  --n-pairs 10000 --seed 11 --query AGCGGGAGACCGGGGTCTCTGAGCG
python lib/stickleback_illumina.py \
  -1 results/stickleback/simulated/R1.fastq.gz -2 results/stickleback/simulated/R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t results/stickleback/simulated/template.fasta \
  -o results/stickleback/simulated/calls --procs 1
python benchmark/stickleback/compare_sites.py \
  --truth results/stickleback/simulated/truth.csv \
  --sites results/stickleback/simulated/calls_sites.csv
```

The default dataset has a 5,000-base template containing a tandem duplication,
150-base reads, 250–450-base fragments, and 0.2% substitution error.
`recipe.txt` records the settings and query. `truth.csv` records each pair's category,
insertion position, and orientation, plus a second site for chimeric pairs.
Use `--only CATEGORY` to isolate one category or `--weights clean=0.7,no_insert=0.3`
for a simpler timing dataset. `--seed` makes generation reproducible.

| Category | Interpretation |
|---|---|
| `clean` | Insert within a read with substantial flanking sequence |
| `no_insert` | Uninserted template sequence |
| `query_error` | Substitutions within the query; may require fuzzy matching |
| `low_flank` | Too little flank on one side; the other side may still anchor |
| `repeat_flank` | Repeated template sequence prevents unique placement |
| `terminal` | Near-end junctions at positions 2 or L in this generator |
| `n_bases` | Ambiguous bases can prevent query or flank matching |
| `chimeric` | Mates support different insertion sites |
| `empty_read` | Empty R1; the run must not crash |

These categories describe generation, not guaranteed classification after sequencing
errors and read clipping. The `terminal` category does not test the exact linear
endpoints 1 and L+1; the regression tests cover those separately.

The Illumina sites CSV is aggregated. The scorer compares reported
position/orientation combinations with true sites; it cannot join calls to individual
read IDs or establish read-level sensitivity and specificity. `--categories` filters
the truth table only, so use a matching `--only` dataset for category-specific scoring.
Synthetic performance does not establish accuracy on experimental data.

The imported tools also retain optional SAM generation (`--sam`) and legacy output
scoring (`--old`). They were originally developed for standalone `stickleback.0.3.py`;
Toolkit's legacy `lib/stickleback.py` is a different older version and was not validated
by that comparison.

See [PERFORMANCE.md](PERFORMANCE.md) and [raw results](results_2026-12-05.json) for the
historical timing runs and their limitations. The mapper's recorded SHA-256 still
matches `lib/stickleback_illumina.py` in this repository.
