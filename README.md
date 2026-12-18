# InDel Toolkit

Insertion and deletion analysis in one repository.

The new **shared DNA allele caller** (`python -m indel_toolkit`) is an experimental replacement for separate insertion/deletion calling in **fragmented amplicon libraries without UMIs**. It retains substitutions and complex local alleles, resolves mates before counting, and reports junction-callable pair denominators. Insert-like motifs alone do not establish insertions. Supply FASTQs and a reference directly; a JSON configuration is optional. See the [shared caller guide](docs/allele_calling.md) for commands and validation limits.

The existing commands remain available for reproducibility:

- **Smelt** (`lib/smelt.py`) reads a SAM alignment, finds deletions of a chosen nucleotide length, and checks which codons were removed.
- **Stickleback Illumina** (`lib/stickleback_illumina.py`) maps known insertions directly from single-end or paired-end FASTQ, including `.gz` files.
- **Legacy Stickleback** (`lib/stickleback.py`) retains the older SAM-based long-read command.

Use this repository for both Smelt and Stickleback Illumina; no separate Stickleback checkout is needed. See the [Stickleback guide](docs/stickleback_illumina.md) for all options, coordinates, output formats, and migration from the standalone repository.

## Install

Use Linux or macOS with [Conda/Miniforge](https://github.com/conda-forge/miniforge). Run commands below from the repository directory.

~~~bash
git clone https://github.com/QVEU/InDel_Toolkit.git
cd InDel_Toolkit
conda env create -f environment.yml
conda activate indel-toolkit
python lib/smelt.py --help
python lib/stickleback_illumina.py --help
python -m indel_toolkit --help
python -m pytest -q
~~~

The environment uses Python 3.12 and includes Biopython, edlib for approximate query matching, pigz for gzip decompression, the older Stickleback dependencies, and pytest. `multiprocessing` is part of Python; do not install it separately. The package that supplies `Bio` is **biopython**.

On **Linux x86-64**, reproduce the validated builds with `conda create -n indel-toolkit --file conda-linux-64.lock.txt` instead of YAML environment creation. The lock includes package hashes. Use the YAML on macOS or other architectures.

With Mamba or Micromamba, replace environment creation with `mamba env create -f environment.yml` or `micromamba create -f environment.yml`, then activate `indel-toolkit` with that manager.

If Conda is unavailable, use Python 3.12 and a virtual environment:

~~~bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
~~~

To update an existing Conda environment, run `conda env update -f environment.yml --prune`. For an exact record of a successful installation, save `conda list --explicit > environment-linux-64.lock.txt` (use your actual platform in the filename). Explicit exports are platform-specific; `environment.yml` is a version-bounded specification, not a lock file.

## Quick start: insertions and deletions

```bash
python -m indel_toolkit call \
  -1 examples/alleles/R1.fastq -2 examples/alleles/R2.fastq \
  -t examples/alleles/reference.fasta \
  -o results/indels --workers 4
```

This runs all pairs and writes `results/indels/alleles.tsv`, including insertions, deletions, substitutions, and combined changes. No `init` or `validate` step is needed; settings are recorded automatically with the results. Replace `call` with `insertions` or `deletions` for a filtered report. The [guide](docs/allele_calling.md) includes your NS5 command, optional configuration, and Slurm submission.

### Run every sample in a folder on Slurm

From the repository directory, with the environment activated, this submits one job per sample. It pairs each `*_R1_001.fastq.gz` with its `*_R2_001.fastq.gz` mate (Illumina naming; adjust the suffix for other naming schemes):

```bash
FASTQ_DIR=/path/to/fastq
REFERENCE=/path/to/reference.fasta
OUT=results/allele_calls
mkdir -p "$OUT"

for R1 in "$FASTQ_DIR"/*_R1_001.fastq.gz; do
  R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}"
  SAMPLE=$(basename "$R1" _R1_001.fastq.gz)
  if [[ ! -f "$R2" ]]; then echo "skip $SAMPLE: no R2"; continue; fi
  if [[ -e "$OUT/$SAMPLE" ]]; then echo "skip $SAMPLE: output exists"; continue; fi
  sbatch --cpus-per-task=9 --mem=64G --time=72:00:00 --job-name="indel-$SAMPLE" \
    --output="$OUT/$SAMPLE.%j.log" \
    scripts/alleles.sbatch -1 "$R1" -2 "$R2" -t "$REFERENCE" -o "$OUT/$SAMPLE"
done
```

- `scripts/alleles.sbatch` runs one fewer worker than the CPUs requested, so `--cpus-per-task=9` gives 8 workers plus the coordinator. A single coordinator process reads the FASTQs and aggregates results, so throughput levels off at a few thousand pairs per second; more than about 8 workers rarely helps, and fewer CPUs per job lets more samples run at once.
- The script builds the working SQLite database in `$TMPDIR` (else `/tmp`) and moves it into the output folder at the end. On shared filesystems such as GPFS, NFS, or Lustre, building it in place made a 45-million-pair sample take more than a day with workers mostly idle. Override with `INDEL_TOOLKIT_SCRATCH=/path/to/local/disk`; the database can reach tens of GB for samples with tens of millions of pairs, so the location needs that much free space (check with `df -h`). Outside Slurm, pass `--scratch DIR`.
- The final allele summary loads every fragment interval, roughly 0.4 GB per million read pairs, on top of about 2 GB of SQLite cache and ~100 MB per worker. `--mem=64G` covers samples up to roughly 100 million pairs. Check real usage with `sacct -j JOBID --format=MaxRSS` and adjust.
- Expect roughly 4 hours per 50 million pairs (an estimate from about 3,500 pairs per second); set `--time` with margin, since results are written only when a run completes.
- Each sample writes `$OUT/<sample>/` and a log `$OUT/<sample>.<jobid>.log`. Output folders must not already exist, so the loop skips finished samples and can be rerun after failures; delete a sample's folder to rerun it.
- Prefix `sbatch` with `echo` to preview the submissions. Set `MODE=insertions` or `MODE=deletions` before `sbatch` for filtered reports, or `MAX_PAIRS=100000` for a quick pilot (then delete the pilot folders before the full run).

### Shared caller runtime

Read mapping dominates runtime and scales with `--workers` up to the coordinator's limit (see above). The allele summary that builds `alleles.tsv` uses sorted in-memory interval lookups (since PR #6), replacing per-allele SQLite spatial queries whose cost grew with alleles × fragments; one 1,000,000-pair run previously spent about 27 of its 31.5 minutes in that step. On simulated 150-base paired reads, a 20,000-pair run fell from 215 s to 12 s with byte-identical outputs, and 200,000 pairs with 17,546 alleles took 7 s to summarize. `fragments.sqlite3` now holds the `fragments`, `alleles`, and `supports` tables; the `spans` and `span_bounds` index tables are no longer written.

## Quick start: Stickleback insertions

For new fragmented amplicon analyses, use the [shared caller example](docs/allele_calling.md#call-indels-from-fastq-and-a-reference). The historical motif-based command below remains unchanged; its placed counts can include one-flank and substitution-like evidence and must not be interpreted as validated insertions without independent junction checks.

The included five-pair FASTQ example needs no aligner or sequencing download:

~~~bash
python lib/stickleback_illumina.py \
  -1 examples/stickleback/R1.fastq -2 examples/stickleback/R2.fastq \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t examples/stickleback/template.fasta \
  -o results/stickleback/example --procs 1
~~~

Expected: **5 pairs**, one each classified as `placed`, `ambiguous`, `discordant`, `unplaced`, and `noQuery`. `results/stickleback/example_sites.csv` contains:

~~~csv
insPos_v,orientation,minD,count
101,+,0,1
~~~

Position 101 means insertion between template bases 100 and 101. Paired reads contribute at most one count. For your data, substitute the FASTQ paths, template, and query; omit `-2` for single-end reads. Add `--circular` only for a circular template, or `--max-dist 2` to allow up to two edits within the query match. Flanks still require exact unique k-mers. See the [full Stickleback guide](docs/stickleback_illumina.md).

## Quick start: Smelt deletions

No sequencing download or aligner is needed for this example.

~~~bash
python lib/smelt.py examples/deletion_reads.sam 3 results/deletions_3nt.tsv \
  examples/short_cds.fasta 0 39
~~~

The reference is a 39-base coding sequence. The five SAM records include two primary reads with a 3-base deletion, one with a 6-base deletion, one secondary alignment, and one undeleted read.

Expected result: **2 output rows**, both with raw deletion position **10** (1-based) and normalized codon start **9** (0-based). The secondary alignment is excluded. To select the 6-base deletion instead:

~~~bash
python lib/smelt.py examples/deletion_reads.sam 6 results/deletions_6nt.tsv \
  examples/short_cds.fasta 0 39
~~~

Expected result: **1 row**, with deleted codon starts `[9, 12]`.

## Smelt: run on your own data

~~~text
python lib/smelt.py INPUT.sam DELETION_SIZE OUTPUT.tsv TEMPLATE.fasta [START END]
~~~

~~~bash
# Example: a forward-strand CDS starts at reference base 101 and ends at base 1000.
# Both numbers here are hypothetical; substitute your annotated CDS coordinates.
python lib/smelt.py sample.sam 3 results/sample.tsv template.fasta 100 1000
~~~

- Align reads to the same reference FASTA before running Smelt. Input is **SAM**, not BAM; an existing BAM can be converted with `samtools view -h sample.bam > sample.sam` if samtools is installed separately.
- The FASTA must contain one nonempty record; its identifier must match SAM `RNAME`.
- `DELETION_SIZE` is a positive multiple of three, in nucleotides: 3 removes one codon, 6 removes two, and so on.
- `START` is the **0-based first coding base**. `END` is the **exclusive end**. Thus a 1-based inclusive annotated CDS `101..1000` becomes `100 1000`. Supply both or neither.
- The CDS is on the reference's forward strand and must be continuous. To analyze a reverse-strand gene, orient the reference accordingly and realign the reads.
- Codons are anchored at `START`; incomplete codons at alignment or CDS boundaries are excluded.
- If `START END` are omitted, a warning explains that the legacy translation frame is used: `START=1`, `END=template length`. This is a compatibility default, **not an inferred gene annotation**.

For the historical bundled data and its legacy frame:

~~~bash
python lib/smelt.py test/smelt_test.sam 3 results/bundled.tsv \
  lib/templates/puc19-ev71-twtainan1998_4643-bsmbi-and-bsai-free-deleted-1-annotations-1-7471.fasta \
  1 7471
~~~

This produces **3 rows**. The historical `test/smelt_test.csv` records the old behavior and is retained for provenance; it is not the expected output of the corrected code.

## Smelt: how calls are made

1. Read one SAM record at a time and validate its CIGAR and sequence lengths.
2. Exclude unmapped, secondary, supplementary, and other-reference records.
3. Ignore records without a deletion of the requested size before projecting or translating sequence.
4. Walk the CIGAR with separate reference and read coordinates, including `M = X I D N S H P`.
5. Restrict the comparison to complete codons inside the requested CDS.
6. Accept a single deletion of the requested size only if the translated read is explained by removing consecutive amino acids from the translated reference window.

Repeated amino acids are represented by the **leftmost equivalent deletion within the covered window**. This is protein-level normalization; its coordinate can differ from the raw CIGAR deletion. Additional amino-acid changes, ambiguous translations (`X`), mixed insertions/deletions, multiple deletions, and reference skips (`N`) overlapping the coding window are excluded from simple deletion calls. Their records are accounted for in the terminal summary.

Synonymous nucleotide substitutions are allowed because the protein sequence is unchanged. Smelt does not apply a mapping-quality threshold and is not a general-purpose variant caller.

## Smelt: output and coordinates

Output is **tab-separated, without a header**, even if the filename ends in `.csv`. The first 11 fields retain the SAM mandatory columns; optional SAM tags are not copied.

| Column | Meaning | Coordinate convention |
|---|---|---|
| 1–11 | Original SAM mandatory fields | SAM conventions |
| 12 | Start of the raw CIGAR deletion | 1-based reference position |
| 13 | Translated reference window | Complete codons only |
| 14 | Translated read window | Complete codons only |
| 15 | Normalized deleted codon starts, e.g. `[9, 12]` | 0-based reference positions |
| 16 | First normalized deleted codon start | 0-based reference position |

**Counting unit: one accepted primary SAM alignment.** Two mates supporting the same deletion can produce two rows; these are not deduplicated molecule counts.

The terminal summary reports total records, calls, and exclusion categories. Failed runs do not replace an existing output with a partial result.

### Changes from the older Smelt

- `=`, `X`, and `N` now advance the reference cursor correctly.
- `START END` are used to set the frame and region; they were previously ignored.
- Normalized codon positions now use consistent 0-based reference coordinates. For the bundled sample, old values `2781` and `2988` become `2782` and `2989`.
- Peptide comparison uses the complete covered codon window. An ambiguous terminal codon previously overlooked by the old comparison now excludes one bundled record: **4 old rows become 3**.
- Nonprimary alignments are excluded, and unsupported complex peptide changes are not coerced into a simple deletion.
- The 16-column layout remains, but downstream analyses should be rerun when adopting the corrected coordinates and filters.

## Tests

~~~bash
python -m pytest -q
~~~

The suite covers CIGAR operations, all three CDS offsets, reverse-strand SAM records, soft clipping, 3/6/9-base deletions, boundaries, malformed input, excluded alignment types, repeated-amino-acid normalization, both example datasets, and output preservation on failure. The Stickleback tests additionally cover insertion coordinates, orientation, circular templates, ambiguous query matches, malformed input, decompression failures, paired counting, and worker equivalence. Both suites use synthetic fixtures and small checked-in data; no external data download is needed.

## Smelt: speed and large files

Smelt streams SAM records and keeps only one record plus the reference in memory. It does not load the SAM into a DataFrame. Most alignments are rejected before translation, and peptide normalization uses a linear prefix/suffix comparison rather than a general string-difference algorithm.

Generate a reproducible 100,000-record benchmark with 5% target deletions:

~~~bash
python benchmark/generate_reads.py --out results/benchmark --reads 100000 --seed 11
python lib/smelt.py results/benchmark/reads.sam 3 results/benchmark/calls.tsv \
  results/benchmark/template.fasta 1 5000
~~~

Expected: **5,000 calls**. On Linux, prefix the mapping command with `/usr/bin/time -v` for wall time and peak resident memory. See [PERFORMANCE.md](PERFORMANCE.md) for measured comparisons and their limits.

## Older long-read Stickleback

The original long-read script and sample remain available:

~~~bash
python lib/stickleback.py test/stickleback_test.sam AGCGGGAGACCGGGGTCTCTGAGCG \
  lib/templates/puc19-ev71-twtainan1998_4643-bsmbi-and-bsai-free-deleted-1-annotations-1-7471.fasta
~~~

This legacy script is not the Illumina implementation and retains its previous behavior. For Illumina FASTQ, use `lib/stickleback_illumina.py` above. The regression suites cover Smelt and Stickleback Illumina; they do not validate the legacy long-read algorithm.

## Reference, license, and contact

Bakhache, W., Orr, W., McCormick, L. & Dolan, P. *Uncovering Structural Plasticity of Enterovirus A through Deep Insertional and Deletional Scanning.* Research Square (2024 preprint).

[MIT license](LICENSE). Report problems through [GitHub issues](https://github.com/QVEU/InDel_Toolkit/issues). Contact: Patrick.Dolan@nih.gov.
