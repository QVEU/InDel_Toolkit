# Shared DNA allele caller, version 0.1.0

This is the first conservative implementation of the Toolkit redesign for **fragmented amplicon libraries without UMIs**. Insertions, deletions, substitutions, and complex replacements use the same reference, alignment, mate handling, counting, and reporting code. The old `lib/smelt.py`, `lib/stickleback_illumina.py`, and long-read script remain unchanged.

The caller is **experimental**. Its defaults are explicit ranking/filtering settings, not calibrated confidence probabilities. The bundled tests and synthetic benchmark establish specific software behaviors. The actual NS5 FASTQs, parental construct sequence, primer intervals, and matched experimental controls have not been validated by this implementation.

## Call indels from FASTQ and a reference

A JSON input file is optional. Supply the FASTQs, reference, and a new output directory directly:

```bash
python -m indel_toolkit call \
  -1 examples/alleles/R1.fastq -2 examples/alleles/R2.fastq \
  -t examples/alleles/reference.fasta \
  -o results/shared-example --workers 2
```

This processes all reads and calls both insertions and deletions. The complete `alleles.tsv` also retains substitutions and combined changes. Use `insertions` or `deletions` instead of `call` for the corresponding filtered table. Use `audit` for coverage/QC without allele-frequency tables. Omit `-2` for single-end data.

No `init`, `validate`, sample label, query motif, target annotation, or designed-variant catalog is needed for this workflow. Input and setting checks run automatically. The sample label defaults to the R1 filename without its FASTQ extension; `--sample` can override it. Reference identity, input paths and effective settings are recorded automatically in `run.json` alongside the results. An existing output directory is rejected.

The example has four fragments: one reference fragment and three allele fragments (an insertion, a deletion, and a substitution). Its JSON example additionally declares an uncovered allele for demonstrating missingness, so that optional configuration produces one extra, unobservable catalog row.

Use the existing Toolkit Conda environment or `pip install -r requirements.txt`. Run from the checkout. Optionally install the console entry point with `python -m pip install --no-deps -e .`; `indel-toolkit` then replaces `python -m indel_toolkit`. Python 3.11+ is required; the existing environment uses Python 3.12.

`--min-baseq`, `--anchor`, and `--max-indel` change the minimum base quality, required flanking sequence, and maximum indel length. Defaults are 25, 12, and 100 respectively. These options also override an optional configuration file and are saved in the effective settings. Other advanced settings remain available through that file.

## Your NS5 run

Run from the updated Toolkit checkout with the environment activated:

```bash
FASTQ_DIR=/data/lvd_qve/Sequencing_Data/QVEU_Seq_0213_DENV2_NS5FL_DMS_3cell_20260830_mcyl/260828_VH01023_103_AAF2H57HV/Analysis/1/Data/fastq
REFERENCE=/data/lvd_qve/QVEU_Code/sequencing/template_fastas/DENV2_16681_cdc_ref.fasta

python -m indel_toolkit call \
  -1 "$FASTQ_DIR/1_C636_repA_S1_R1_001.fastq.gz" \
  -2 "$FASTQ_DIR/1_C636_repA_S1_R2_001.fastq.gz" \
  -t "$REFERENCE" \
  -o out/1_c636_repA_indels --workers 4
```

This searches for sequence changes relative to the entire supplied reference. It does not need the exact NS5 interval or an insertion motif. Calls are relative to that reference; primer masking or protein annotation requires the corresponding optional information.

For Slurm, activate the environment and submit from the Toolkit checkout using the same input flags:

```bash
sbatch --cpus-per-task=5 scripts/alleles.sbatch \
  -1 "$FASTQ_DIR/1_C636_repA_S1_R1_001.fastq.gz" \
  -2 "$FASTQ_DIR/1_C636_repA_S1_R2_001.fastq.gz" \
  -t "$REFERENCE" \
  -o "$PWD/out/1_c636_repA_indels"
```

This requests five CPUs and runs four workers plus the coordinator. The direct Slurm command processes **all pairs by default**, matching the Python command. Add `--max-pairs 100000` for a prefix pilot. `MODE=insertions`, `MODE=deletions`, or `MODE=audit` selects another command. The script retains the older `MANIFEST SAMPLE OUTPUT` argument form, including its 100,000-pair default; `MAX_PAIRS=0` still selects all pairs for that older form.

The script's 8 GB memory and 24-hour time limits are starting allocations, not measured full-library requirements. The new caller's runtime is not established by the older Stickleback timing. A prefix pilot measures execution and allows inspection but is not random sampling for frequency estimates.

## Optional configuration

A JSON configuration is useful for reusing advanced settings, primer masks, a CDS annotation, a design catalog, or relationships between samples. It is not required for reference-based indel discovery. Existing commands continue to work:

```bash
python -m indel_toolkit call examples/alleles/assay.json \
  --sample example -o results/configured-example --workers 2
```

`--sample` can be omitted for a configuration containing only one sample. Use either a configuration file or direct `-1/-2/-t` inputs; mixing them is rejected. The optional `init` command writes a configuration and `validate` checks one independently, but neither is part of the direct-input workflow. In configurations, `candidate_insert_sequences` records hypotheses only and does not filter insertion calls.

### Configuration fields

The JSON manifest is versioned (`schema_version: 1`); relative file paths resolve against the manifest directory. All reference intervals are **zero-based, half-open**, independent of CDS strand. The reference SHA256 hashes its uppercase nucleotide sequence, excluding FASTA headers/whitespace. The identifier is checked separately.

| Field | Meaning |
| --- | --- |
| `reference` | `path`, `id`, `sequence_sha256`, and `parental_verified` |
| `architecture` | This release supports `fragmented_amplicon` |
| `counting_unit` | `read_pairs`; no UMI or coordinate deduplication |
| `target_intervals` | Optional allowed intervals; empty means the whole reference is audited, not inferred to be NS5 |
| `primer_masks` | Known primer binding intervals excluded from allele evidence and reference callability |
| `cds` | Optional `{ "start": 0, "end": 900, "strand": "+" }`; use actual complete CDS coordinates |
| `designs_verified` | Whether the literal edit catalog is experimentally documented |
| `designs` | IDs with reference-oriented DNA replacements; see below |
| `candidate_insert_sequences` | Unverified sequence hypotheses retained for provenance only |
| `samples` | FASTQs, sample ID, stage, biological/PCR replicates, and matched `input_sample` |
| `settings` | Explicit alignment, quality, anchoring, pairing, and search limits |

A design replaces reference `[start,end)` with `alternate`:

```json
{
  "designs": [
    {"id": "example_insertion", "edits": [[250, 250, "CCAGGTGGT"]]},
    {"id": "example_deletion", "edits": [[280, 286, ""]]},
    {"id": "example_complex", "edits": [[250, 251, "A"], [280, 286, ""]]}
  ]
}
```

These coordinates are synthetic examples, **not NS5 design annotations**. Supply inserted DNA in the forward-reference orientation; encode the reverse complement as a separate design when applicable. A query motif is insufficient to fill in a complete cassette or junction scar. Sequence-equivalent designs share a row/count. Catalog designs spanning disconnected regions cannot be established as a complete haplotype from unlinked reads and may remain unobservable.

An empty primer list cannot remove unknown primer contributions. Supply primer masks when known. This release masks reference binding intervals but does not identify or trim adapters automatically. Remove known adapter/read-through contamination with an appropriate preprocessing workflow (for example Cutadapt), preserve synchronized mates and qualities, and record the preprocessing command separately. Masking synthetic primer bases is needed even when their sequence happens to match the reference.

## Calling and evidence rules

1. Strictly parse Phred+33 FASTQ, gzip if the path ends in `.gz`; reject truncated records, unequal mate counts, and mismatched names. No read/coordinate deduplication occurs.
2. Locate each read on either strand using exact placements or indexed reference seeds. Unique high-quality seeds are required for reference placement. Candidate windows include configurable indel padding. No seed, excessive candidates, or too many optimal alignment paths yields an explicit unresolved/unplaced outcome rather than a guessed call.
3. Align the **entire observed query** to each candidate reference window with Biopython's semiglobal affine-gap aligner. Only unused reference ends are free. Substitution scores are `2 + log(P(base | reference, Phred))`, with explicit gap-open/extension penalties. All competing paths consume the same query bases. These are scores, not pair-HMM probabilities or posterior confidence.
4. Compare gapped and ungapped substitution explanations. An insertion/deletion requires a configurable score advantage over the best ungapped explanation. Alternative optimal local sequences/placements remain unresolved. The search does not enumerate every suboptimal gapped path or explicitly rescore every design-catalog haplotype; a calibrated likelihood caller is a later extension.
5. Require actual net additional/removed sequence and quality-supported alignment on both sides of the full repeat-equivalence interval. Outer junction anchors must be unique in the supplied reference. The default is 12 aligned bases on each side, minimum Q25. This deliberately sacrifices recovery in repeats and read ends. All bases of an accepted variant-containing read/consensus currently must meet the quality threshold; low-quality variant reads are retained as unresolved. A high-quality background SNP is represented with the indel, not rejected by a peptide-identity test.
6. Form a quality-aware, ungapped dovetail consensus for uniquely supported mate overlaps. High-quality disagreements become `N`/uncertain evidence. Indel-disagreeing overlaps stay separate. Nonoverlapping mates are never concatenated. One mate spanning an event can suffice when the other is uninformative; reliable conflict, unresolved competing mate placement, discordant orientation, or excessive fragment span excludes the pair from confident counts. Same-strand/overlong pairs are flags, not a complete chimera detector.
7. Canonicalize the **observed local sequence** as a trimmed DNA replacement. Equivalent gap/substitution decompositions are not treated as different mutational mechanisms. Pure indels are left-normalized and retain their equivalent start range. A duplicated tract may be represented as a sequence-equivalent insertion: the data do not prove the biochemical duplication mechanism. Nearby substitutions plus an indel become a replacement. Disconnected local alleles remain separate and are never exported as a whole-NS5 haplotype.
8. Translate only after calling DNA, if a complete CDS is provided. Report synonymous/nonsynonymous, in-frame or frameshift consequences and changed peptide sequence. Downstream translation uses the reference background and is labeled a prediction. Protein repeats do not move DNA coordinates.

Candidate detection is sequence-general; it does not require the exact insert motif. A seed must still exist outside the event; highly divergent or seedless reads are not recovered in this release. Default `max_indel: 100` and `max_fragment: 2000` bound supported searches; adjust only with suitable validation. Primer masking, repeat equivalence, and conservative full-read quality checks can reduce observability substantially.

## Outputs and denominators

| File | Contents |
| --- | --- |
| `alleles.tsv` | Authoritative local DNA alleles, design labels, counts, callable depth, orientation counts, repeat ranges, VCF-compatible alleles, protein annotation |
| `coverage.tsv` | Ordinary mapped pair depth and high-quality reference-base pair depth per nucleotide; neither is automatically junction-callable depth |
| `unresolved.tsv` | Pair outcome/rejection reasons, including QC/off-target/unplaced reasons |
| `evidence.jsonl.gz` | Read IDs, original sequences/qualities, alignment coordinates, edits, ranking scores, ungapped competitor score, mate/overlap outcomes |
| `fragments.sqlite3` | Pair-level sufficient statistics, preserving abundance; disk-backed aggregation and spatial indexing |
| `run.json` | Effective manifest, reference hash, input metadata, versions, thresholds, accounting, timing, completeness, and warnings |
| `insertions.tsv` / `deletions.tsv` | Optional filtered views selected by the corresponding command; complex alleles stay intact |

The primary count unit is a **read pair**, not a distinct original molecule. The SQLite aggregation is computational compression only: repeated observations retain their full multiplicity, including PCR duplicates. With single-end input, `run.json` records `single_reads`; count column names remain the same.

For each observed or catalog allele, the comparison window covers the allele's entire repeat-equivalence interval plus both anchors. Each pair contributes at most once to a category:

- `alternate_pairs`: that complete local allele is supported. A complex allele does not also vote for a pure constituent insertion/deletion in the primary table.
- `reference_pairs`: one read or a valid consensus spans the complete comparison window with high-quality reference sequence, after masks. Reads outside the edit cannot vote for the reference.
- `other_local_allele_pairs`: the window is observable but supports another local allele. A reference-supporting segment elsewhere in the same fragment does not erase an alternate call.
- `informative_pairs`: alternate + reference + other. `alternate_fraction` uses this denominator, never total reads or motif-containing reads.
- `overlapping_unresolved_pairs`: mapped fragments overlapping the locus that do not meet one of those criteria, including inadequate junction coverage. Globally unplaced reads cannot be assigned to a locus and appear only in global accounting.

Two separate unmerged mates do not jointly create a junction-spanning denominator across an unsequenced gap. Overlapping intervals are deduplicated at the pair level. A designed allele with no informative observations has `NA` frequency, not a measured zero. Undeclared alleles that were never observed are absent from that run's table; their absence must not be converted to zero.

Raw mapped coverage includes provisional coordinates from unresolved placements and can span inferred deletions. It is a placement audit, not measured base support. High-quality reference-base coverage excludes deleted/changed bases but can still project across insertion boundaries; only the allele-specific interval queries determine insertion callability.

Insertion/deletion length changes can alter how often a fragment spans an event. The callable fraction is **not corrected for allele-dependent capture, fragmentation, PCR, or read-span bias**. Compare matched controls and simulated/known mixtures before interpreting small differences. Forward/reverse columns describe first mapped mate/consensus orientation per supporting pair; they are not independent molecule counts or formal strand-bias tests.

Evidence defaults to the first 10,000 nonreference records and is explicitly labeled prefix sampling in `run.json`. Set `--evidence-limit 0` for all nonreference evidence. Original alignments/qualities remain recoverable from the FASTQs; reference-only records are not copied into the evidence file. `--hash-inputs` adds SHA256 for original compressed/uncompressed input files in a separate I/O pass; otherwise size and nanosecond modification time are recorded. All-reference and unused reads are still included in global QC accounting.

Memory is bounded by the reference, a fixed number of submitted batches, and capped aggregation buffers; fragment signatures and allele catalogs live on disk. Final counting aggregates weighted interval endpoints and sweeps all requested allele windows. It avoids the former repeated fragment-ID queries for each allele. Each pair still contributes at most once per category, and two mates cannot jointly create a spanning observation. One versus multiple workers and different batch sizes must produce identical scientific tables.

## Runtime and recounting

The log and `run.json` now separate `stage_seconds.processing`, `coverage`, and `summary`. Processing includes FASTQ parsing, worker alignment, evidence output and fragment-database writes. Summary is serial, so additional workers do not accelerate it. Coverage and unresolved TSVs are written before summary starts. `phase` distinguishes processing, summarizing and complete; `complete` becomes true only after successful final counting. These stage markers do not implement resume.

To test final counting on an **already completed** calling run without rereading its FASTQs:

```bash
python -m indel_toolkit recount out/pilot/results -o out/pilot/recount
cmp out/pilot/results/alleles.tsv out/pilot/recount/alleles.tsv
```

Run the recount in a batch allocation (one CPU is sufficient), using the Toolkit environment. It opens the source database read-only and writes a new `alleles.tsv` and `recount.json`, including summary runtime. It needs the original reference, or `-t reference.fasta` pointing to the same reference ID and sequence checksum. FASTQ files are not needed. A recount directory is not a full run directory for `export-counts`; use the original completed run. Existing output directories, interrupted runs, audits and inconsistent saved counts are rejected. Do not delete a source database's WAL/SHM files.

Temporary summary tables use SQLite's disk-backed temporary storage and disappear when its connection closes; only `fragments` is required in the retained database. The old auxiliary `alleles`, `supports`, `spans` and `span_bounds` tables are no longer created in new runs. SQLite temporary-file placement can be controlled with `SQLITE_TMPDIR` set to a writable directory with sufficient space, preferably node-local scratch when available. Final runtime and temporary disk requirements still depend on signature diversity and allele count; pilot timings are not a linear full-library ETA.

The reproducible summary benchmark is `benchmark/alleles/counting.py`. For an old/new comparison, extract the old implementation first:

```bash
git show 9bfda056898a3299612d09e58724ac955e87ee0b:indel_toolkit/pipeline.py > /tmp/old_pipeline.py
PYTHONPATH=. python benchmark/alleles/counting.py \
  --legacy-module /tmp/old_pipeline.py --output /tmp/count-benchmark
```

Seed 20261217 produced 49,549 distinct signatures representing 522,888 weighted pairs and 495 normalized alleles. On the development machine, final counting took 15.26 s with the previous SQL implementation and 1.72 s with interval sweeps; complete allele TSVs were byte-identical. This synthetic summary-only result does not establish cluster speedup or experimental calling accuracy. The recorded result is `benchmark/alleles/counting_results_seed20261217.json`.

## Counts and selection

```bash
python -m indel_toolkit export-counts out/input out/selected -o counts.tsv
python -m indel_toolkit compare --input out/input --selected out/selected \
  --min-input 10 -o descriptive_ratios.tsv
```

Runs must use compatible references/settings/masks/targets/counting units. `compare` also requires explicit input/selected stage metadata and the selected sample's matched `input_sample`. The count export preserves biological and PCR replicate identifiers. Use the same declared design catalog in all samples to distinguish observable zero counts from unevaluated alleles. Discovery-only rows missing in another run remain `NA`.

`compare` produces **descriptive log2 local-frequency ratios**, not fitness estimates. The minimum input count is an explicit screening parameter. Absent/low input, zero selected counts, and unobservable alleles are flagged and have no finite score; no pseudocount manufactures a result. Replicate uncertainty, amplification models, and Enrich2/DiMSum-specific interfaces are **not implemented**. Validate the chosen downstream inference and indel count interface separately before using the words lethal or tolerant.

## Validation and next steps

The regression suite includes the four diagnostic reference near-matches (`CAAGGTGGT`, `CCATGTGGT`, `CCAGGTGGC`, `CCAGGTTGT`), true insertions beside them, replacements, duplicated sequence, simple and SNP-associated deletions, strand reversal, repeats, masks, end effects, mate conflict, disconnected mates, VCF conversions, protein frames, malformed inputs, and deterministic parallel counting.

Run the held-out benchmark independently:

```bash
python -m benchmark.alleles.benchmark -o benchmark-result.json
python -m pytest -q
```

The recorded seed 20261206 has 1,200 synthetic cases: 200 reference, 200 true insertions, 200 deletions, 200 SNP-plus-deletions, 200 one-flank observations, and 200 motif-creating substitutions. It calls all simple indels correctly, resolves 186/200 SNP-plus-deletions correctly, and leaves the remaining 14 unresolved for inadequate coverage of the additional SNP's flank. All one-flank cases remain unresolved. No indel false calls occur in 400 negative cases; the one-sided 95% upper bound is still approximately **0.75%**, far too weak to establish the error floor needed at 77 million pairs. Uniform Q35 simulations do not model real error calibration.

Next experimental validation requires representative real pairs, verified parental/negative controls, positive indel mixtures, known full designs and primer masks, and a benchmark stratified by read position/quality/event length. Difficult-junction recovery, indel-aware overlap consensus, per-amplicon assignment, explicit catalog-haplotype competition, experimental error calibration, and replicate-aware fitness inference remain subsequent milestones. Do not replace the full legacy production workflow on the strength of this synthetic suite alone.

Primary implementation references: [Biopython alignment documentation](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html), [Cutadapt](https://github.com/marcelm/cutadapt), [Enrich2](https://doi.org/10.1186/s13059-017-1272-5), and [DiMSum](https://doi.org/10.1186/s13059-020-02091-3).
