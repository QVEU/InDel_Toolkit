"""Build run settings from direct inputs or an optional JSON configuration."""
from dataclasses import asdict, dataclass, fields
import hashlib
import json
from pathlib import Path
from Bio import SeqIO
from .alleles import Edit, canonical_allele, normalize


@dataclass(frozen=True)
class Settings:
    anchor: int = 12
    min_baseq: int = 25
    min_read_length: int = 35
    max_indel: int = 100
    max_error_fraction: float = 0.15
    gap_open: float = 12.0
    gap_extend: float = 1.0
    score_margin: float = 5.0
    max_windows: int = 12
    max_paths: int = 64
    min_overlap: int = 25
    max_overlap_mismatch: float = 0.05
    max_fragment: int = 2000


def reference_data(path):
    records = list(SeqIO.parse(path, "fasta"))
    if len(records) != 1 or not records[0].seq:
        raise ValueError("Reference FASTA must contain exactly one nonempty record")
    seq = str(records[0].seq).upper()
    if set(seq) - set("ACGTN"):
        raise ValueError("Reference may contain only A, C, G, T, N")
    return records[0].id, seq, hashlib.sha256(seq.encode()).hexdigest()


def configuration(reference, r1=None, r2=None, sample="sample", query=None):
    refpath = Path(reference).resolve()
    rid, ref, digest = reference_data(refpath)
    return {"schema_version": 1, "reference": {"path": str(refpath), "id": rid,
            "sequence_sha256": digest, "parental_verified": False},
            "architecture": "fragmented_amplicon", "counting_unit": "read_pairs",
            "target_intervals": [], "primer_masks": [], "cds": None,
            "designs_verified": False, "designs": [],
            "candidate_insert_sequences": [query.upper()] if query else [],
            "samples": [{"id": sample, "r1": str(Path(r1).resolve()) if r1 else None,
                         "r2": str(Path(r2).resolve()) if r2 else None,
                         "stage": "unknown", "biological_replicate": None,
                         "pcr_replicate": None, "input_sample": None}],
            "settings": asdict(Settings())}


def initialize(path, reference, r1=None, r2=None, sample="sample", query=None):
    data = configuration(reference, r1, r2, sample, query)
    with open(path, "x") as out:
        json.dump(data, out, indent=2)
        out.write("\n")


def load_manifest(path, settings_overrides=None):
    path = Path(path).resolve()
    with path.open() as handle:
        data = json.load(handle)
    return validate_configuration(data, path.parent, settings_overrides)


def direct_inputs(reference, r1, r2=None, sample=None, settings_overrides=None):
    if not reference or not r1:
        raise ValueError("Supply -1/--r1 and -t/--reference, or a configuration file")
    if sample is None:
        sample = Path(r1).name
        for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
            if sample.endswith(suffix):
                sample = sample[:-len(suffix)]
                break
    data = configuration(reference, r1, r2, sample)
    data["analysis_mode"] = "reference_discovery"
    return validate_configuration(data, Path.cwd(), settings_overrides)


def validate_configuration(data, base_dir, settings_overrides=None):
    if data.get("schema_version") != 1:
        raise ValueError("Unsupported manifest schema_version")
    if data.get("architecture") != "fragmented_amplicon":
        raise ValueError("This release supports fragmented_amplicon architecture")
    if data.get("counting_unit") != "read_pairs":
        raise ValueError("This no-UMI caller counts read_pairs")
    refpath = (base_dir / data["reference"]["path"]).resolve()
    rid, ref, digest = reference_data(refpath)
    if (rid, digest) != (data["reference"]["id"], data["reference"]["sequence_sha256"]):
        raise ValueError("Reference ID or sequence SHA256 differs from manifest")
    opts = {**data.get("settings", {}), **(settings_overrides or {})}
    unknown = opts.keys() - {x.name for x in fields(Settings)}
    if unknown:
        raise ValueError(f"Unknown caller settings: {sorted(unknown)}")
    config = Settings(**opts)
    data["settings"] = asdict(config)
    for field in ("anchor", "min_baseq", "min_read_length", "max_indel", "max_windows", "max_paths", "min_overlap", "max_fragment"):
        value = getattr(config, field)
        if type(value) is not int or value < 1:
            raise ValueError(f"{field} must be a positive integer")
    if config.min_baseq > 60 or config.anchor < 4:
        raise ValueError("min_baseq must be <=60 and anchor >=4")
    for field in ("gap_open", "gap_extend", "score_margin"):
        value = getattr(config, field)
        if not isinstance(value, (float, int)) or not 0 < value < float("inf"):
            raise ValueError(f"{field} must be finite and positive")
    for field in ("max_error_fraction", "max_overlap_mismatch"):
        if not 0 <= getattr(config, field) < 0.5:
            raise ValueError(f"{field} must be between zero and 0.5")
    for group in ("target_intervals", "primer_masks"):
        for interval in data.get(group, []):
            if (len(interval) != 2 or any(type(i) is not int for i in interval)
                    or not 0 <= interval[0] < interval[1] <= len(ref)):
                raise ValueError(f"Invalid {group} interval: {interval}")
    cds = data.get("cds")
    if cds and (type(cds["start"]) is not int or type(cds["end"]) is not int
                or not 0 <= cds["start"] < cds["end"] <= len(ref)
                or (cds["end"] - cds["start"]) % 3 or cds["strand"] not in ("+", "-")):
        raise ValueError("CDS requires valid start/end, complete codons, and strand + or -")
    designs, names = [], set()
    for design in data.get("designs", []):
        name = design["id"]
        if name in names:
            raise ValueError(f"Duplicate design ID: {name}")
        names.add(name)
        edits = []
        previous = -1
        for raw in design["edits"]:
            edit = Edit(*raw)
            if (type(edit.start) is not int or type(edit.end) is not int
                    or not 0 <= edit.start <= edit.end <= len(ref) or set(edit.alt) - set("ACGT")
                    or edit.start < previous):
                raise ValueError(f"Invalid design edit: {raw}")
            previous = edit.end
            norm = normalize(ref, edit)
            if norm:
                edits.append(norm)
        if not edits or any(a.end > b.start for a, b in zip(edits, edits[1:])):
            raise ValueError(f"Empty or overlapping normalized design: {name}")
        designs.append((name, canonical_allele(ref, edits)))
    samples = data.get("samples", [])
    if len({s["id"] for s in samples}) != len(samples):
        raise ValueError("Duplicate sample IDs")
    for sample in samples:
        for key in ("r1", "r2"):
            if sample.get(key):
                sample[key] = str((base_dir / sample[key]).resolve())
    warnings = []
    if not data["reference"].get("parental_verified"):
        warnings.append("Parental construct sequence is unverified")
    if not data.get("target_intervals"):
        warnings.append("Target range unknown: auditing the entire supplied reference")
    if not data.get("primer_masks"):
        warnings.append("Primer binding intervals unknown: primer-derived evidence cannot be excluded")
    if not data.get("designs_verified"):
        warnings.append("Edit designs unverified: intended/unexpected labels are provisional")
    if not cds:
        warnings.append("CDS unspecified: no protein consequence annotation")
    for seq in data.get("candidate_insert_sequences", []):
        if not seq or set(seq) - set("ACGT"):
            raise ValueError("Candidate insert sequences must contain ACGT only")
    if data.get("analysis_mode") == "reference_discovery":
        # Missing designs/CDS/target annotations are normal for discovery against
        # a user-supplied reference. The supplied sequence still gets hashed and
        # all input/settings validation above applies.
        warnings = []
    return data, ref, config, designs, warnings
