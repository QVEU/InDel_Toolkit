"""Regenerate the allele table of a completed run without rereading FASTQs."""
import hashlib
import json
from contextlib import closing
from pathlib import Path
import sqlite3
import time

from . import __version__
from .manifest import validate_configuration
from .pipeline import summarize


def recount(source, output, reference_path=None):
    source, out = Path(source).resolve(), Path(output).resolve()
    raw = (source / "run.json").read_bytes()
    info = json.loads(raw)
    if not info.get("complete") or info.get("audit_only"):
        raise ValueError("Recount requires a completed calling run; it cannot resume interrupted FASTQ processing")
    data = info["manifest"]
    if reference_path is not None:
        data["reference"]["path"] = str(Path(reference_path).resolve())
    manifest, reference, settings, designs, _ = validate_configuration(data, source)
    database = source / "fragments.sqlite3"
    # mode=ro preserves the source and honors any WAL; immutable would ignore it.
    with closing(sqlite3.connect(database.as_uri()+"?mode=ro", uri=True)) as connection:
        total = connection.execute("SELECT COALESCE(SUM(n),0) FROM fragments").fetchone()[0]
        if total != info["total_fragments"]:
            raise ValueError("Saved fragment counts disagree with run.json")
        out.mkdir(parents=True, exist_ok=False)
        started = time.monotonic()
        provenance = {"version": __version__, "source": str(source), "source_database": str(database),
                      "source_run_sha256": hashlib.sha256(raw).hexdigest(), "total_fragments": total,
                      "reference_sha256": manifest["reference"]["sequence_sha256"], "complete": False}
        (out / "recount.json").write_text(json.dumps(provenance, indent=2)+"\n")
        count = summarize(connection, reference, settings, designs, manifest, out)
        provenance.update(complete=True, alleles=count, seconds=time.monotonic()-started)
        temporary = out / "recount.json.tmp"
        temporary.write_text(json.dumps(provenance, indent=2)+"\n")
        temporary.replace(out / "recount.json")
        return provenance
