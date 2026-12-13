"""The pilot step's record (PLAN.md §6, lessons 1 to 3).

`workflows/pilot` aligns a slice of a few libraries in every Bismark mode and
writes pilot.json with a suggestion. A person reads it and `whale
record-pilot` writes their choice to data/studies/<STUDY_ID>/pilot.yaml:
the Bismark mode, the read-end clipping and the libraries whose mates are
swapped. The methylation workflow refuses to start a study without that
file, or with a config that differs from it.
"""
from __future__ import annotations

import json
import shutil
from datetime import date
from pathlib import Path

import yaml

from .paths import status_path

LIBRARY_TYPES = {"directional": "", "non_directional": "--non_directional", "pbat": "--pbat"}


class PilotError(Exception):
    pass


def pilot_path(repo: Path, study_id: str) -> Path:
    return status_path(repo, study_id).parent / "pilot.yaml"


def build_record(pilot: dict, *, library_type: str | None = None, trim_args: str | None = None,
                 swap_mates: list[str] | None = None, decided_by: str, note: str | None = None,
                 today: str | None = None) -> dict:
    """The pilot.yaml content: the suggestion, unless an argument overrides part of it."""
    s = pilot["suggestion"]
    params = pilot.get("params") or {}
    if library_type is not None and library_type not in LIBRARY_TYPES:
        raise PilotError(f"--library-type must be one of {sorted(LIBRARY_TYPES)}; got {library_type!r}")
    if library_type is None and s.get("bismark_mode_args") is None:
        raise PilotError("The pilot made no suggestion:\n  - " + "\n  - ".join(s.get("reasons") or [])
                         + "\nRead pilot.tsv and pass --library-type.")
    mode_args = LIBRARY_TYPES[library_type] if library_type is not None else s["bismark_mode_args"]
    if library_type == "pbat" and params.get("chemistry") == "pbat":
        mode_args = ""          # the chemistry preset adds --pbat
    default_trim = " ".join(x for x in (params.get("trim_args"), s.get("trim_args")) if x)
    default_swap = sorted(s.get("swap_mates") or [])
    chosen_trim = trim_args if trim_args is not None else default_trim
    chosen_swap = sorted(swap_mates) if swap_mates is not None else default_swap
    # An override is a choice that differs from the suggestion, not an option that was merely passed.
    overridden = [k for k, differs in (
        ("library_type", library_type is not None and library_type != s.get("library_type")),
        ("trim_args", chosen_trim.split() != default_trim.split()),
        ("swap_mates", chosen_swap != default_swap)) if differs]
    libraries = {
        sid: {"library_type": lib["library_type"], "evidence": lib["evidence"],
              "biased_ends": [f"read {e['read']} {e['end']} end: clip {e['clip']} "
                              f"(CHH {e['max_chh_pct']}% against {e['body_chh_pct']}%)" for e in lib["biased_ends"]]}
        for sid, lib in sorted(pilot["samples"].items())}
    return {
        "study_id": pilot["study_id"],
        "assembly": pilot["assembly"],
        "date": today or date.today().isoformat(),
        "decided_by": decided_by,
        "library_type": library_type or s.get("library_type"),
        "bismark_mode_args": mode_args,
        "trim_args": chosen_trim,
        "swap_mates": chosen_swap,
        "overrides_suggestion": overridden,
        "note": note,
        "suggestion": {k: s.get(k) for k in ("library_type", "bismark_mode_args", "trim_args", "swap_mates", "reasons")},
        "pilot_run": {k: params.get(k) for k in ("pilot_samples", "pilot_reads", "pilot_skip", "bismark_align_args",
                                                 "trim_preset", "trim_args", "non_conversion_filter", "chemistry",
                                                 "nextflow_version", "run_name")},
        "libraries": libraries,
    }


def config_lines(record: dict, base_align_args: str | None = None) -> list[str]:
    """What the study config's params block must say to match the record."""
    base = base_align_args if base_align_args is not None else (record["pilot_run"].get("bismark_align_args") or "")
    out = []
    if record["bismark_mode_args"]:
        out.append(f"bismark_align_args = '{' '.join(x for x in (base, record['bismark_mode_args']) if x)}'")
    if record["trim_args"]:
        out.append(f"trim_args = '{record['trim_args']}'")
    if record["swap_mates"]:
        out.append("swap_mates = [" + ", ".join(f"'{s}'" for s in record["swap_mates"]) + "]")
    return out


def record_pilot(repo: Path, results: Path, **choices) -> tuple[dict, Path]:
    """Write data/studies/<STUDY_ID>/pilot.yaml and pilot.tsv from a pilot run's folder."""
    results = Path(results)
    src = results / "pilot.json"
    if not src.exists():
        raise PilotError(f"{src} not found: --results is the folder workflows/pilot wrote "
                         "(<WHALE_METHYLOMES>/<STUDY_ID>/pilot/<ASSEMBLY>).")
    pilot = json.loads(src.read_text())
    study_id = pilot["study_id"]
    if not (Path(repo) / f"registry/studies/{study_id}.yaml").exists():
        raise PilotError(f"{study_id} is not registered in this checkout (registry/studies/{study_id}.yaml).")
    record = build_record(pilot, **choices)
    out = pilot_path(Path(repo), study_id)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("# Written by `whale record-pilot` (PLAN.md §6). The methylation workflow checks the study\n"
                   "# config against bismark_mode_args, trim_args and swap_mates below.\n"
                   + yaml.safe_dump(record, sort_keys=False, allow_unicode=True, width=110))
    for name in ("pilot.tsv", "pilot_mbias.tsv"):
        if (results / name).exists():
            shutil.copyfile(results / name, out.parent / name)
    return record, out
