#!/usr/bin/env python3
"""Red Whale pilot step: read a few libraries' subsample alignments and say
which Bismark mode the study needs (PLAN.md §6, lessons 1 to 3).

Each pilot library is aligned three times, as a directional library, as a
non-directional one and as PBAT. The non-directional alignment tries all four
bisulfite strands, so the strands its unique alignments came from show what
the library is:

  directional       nearly all on the original strands (OT, OB)
  complementary     nearly all on the complementary strands (CTOT, CTOB):
                    a PBAT library, or a paired library deposited with read 1
                    and read 2 exchanged (the two align identically)
  non_directional   both

The M-bias table of the matching alignment is then checked for read ends
whose non-CpG methylation stands above the rest of the read: synthetic
sequence (an adaptase tail) reads as methylated and has to be clipped.

    pilot_report.py --study S --assembly A --params '{"..."}' --out-dir . files/*

`files` holds <sample>.<mode>.align_report.txt, <sample>.<mode>.M-bias.txt and
<sample>.base_composition.tsv. Writes pilot.tsv, pilot_mbias.tsv and
pilot.json. The suggestion is a suggestion: `whale record-pilot` records the
choice a person makes from it.

Standard library only: it runs in a plain Python container.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
import sys
from pathlib import Path

MODES = {"directional": "", "non_directional": "--non_directional", "pbat": "--pbat"}
# Library type -> the alignment whose M-bias and methylation describe it.
MODE_FOR = {"directional": "directional", "complementary": "pbat", "non_directional": "non_directional"}

MIN_ALIGNED = 200          # unique alignments needed to read the strands
STRAND_LOW, STRAND_HIGH = 10.0, 90.0   # % on complementary strands
END_WINDOW = 20            # positions at each read end checked for bias
MIN_EXCESS = 2.0           # points of non-CpG methylation above the read's body

TABLE_COLUMNS = ["sample_id", "mode", "pairs_or_reads", "mapping_pct", "aligned",
                 "pct_original_strands", "pct_complementary_strands",
                 "cpg_meth_pct", "chg_meth_pct", "chh_meth_pct"]
MBIAS_COLUMNS = ["sample_id", "mode", "read", "context", "position", "pct_meth", "coverage"]


def _number(text: str, label: str) -> float | None:
    m = re.search(rf"^{re.escape(label)}:?\s+([\d.]+)", text, re.MULTILINE)
    return float(m.group(1)) if m else None


def parse_alignment_report(text: str) -> dict:
    """Mapping, strands of origin and methylation from a Bismark alignment report."""
    total = _number(text, "Sequence pairs analysed in total") or _number(text, "Sequences analysed in total")
    original = complementary = 0
    seen = False
    # e.g. "CT/GA/CT:\t7362\t((converted) top strand)" (paired) or "GA/CT:\t0\t(complementary to ...)"
    for m in re.finditer(r"^(?:[CTGA]{2}/){1,2}[CTGA]{2}:\s+(\d+)\s+\((.*)\)\s*$", text, re.MULTILINE):
        seen = True
        if m.group(2).startswith("complementary"):
            complementary += int(m.group(1))
        else:
            original += int(m.group(1))
    aligned = original + complementary
    return {
        "pairs_or_reads": int(total) if total is not None else None,
        "mapping_pct": _number(text, "Mapping efficiency"),
        "aligned": aligned if seen else None,
        "pct_original_strands": round(100.0 * original / aligned, 2) if aligned else None,
        "pct_complementary_strands": round(100.0 * complementary / aligned, 2) if aligned else None,
        "cpg_meth_pct": _number(text, "C methylated in CpG context"),
        "chg_meth_pct": _number(text, "C methylated in CHG context"),
        "chh_meth_pct": _number(text, "C methylated in CHH context"),
    }


def parse_mbias(text: str) -> list[dict]:
    """Rows of a Bismark M-bias.txt: read (1 or 2), context, position, pct_meth, coverage."""
    rows, read, context = [], None, None
    for line in text.splitlines():
        m = re.match(r"^(CpG|CHG|CHH) context(?: \(R([12])\))?\s*$", line)
        if m:
            context, read = m.group(1), int(m.group(2) or 1)
            continue
        f = line.split("\t")
        if context and len(f) >= 5 and f[0].isdigit():
            try:
                rows.append({"read": read, "context": context, "position": int(f[0]),
                             "pct_meth": float(f[3]) if f[3] not in ("", "NA") else None,
                             "coverage": int(float(f[4]))})
            except ValueError:
                continue
    return rows


def biased_ends(mbias: list[dict]) -> list[dict]:
    """Read ends whose CHH methylation stands above the read's body.

    For each read: `clip` positions from the 5' end and `clip` from the 3' end
    that would remove every flagged position. Only positions covered by at
    least a tenth of the read's deepest position are judged, since the last
    positions of trimmed reads hold few reads.
    """
    out = []
    for read in sorted({r["read"] for r in mbias}):
        rows = sorted((r for r in mbias if r["read"] == read and r["context"] == "CHH" and r["pct_meth"] is not None),
                      key=lambda r: r["position"])
        if len(rows) < 3 * END_WINDOW:
            continue
        deep = max(r["coverage"] for r in rows)
        rows = [r for r in rows if r["coverage"] >= max(100, deep / 10)]
        if len(rows) < 3 * END_WINDOW:
            continue
        length = rows[-1]["position"]
        body = statistics.median(r["pct_meth"] for r in rows[END_WINDOW:-END_WINDOW])
        limit = body + max(MIN_EXCESS, body)
        head = [r["position"] for r in rows[:END_WINDOW] if r["pct_meth"] > limit]
        tail = [r["position"] for r in rows[-END_WINDOW:] if r["pct_meth"] > limit]
        for end, flagged, clip in (("5'", head, max(head) if head else 0),
                                   ("3'", tail, length - min(tail) + 1 if tail else 0)):
            if flagged:
                worst = max(r["pct_meth"] for r in rows if r["position"] in flagged)
                out.append({"read": read, "end": end, "clip": clip, "positions": flagged,
                            "body_chh_pct": round(body, 2), "max_chh_pct": round(worst, 2)})
    return out


def classify(by_mode: dict[str, dict]) -> tuple[str, list[str]]:
    """One library's type from its three alignments, with the evidence in words."""
    nd = by_mode.get("non_directional") or {}
    notes = []
    rates = {m: (by_mode.get(m) or {}).get("mapping_pct") for m in MODES}
    notes.append("mapping: " + ", ".join(f"{m} {'n/a' if v is None else f'{v:.1f}%'}" for m, v in rates.items()))
    comp = nd.get("pct_complementary_strands")
    if not nd.get("aligned") or nd["aligned"] < MIN_ALIGNED or comp is None:
        notes.append(f"too few unique alignments in non-directional mode to read the strands "
                     f"({nd.get('aligned') or 0}, need {MIN_ALIGNED})")
        return "undetermined", notes
    notes.append(f"{comp:.1f}% of non-directional alignments on complementary strands")
    kind = "directional" if comp < STRAND_LOW else "complementary" if comp > STRAND_HIGH else "non_directional"
    own, full = rates.get(MODE_FOR[kind]), rates.get("non_directional")
    if kind != "non_directional" and own is not None and full and own < 0.7 * full:
        notes.append(f"but {MODE_FOR[kind]} mode maps {own:.1f}% against {full:.1f}% non-directional: look again")
    return kind, notes


def clip_args(ends: list[dict], paired: bool) -> str:
    """Trim Galore arguments that would clip the flagged read ends."""
    flag = {(1, "5'"): "--clip_r1", (2, "5'"): "--clip_r2",
            (1, "3'"): "--three_prime_clip_r1", (2, "3'"): "--three_prime_clip_r2"}
    best: dict[str, int] = {}
    for e in ends:
        if e["read"] == 2 and not paired:
            continue
        name = flag[(e["read"], e["end"])]
        best[name] = max(best.get(name, 0), e["clip"])
    return " ".join(f"{k} {v}" for k, v in sorted(best.items()))


def suggest(samples: dict[str, dict], chemistry: str | None) -> dict:
    """The study's setting from its pilot libraries. `library_type` is None when they disagree."""
    kinds = {sid: s["library_type"] for sid, s in samples.items()}
    distinct = set(kinds.values())
    reasons, swap, library_type = [], [], None
    if "undetermined" in distinct:
        reasons.append("undetermined: " + ", ".join(s for s, k in kinds.items() if k == "undetermined"))
    elif len(distinct) == 1:
        library_type = distinct.pop()
        reasons.append(f"all {len(kinds)} pilot libraries are {library_type}")
    elif distinct == {"directional", "complementary"} and chemistry != "pbat" \
            and all(samples[s]["paired"] for s, k in kinds.items() if k == "complementary"):
        # PESTO2022: some libraries of a directional study deposited with mates exchanged.
        library_type = "directional"
        swap = sorted(s for s, k in kinds.items() if k == "complementary")
        reasons.append(f"directional, with read 1 and read 2 exchanged in {', '.join(swap)}: "
                       "list them in swap_mates. Pilot every library of this study (--pilot_samples all).")
    else:
        reasons.append("the pilot libraries disagree: " + ", ".join(f"{s} {k}" for s, k in kinds.items()))

    mode_args = None
    if library_type == "directional":
        mode_args = ""
    elif library_type == "non_directional":
        mode_args = "--non_directional"
    elif library_type == "complementary":
        if chemistry == "pbat":
            mode_args = ""          # the pbat chemistry preset already adds --pbat
            reasons.append("as expected for chemistry pbat (its preset adds --pbat)")
        elif all(s["paired"] for s in samples.values()):
            mode_args = ""
            swap = sorted(samples)
            reasons.append("every pilot library reads as PBAT or as mates exchanged. If the kit is PBAT, "
                           "register the study as chemistry pbat; otherwise list every library in swap_mates")
        else:
            mode_args = "--pbat"
            reasons.append("single-end reads from the complementary strands: align with --pbat")

    ends = [dict(e, sample_id=sid) for sid, s in samples.items() for e in s["biased_ends"]]
    trim = clip_args(ends, all(s["paired"] for s in samples.values()))
    if ends:
        reasons.append("non-CpG methylation is raised at read ends (pilot_mbias.tsv): " + "; ".join(
            f"{e['sample_id']} read {e['read']} {e['end']} end, {e['max_chh_pct']}% against {e['body_chh_pct']}%"
            for e in ends))
    return {"library_type": library_type, "bismark_mode_args": mode_args, "swap_mates": swap,
            "trim_args": trim, "reasons": reasons}


def read_composition(path: Path) -> list[dict]:
    with path.open() as fh:
        return [{k: (v if k in ("sample_id",) else float(v) if "." in v else int(v)) for k, v in row.items()}
                for row in csv.DictReader(fh, delimiter="\t")]


def build(files: list[Path], *, study: str, assembly: str, params: dict) -> tuple[dict, list[dict], list[dict]]:
    reports: dict[str, dict[str, dict]] = {}
    mbias: dict[tuple[str, str], list[dict]] = {}
    composition: dict[str, list[dict]] = {}
    for f in files:
        m = re.match(r"^(.+)\.(directional|non_directional|pbat)\.(align_report|M-bias)\.txt$", f.name)
        if m and m.group(3) == "align_report":
            reports.setdefault(m.group(1), {})[m.group(2)] = parse_alignment_report(f.read_text())
        elif m:
            mbias[(m.group(1), m.group(2))] = parse_mbias(f.read_text())
        elif f.name.endswith(".base_composition.tsv"):
            composition[f.name[: -len(".base_composition.tsv")]] = read_composition(f)
    if not reports:
        raise SystemExit("pilot_report.py: no <sample>.<mode>.align_report.txt among the inputs")

    table, mbias_rows, samples = [], [], {}
    for sid in sorted(reports):
        by_mode = reports[sid]
        for mode in MODES:
            if mode in by_mode:
                table.append({"sample_id": sid, "mode": mode, **by_mode[mode]})
        kind, notes = classify(by_mode)
        # An undetermined library is described by whichever alignment mapped most.
        mode = MODE_FOR.get(kind) or max(by_mode, key=lambda m: by_mode[m].get("mapping_pct") or 0.0)
        rows = mbias.get((sid, mode), [])
        mbias_rows += [{"sample_id": sid, "mode": mode, **r} for r in rows if r["context"] in ("CpG", "CHH")]
        comp = composition.get(sid, [])
        samples[sid] = {"library_type": kind, "evidence": notes, "described_by_mode": mode,
                        "paired": len(comp) == 2 if comp else any(r["read"] == 2 for r in rows),
                        "base_composition": [{k: v for k, v in c.items() if k != "sample_id"} for c in comp],
                        "biased_ends": biased_ends(rows)}
    pilot = {"study_id": study, "assembly": assembly, "params": params, "samples": samples,
             "suggestion": suggest(samples, params.get("chemistry"))}
    return pilot, table, mbias_rows


def write_tsv(rows: list[dict], columns: list[str], out: Path) -> None:
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: "" if row.get(k) is None else row[k] for k in columns})


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--study", required=True)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--params", default="{}", help="JSON: how the pilot was run")
    ap.add_argument("--out-dir", type=Path, default=Path("."))
    ap.add_argument("files", nargs="+", type=Path)
    args = ap.parse_args(argv)
    pilot, table, mbias_rows = build(args.files, study=args.study, assembly=args.assembly,
                                     params=json.loads(args.params))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(table, TABLE_COLUMNS, args.out_dir / "pilot.tsv")
    write_tsv(mbias_rows, MBIAS_COLUMNS, args.out_dir / "pilot_mbias.tsv")
    (args.out_dir / "pilot.json").write_text(json.dumps(pilot, indent=2) + "\n")
    s = pilot["suggestion"]
    print(f"Pilot for {args.study} on {args.assembly}: " + (s["library_type"] or "NO SUGGESTION"))
    for r in s["reasons"]:
        print(f"  - {r}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
