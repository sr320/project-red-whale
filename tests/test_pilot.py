"""The pilot step: workflows/pilot/bin/pilot_report.py and `whale record-pilot`."""
from __future__ import annotations

import importlib.util
import json
import sys

import pytest
import yaml
from conftest import REPO

from whale.pilot import PilotError, build_record, config_lines, record_pilot

_spec = importlib.util.spec_from_file_location("pilot_report", REPO / "workflows/pilot/bin/pilot_report.py")
pr = importlib.util.module_from_spec(_spec)
sys.modules["pilot_report"] = pr
_spec.loader.exec_module(pr)


def pe_report(total, ot, ctot, ctob, ob, chh=0.6):
    """A Bismark paired-end report with the given strand counts (layout of v0.24.2)."""
    aligned = ot + ctot + ctob + ob
    return f"""Final Alignment report
======================
Sequence pairs analysed in total:\t{total}
Number of paired-end alignments with a unique best hit:\t{aligned}
Mapping efficiency:\t{100 * aligned / total:.1f}% 
Sequence pairs with no alignments under any condition:\t{total - aligned}

Number of sequence pairs with unique best (first) alignment came from the bowtie output:
CT/GA/CT:\t{ot}\t((converted) top strand)
GA/CT/CT:\t{ctot}\t(complementary to (converted) top strand)
GA/CT/GA:\t{ctob}\t(complementary to (converted) bottom strand)
CT/GA/GA:\t{ob}\t((converted) bottom strand)

C methylated in CpG context:\t81.2%
C methylated in CHG context:\t0.7%
C methylated in CHH context:\t{chh}%
"""


def mbias(r2_head=0.5, length=100, cov=5000):
    """An M-bias table: flat CHH at 0.5% except the first 12 positions of read 2."""
    out = []
    for read in (1, 2):
        for ctx in ("CpG", "CHG", "CHH"):
            out += [f"{ctx} context (R{read})", "================",
                    "position\tcount methylated\tcount unmethylated\t% methylation\tcoverage"]
            for pos in range(1, length + 1):
                pct = 80.0 if ctx == "CpG" else r2_head if (read == 2 and ctx == "CHH" and pos <= 12) else 0.5
                out.append(f"{pos}\t{int(cov * pct / 100)}\t{cov - int(cov * pct / 100)}\t{pct:.2f}\t{cov}")
            out.append("")
    return "\n".join(out)


def write_library(d, sid, kind, r2_head=0.5):
    strands = {"directional": {"directional": (300, 0, 0, 300), "non_directional": (295, 3, 2, 300), "pbat": (0, 0, 0, 0)},
               "non_directional": {"directional": (150, 0, 0, 150), "non_directional": (150, 150, 150, 150), "pbat": (0, 150, 150, 0)},
               "complementary": {"directional": (2, 0, 0, 3), "non_directional": (2, 300, 295, 3), "pbat": (0, 300, 300, 0)}}[kind]
    for mode, counts in strands.items():
        (d / f"{sid}.{mode}.align_report.txt").write_text(pe_report(2000, *counts))
        (d / f"{sid}.{mode}.M-bias.txt").write_text(mbias(r2_head) if sum(counts) else "")
    (d / f"{sid}.base_composition.tsv").write_text(
        "sample_id\tread\tbases\tpct_A\tpct_C\tpct_G\tpct_T\n"
        f"{sid}\t1\t1000\t30.00\t1.00\t19.00\t50.00\n{sid}\t2\t1000\t50.00\t19.00\t1.00\t30.00\n")


def run(tmp_path, libraries, chemistry="wgbs", **kw):
    for sid, kind in libraries.items():
        write_library(tmp_path, sid, kind, **kw)
    return pr.build(sorted(tmp_path.iterdir()), study="T2026_X", assembly="TEST",
                    params={"chemistry": chemistry, "trim_args": "", "bismark_align_args": "--score_min L,0,-0.6"})


def test_parse_alignment_report_strands():
    r = pr.parse_alignment_report(pe_report(2000, 150, 150, 100, 200))
    assert r["pairs_or_reads"] == 2000 and r["mapping_pct"] == 30.0 and r["aligned"] == 600
    assert r["pct_complementary_strands"] == pytest.approx(41.67)
    se = pr.parse_alignment_report("Sequences analysed in total:\t100\nMapping efficiency:\t90.0%\n"
                                   "CT/CT:\t40\t((converted) top strand)\nCT/GA:\t45\t((converted) bottom strand)\n"
                                   "GA/CT:\t3\t(complementary to (converted) top strand)\n"
                                   "GA/GA:\t2\t(complementary to (converted) bottom strand)\n")
    assert se["aligned"] == 90 and se["pct_original_strands"] == pytest.approx(94.44)


@pytest.mark.parametrize("kind, mode_args", [("directional", ""), ("non_directional", "--non_directional")])
def test_unanimous_libraries(tmp_path, kind, mode_args):
    pilot, table, _ = run(tmp_path, {"A": kind, "B": kind})
    s = pilot["suggestion"]
    assert s["library_type"] == kind and s["bismark_mode_args"] == mode_args and s["swap_mates"] == []
    assert len(table) == 6


def test_one_swapped_library_in_a_directional_study(tmp_path):
    s = run(tmp_path, {"A": "directional", "B": "complementary"})[0]["suggestion"]
    assert s["library_type"] == "directional" and s["swap_mates"] == ["B"] and s["bismark_mode_args"] == ""


def test_all_complementary_is_pbat_or_swapped(tmp_path):
    s = run(tmp_path, {"A": "complementary", "B": "complementary"})[0]["suggestion"]
    assert s["library_type"] == "complementary" and s["swap_mates"] == ["A", "B"]
    (tmp_path / "p").mkdir()
    s = run(tmp_path / "p", {"A": "complementary"}, chemistry="pbat")[0]["suggestion"]
    assert s["swap_mates"] == [] and s["bismark_mode_args"] == ""


def test_disagreement_and_too_few_alignments_give_no_suggestion(tmp_path):
    s = run(tmp_path, {"A": "directional", "B": "non_directional"})[0]["suggestion"]
    assert s["library_type"] is None and s["bismark_mode_args"] is None
    d = tmp_path / "few"
    d.mkdir()
    for mode in pr.MODES:
        (d / f"A.{mode}.align_report.txt").write_text(pe_report(2000, 5, 0, 0, 5))
        (d / f"A.{mode}.M-bias.txt").write_text("")
    pilot = pr.build(sorted(d.iterdir()), study="T", assembly="TEST", params={})[0]
    assert pilot["samples"]["A"]["library_type"] == "undetermined"
    assert pilot["suggestion"]["bismark_mode_args"] is None


def test_synthetic_tail_on_read_2_is_flagged_with_its_clip(tmp_path):
    pilot, _, rows = run(tmp_path, {"A": "directional"}, r2_head=30.0)
    ends = pilot["samples"]["A"]["biased_ends"]
    assert [(e["read"], e["end"], e["clip"]) for e in ends] == [(2, "5'", 12)]
    assert pilot["suggestion"]["trim_args"] == "--clip_r2 12"
    assert {r["context"] for r in rows} == {"CpG", "CHH"}
    (tmp_path / "flat").mkdir()
    assert run(tmp_path / "flat", {"A": "directional"})[0]["suggestion"]["trim_args"] == ""


def test_record_pilot_writes_the_choice(tmp_path):
    pilot = run(tmp_path, {"A": "non_directional", "B": "non_directional"}, r2_head=30.0)[0]
    results = tmp_path / "out"
    results.mkdir()
    (results / "pilot.json").write_text(json.dumps(pilot))
    (results / "pilot.tsv").write_text("sample_id\tmode\n")
    repo = tmp_path / "repo"
    (repo / "registry/studies").mkdir(parents=True)
    with pytest.raises(PilotError, match="not registered"):
        record_pilot(repo, results, decided_by="T")
    (repo / "registry/studies/T2026_X.yaml").write_text("study_id: T2026_X\n")
    record, out = record_pilot(repo, results, decided_by="T", today="2026-12-01")
    assert out == repo / "data/studies/T2026_X/pilot.yaml" and (out.parent / "pilot.tsv").exists()
    saved = yaml.safe_load(out.read_text())
    assert saved["bismark_mode_args"] == "--non_directional" and saved["trim_args"] == "--clip_r2 12"
    assert saved["overrides_suggestion"] == [] and saved["libraries"]["A"]["library_type"] == "non_directional"
    assert config_lines(record) == ["bismark_align_args = '--score_min L,0,-0.6 --non_directional'",
                                    "trim_args = '--clip_r2 12'"]


def test_record_pilot_overrides_and_refuses_no_suggestion(tmp_path):
    pilot = run(tmp_path, {"A": "directional", "B": "non_directional"})[0]
    with pytest.raises(PilotError, match="no suggestion"):
        build_record(pilot, decided_by="T")
    rec = build_record(pilot, decided_by="T", library_type="non_directional", trim_args="", swap_mates=[])
    assert rec["bismark_mode_args"] == "--non_directional"
    # only the library type differs from the (absent) suggestion; "" and [] are what it suggested
    assert rec["overrides_suggestion"] == ["library_type"]
    (tmp_path / "agreed").mkdir()
    agreed = run(tmp_path / "agreed", {"A": "non_directional"}, r2_head=30.0)[0]
    same = build_record(agreed, decided_by="T", library_type="non_directional", trim_args="--clip_r2 12", swap_mates=[])
    assert same["overrides_suggestion"] == []
    other = build_record(agreed, decided_by="T", library_type="non_directional", trim_args="", swap_mates=["A"])
    assert other["overrides_suggestion"] == ["trim_args", "swap_mates"]
