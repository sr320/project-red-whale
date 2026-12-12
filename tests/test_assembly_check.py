"""Tests for `whale assembly-check` (src/whale/assembly_check.py), on a small synthetic study."""
from __future__ import annotations

import csv
import gzip
import shutil

import pytest
import yaml
from click.testing import CliRunner
from conftest import CHECK, LEAD, REPO

from whale import assembly_check
from whale.cli import main
from whale.gene_map import COLUMNS, map_paths

SID = "TEST2026_FIXTURE_GILL_WGBS"
LIBS = ["L1", "L2", "L3", "L4"]


def _gz(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def _qc(path, passes):
    cols = ["sample_id", "condition", "mapping_pct", "cpgs_5x", "cpg_meth_pct", "qc_pass"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for lib, ok in zip(LIBS, passes, strict=True):
            fh.write(f"{lib}\tA\t50\t1000\t12\t{str(ok).lower()}\n")


def _genes(asm_dir, genes):
    """genes: {gene_id: (meth, calls, cpgs)} given the same in every library."""
    for metric, i in (("meth", 0), ("calls", 1), ("cpgs", 2)):
        for region in assembly_check.REGIONS:
            _gz(asm_dir / "genes" / f"{region}.{metric}.tsv.gz", ["gene_id", *LIBS],
                [[g, *[v[i]] * len(LIBS)] for g, v in genes.items()])


@pytest.fixture
def repo(tmp_path):
    shutil.copytree(REPO / "config", tmp_path / "config")
    table, _ = map_paths(tmp_path)
    rows = [
        {"lead_gene_id": "1", "check_gene_id": "1", "relationship": "one_to_one", "support": "high"},   # holds
        {"lead_gene_id": "2", "check_gene_id": "20", "relationship": "one_to_one", "support": "changed"},  # differs
        {"lead_gene_id": "3", "check_gene_id": "3", "relationship": "one_to_one", "support": "high"},   # low cover
        {"lead_gene_id": "4", "check_gene_id": "40", "relationship": "one_to_many", "support": ""},
        {"lead_gene_id": "4", "check_gene_id": "41", "relationship": "one_to_many", "support": ""},
        {"lead_gene_id": "5", "check_gene_id": "", "relationship": "lead_only", "support": ""},
    ]
    _gz(table, COLUMNS, [[r.get(c, "") for c in COLUMNS] for r in rows])
    base = tmp_path / "data" / "studies" / SID
    for asm, passes in ((LEAD, [True, True, True, False]), (CHECK, [True, True, False, True])):
        d = base / asm
        d.mkdir(parents=True)
        _qc(d / "qc_summary.tsv", passes)
        (d / "study_summary.yaml").write_text(yaml.safe_dump({"chemistry": "wgbs", "nextflow_run": f"run_{asm}"}))
    _genes(base / LEAD, {"1": (10, 100, 8), "2": (10, 100, 8), "3": (10, 100, 8), "4": (5, 100, 8), "5": (5, 100, 8)})
    _genes(base / CHECK, {"1": (15, 100, 8), "20": (40, 100, 8), "3": (10, 100, 2), "40": (5, 100, 8)})
    return tmp_path


def test_outcomes(repo):
    s = assembly_check.check_study(repo, SID)
    lib = s["libraries"]
    assert (lib["pass_both"], lib["pass_lead_only"], lib["pass_check_only"]) == (2, ["L3"], ["L4"])
    out = repo / "data" / "studies" / SID / "assembly_check"
    with gzip.open(out / "gene_body.genes.tsv.gz", "rt") as fh:
        genes = {r["lead_gene_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert genes["1"]["outcome"] == "holds" and genes["1"]["diff_pp"] == "5.0"
    assert genes["2"]["outcome"] == "assembly_dependent" and genes["2"]["check_gene_id"] == "20"
    assert genes["3"]["outcome"] == "not_comparable" and genes["3"]["reason"].startswith("covered in 0")
    assert genes["4"]["reason"] == "not one to one (one_to_many)"
    assert genes["5"]["reason"] == "not one to one (lead_only)"
    r = s["regions"]["gene_body"]
    assert r["outcomes"] == {"holds": 1, "assembly_dependent": 1, "not_comparable": 3}
    assert r["by_support"]["high"] == {"compared": 1, "holds": 1, "holds_pct": 100.0}
    assert (out / "libraries.tsv").read_text().splitlines()[1].startswith("L1\tA\t50.0\t50.0\t0.0")
    assert yaml.safe_load((out / "summary.yaml").read_text())["runs"] == {"lead": f"run_{LEAD}", "check": f"run_{CHECK}"}


def test_rerun_is_byte_identical(repo):
    assembly_check.check_study(repo, SID)
    out = repo / "data" / "studies" / SID / "assembly_check" / "gene_body.genes.tsv.gz"
    first = out.read_bytes()
    assembly_check.check_study(repo, SID)
    assert out.read_bytes() == first


def test_cli_all(repo, monkeypatch):
    monkeypatch.chdir(repo)
    monkeypatch.setattr("whale.cli._repo", lambda: repo)
    res = CliRunner().invoke(main, ["assembly-check", "--all"])
    assert res.exit_code == 0, res.output
    assert "2 of 4 libraries pass on both" in res.output
    assert "holds 1, assembly-dependent 1, not comparable 3" in res.output
