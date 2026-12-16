"""Tests for `whale build-cross-study` (src/whale/cross_study.py). No network access."""
from __future__ import annotations

import gzip
import json

import numpy as np
import pytest
import yaml
from click.testing import CliRunner
from conftest import LEAD
from test_atlas import URL, _study, repo  # noqa: F401  (repo is a fixture)

from whale import cross_study as cs
from whale.atlas import pool
from whale.cli import main


@pytest.fixture
def with_mbd(repo, filled_study):  # noqa: F811
    """The atlas fixture's two WGBS studies plus an MBD-BS one, and one study with a replication report."""
    _study(repo, filled_study, "M2020_GILL_MBDBS", "PRJNA7", ["M1", "M2"],
           [{"sample_id": m, "sample_accession": m, "condition": "c"} for m in ("M1", "M2")],
           meth=[[50, 50], [60, 60], [95, 95], [0, 0]], calls=[[100, 100]] * 3 + [[0, 0]], cpgs=[[9, 9]] * 3 + [[0, 0]])
    f = repo / "data" / "studies" / "M2020_GILL_MBDBS" / LEAD / "study_summary.yaml"
    f.write_text(yaml.safe_dump({**yaml.safe_load(f.read_text()), "chemistry": "mbd_bs"}))
    claims = [
        {"id": "C1", "kind": "global_level", "statement": "s", "verdict": "replicated", "re_derived": "r", "rule": "x"},
        {"id": "C2", "kind": "dm_count", "statement": "s", "verdict": "partly", "re_derived": "r",
         "rule": "units differ (the paper counts DMLs, we count genes), so ..."},
        {"id": "C3", "kind": "dm_genes", "statement": "s", "verdict": "not_replicated", "re_derived": "r",
         "rule": "x; approximate: our job pools over day, so at most partly"},
        {"id": "C4", "kind": "not_testable", "statement": "s", "verdict": "not_testable", "re_derived": "r",
         "rule": "", "reason": "needs_cpg_level"}]
    counts = dict.fromkeys(cs.VERDICTS, 0) | {"replicated": 1, "partly": 1, "not_replicated": 1, "not_testable": 1}
    (repo / "data" / "studies" / "A2020_X_WGBS" / LEAD / "replication.json").write_text(json.dumps(
        {"study_id": "A2020_X_WGBS", "counts": counts, "based_on": {"samples": 2}, "claims": claims,
         "sources": [{"id": "A", "citation": "A B (2020) T.", "doi": "10.1/x", "url": "u"}]}))
    return repo


def test_mbd_bs_is_compared_here_and_still_never_pooled(with_mbd):
    assert "M2020_GILL_MBDBS" not in {s["study_id"] for s in pool(with_mbd)["studies"]}
    data, table = cs.build_chemistry(with_mbd, repo_url=URL)
    assert data["reference"] == "A2020_X_WGBS" and data["studies"][0]["study_id"] == data["reference"]
    assert data["studies"][-1] == {"study_id": "M2020_GILL_MBDBS", "chemistry": "mbd_bs", "tissues": ["gill"],
                                   "units": 2, "tier": cs.MBD}
    assert table["means"]["gene_body"].shape == (4, 3)
    # three shared genes are too few for a rho, and that is reported as none rather than a number
    against = {r["study_id"]: r for r in data["classes"]["gene_body"]["against"]}
    assert against["M2020_GILL_MBDBS"]["rho"] is None and against["M2020_GILL_MBDBS"]["genes"] == 3


def test_against_reference_separates_rank_from_level():
    rng = np.random.default_rng(1)
    ref = np.concatenate([rng.uniform(0, 100, 600), [100.0, np.nan]])
    inflated = np.append(100 * (ref[:-1] / 100) ** 0.3, 50.0)      # same order, higher level
    inflated[:60] = np.nan
    r = cs.against_reference(ref, inflated)
    assert r["genes"] == 541 and r["rho"] == 1.0 and r["rho_methylated"] == 1.0 and r["median_diff"] > 10
    assert sum(b["genes"] for b in r["bins"]) == 601 and sum(b["measured"] for b in r["bins"]) == 541
    assert all(b["median"] > b["reference"] for b in r["bins"][1:5])
    assert sum(map(sum, r["density"])) == 541


def test_reliability_falls_with_noise():
    rng = np.random.default_rng(2)
    truth = rng.uniform(0, 100, (800, 1))
    quiet, loud = (cs.reliability(truth + rng.normal(0, sd, (800, 8)), list(range(8))) for sd in (2, 60))
    assert quiet > 0.99 and 0.6 < loud < quiet
    assert cs.reliability(truth.repeat(3, axis=1), [0, 1, 2]) is None       # too few samples to split


def test_replication_tally(with_mbd):
    rep = cs.build_replication(with_mbd, repo_url=URL)
    assert rep["counts"]["replicated"] == rep["counts"]["partly"] == rep["counts"]["not_testable"] == 1
    assert [k["kind"] for k in rep["kinds"]] == ["global_level", "dm_count", "dm_genes", "not_testable"]
    assert [c["id"] for c in rep["claims"] if c["capped"]] == ["C2", "C3"]
    assert rep["headline"][0].startswith("4 claims from 1 papers. 3 could be tested")
    assert "A2020_X_WGBS" not in {w["study_id"] for w in rep["without"]} and rep["without"]


def test_cli_writes_both_files_and_the_pages_use_their_keys(with_mbd, tmp_path, monkeypatch, repo_root):
    monkeypatch.setenv("WHALE_REPO", str(with_mbd))
    monkeypatch.chdir(with_mbd)
    out = tmp_path / "out"
    res = CliRunner().invoke(main, ["build-cross-study", "--out", str(out)])
    assert res.exit_code == 0, res.output
    chem, rep = (json.loads((out / f"{n}.json").read_text()) for n in ("chemistry", "replication"))
    with gzip.open(out / "tables" / "gene_body.study_means.tsv.gz", "rt") as fh:
        assert fh.readline().split("\t")[0] == "gene_id" and len(fh.readlines()) == 4
    page = (repo_root / "site" / "atlas" / "chemistry.html").read_text()
    for key in ("reference", "studies", "classes", "headline", "low", "min_pair", "total_genes"):
        assert key in chem and f"data.{key}" in page, key
    for key in ("rho", "rho_methylated", "ceiling", "genes", "median_diff", "bins", "density"):
        assert key in chem["classes"]["gene_body"]["against"][0] and f"r.{key}" in page, key
    page = (repo_root / "site" / "atlas" / "replication.html").read_text()
    for key in ("headline", "without", "kinds", "studies", "claims", "reasons", "counts"):
        assert key in rep and f"data.{key}" in page, key
