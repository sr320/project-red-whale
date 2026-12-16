"""Tests for `whale regulation-check` (src/whale/regulation_check.py)."""
from __future__ import annotations

import csv
import gzip

import numpy as np

from whale.regulation_check import (
    check_study,
    compare_test,
    differential_studies,
    read_tests,
    relationships,
    shared_relationships,
)

MAP = {
    "1": {"check_gene_id": "1", "relationship": "one_to_one", "support": "high"},
    "2": {"check_gene_id": "20", "relationship": "one_to_one", "support": "changed"},
    "3": {"check_gene_id": "3", "relationship": "one_to_one", "support": "high"},
    "4": {"check_gene_id": "40", "relationship": "one_to_many", "support": ""},
    "5": {"check_gene_id": "5", "relationship": "one_to_one", "support": "high"},
    "6": {"check_gene_id": "6", "relationship": "one_to_one", "support": "high"},
}


def test_each_significant_gene_gets_one_outcome():
    lead = {"1": (5.0, 0.01), "2": (-4.0, 0.01), "3": (3.0, 0.02), "4": (3.0, 0.02), "5": (2.0, 0.04),
            "6": (1.0, 0.5), "7": (1.0, 0.01)}
    # 1 significant, same way; 20 short of the cut, same way; 3 significant the other way; 5 not tested.
    # "2" on the check assembly is another gene: pairing goes through the map, not the GeneID.
    check = {"1": (6.0, 0.02), "20": (-3.0, 0.2), "2": (9.0, 0.001), "3": (-3.0, 0.01), "40": (3.0, 0.01),
             "6": (1.0, 0.6)}
    rows, n = compare_test(lead, check, MAP)
    out = {r["lead_gene_id"]: (r["outcome"], r.get("same_direction")) for r in rows}
    assert out == {"1": ("holds", True), "2": ("assembly_dependent", True), "3": ("assembly_dependent", False),
                   "4": ("not_comparable", None), "5": ("not_comparable", None), "7": ("not_comparable", None)}
    assert n["outcomes"] == {"holds": 1, "assembly_dependent": 2, "not_comparable": 3}
    assert n["significant_check"] == 4 and n["same_direction"] == 2 and n["genes_tested_on_both"] == 4


def _gz(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows([header, *rows])


def test_read_tests_takes_every_coefficient_and_skips_genes_without_fdr(tmp_path):
    _gz(tmp_path / "differential" / "main.gene_body.tsv.gz",
        ["gene_id", "diff_a", "stat_a", "fdr_a", "diff_a:b", "stat_a:b", "fdr_a:b"],
        [["1", "5", "2", "0.01", "", "-3", "0.2"], ["2", "1", "1", "NA", "", "1", "0.3"]])
    _gz(tmp_path / "rnaseq" / "differential" / "x.tsv.gz", ["gene_id", "log2fc", "fdr"], [["1", "-2", "0.03"]])
    assert read_tests(tmp_path) == {
        ("methylation gene_body", "main a"): {"1": (5.0, 0.01)},
        ("methylation gene_body", "main a:b"): {"1": (-3.0, 0.2), "2": (1.0, 0.3)},
        ("expression", "x"): {"1": (-2.0, 0.03)}}


def test_shared_relationships_use_the_same_genes_on_both():
    rng = np.random.default_rng(0)
    meth = rng.uniform(0, 100, 200)
    rows = [{"gene_id": str(i), "all.gene_body": m, "all.expr": m / 10, "all.noise": None} for i, m in enumerate(meth)]
    check = [dict(r, gene_id=f"c{r['gene_id']}") for r in rows[:150]]
    gmap = {str(i): {"check_gene_id": f"c{i}", "relationship": "one_to_one", "support": "high"} for i in range(200)}
    assert shared_relationships(rows, check, gmap) == {"level": {"genes": 150, "lead": 1.0, "check": 1.0}}


def test_relationship_holds_only_with_the_same_verdict():
    def study(rho, noise, plastic):
        return {"pooled": {"gene_body": {"genes": 100, "rho": rho},
                           "opportunity": {"noise": {"genes": 90, "partial_rho": -0.2, "verdict": noise},
                                           "isoforms": None}},
                "change": {"contrasts": [{"contrast_id": "c", "cochange": None,
                                          "plasticity": {"genes": 80, "partial_rho": -0.2, "verdict": plastic}}]}}
    out = {r["relationship"]: r["outcome"] for r in relationships(
        study(0.5, "supported", "supported"), study(0.4, "negligible", "supported"), {})}
    assert out == {"expression level": "holds", "expression noise": "assembly_dependent", "plasticity, c": "holds"}


def test_study_without_rnaseq_is_compared_on_methylation_alone(tmp_path, monkeypatch):
    monkeypatch.setattr("whale.regulation_check.species.lead_assembly", lambda repo: "L")
    monkeypatch.setattr("whale.regulation_check.species.check_assemblies", lambda repo: ["C"])
    monkeypatch.setattr("whale.regulation_check.read_map", lambda repo: [{"lead_gene_id": k, **v} for k, v in MAP.items()])
    base = tmp_path / "data" / "studies"
    head = ["gene_id", "diff_a", "fdr_a"]
    _gz(base / "S" / "L" / "differential" / "main.gene_body.tsv.gz", head, [["1", "5", "0.01"], ["2", "-5", "0.01"]])
    _gz(base / "S" / "C" / "differential" / "main.gene_body.tsv.gz", head, [["1", "4", "0.02"], ["20", "-1", "0.6"]])
    _gz(base / "LEADONLY" / "L" / "differential" / "main.gene_body.tsv.gz", head, [["1", "5", "0.01"]])
    assert differential_studies(tmp_path) == ["S"]
    res = check_study(tmp_path, "S")
    assert res["relationships"] == []
    assert res["differential"][0]["outcomes"] == {"holds": 1, "assembly_dependent": 1, "not_comparable": 0}
    assert (base / "S" / "assembly_check" / "differential.genes.tsv.gz").exists()
