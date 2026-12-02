"""Tests for `whale build-dashboard` (src/whale/dashboard.py). No network access."""
from __future__ import annotations

import gzip
import json
import shutil
import subprocess

import pytest
import yaml
from click.testing import CliRunner
from conftest import LEAD

from whale.cli import main
from whale.dashboard import build, finding, gene_view, mirror_summary, write
from whale.reference import gene_info_path, write_gene_info

URL = "https://github.com/sr320/project-red-whale"


@pytest.fixture
def repo(tmp_path, repo_root, filled_study):
    """A copy of the registry with one study registered on main (WANG2020) and its status."""
    for rel in ("registry", "schemas"):
        shutil.copytree(repo_root / rel, tmp_path / rel)
    # Only the study registered below: studies registered on the real main must not change the counts.
    for path in (tmp_path / "registry" / "studies").glob("[!_]*.yaml"):
        path.unlink()
    (tmp_path / "data" / "reference").mkdir(parents=True)
    shutil.copytree(repo_root / "config", tmp_path / "config")
    # A fixed backlog, so the counts do not move with registry/backlog.tsv.
    shutil.copyfile(repo_root / "tests" / "fixtures" / "backlog.tsv", tmp_path / "registry" / "backlog.tsv")
    (tmp_path / "registry" / "studies" / "WANG2020_TIDAL_HEAT_WGBS.yaml").write_text(yaml.safe_dump(filled_study))
    return tmp_path


def _claim(acc, sid, stage, machine="raven", part=None):
    return {"study_id": sid, "part": part or "", "accession": acc, "stage": stage, "profile": machine,
            "machine": machine, "claimed_by": "t", "claimed_on": "2026-10-23", "updated": "2026-10-24",
            "branch": f"study/{acc}/{sid}" + (f".part-{part}" if part else "")}


def _by_acc(data):
    return {s["accession"]: s for s in data["studies"]}


def test_build_merges_backlog_registry_claims_and_mirror(repo):
    claims = [_claim("PRJNA173440", "WANG2014_FIRST_METHYLOMES_WGBS", "fastq_staged")]
    ledger = {"SRR1_1.fastq.gz": {"run_accession": "SRR1", "bytes": "2000000000", "source": "ncbi_sra",
                                  "mirrored_on": "2026-10-23"},
              "SRR1_2.fastq.gz": {"run_accession": "SRR1", "bytes": "1000000000", "source": "ncbi_sra",
                                  "mirrored_on": "2026-10-24"}}
    data = build(repo, claims=claims, mirrors={"PRJNA173440": ledger, "PRJNA682817": None},
                 repo_url=URL, now="2026-10-24T00:00:00Z")
    s = _by_acc(data)
    assert len(data["studies"]) == 5 and data["totals"]["backlog"] == 5

    w = s["PRJNA173440"]
    assert (w["state"], w["stage"], w["machine"]) == ("in progress", "fastq_staged", "raven")
    assert w["stage_index"] == [st["id"] for st in data["stages"]].index("fastq_staged")
    assert w["branch_url"] == f"{URL}/tree/study/PRJNA173440/WANG2014_FIRST_METHYLOMES_WGBS"
    assert w["mirror"] == {"files": 2, "runs": 1, "gb": 3.0, "sources": {"ncbi_sra": 2}, "last_mirrored": "2026-10-24"}

    r = s["PRJNA562805"]   # registered on main, not claimed
    assert (r["registered"], r["state"], r["stage"]) == (True, "registered", None)
    assert r["paired_rnaseq"] == "same_animals" and r["goals"] == [1, 2] and r["tissues"] == ["gill"]

    n = s["PRJNA807732"]   # backlog only, no name yet
    assert n["study_id"] is None and n["state"] == "not started"

    t = data["totals"]
    assert (t["registered"], t["in_progress"], t["done"]) == (1, 1, 0)
    assert t["mirrored_gb"] == 3.0 and t["mirrored_studies"] == 1
    assert t["by_stage"]["fastq_staged"] == 1
    assert data["claims_available"] and data["mirror_available"]
    assert "excluded" not in [st["id"] for st in data["stages"]]


def test_merged_study_reads_its_status_on_main(repo):
    status_dir = repo / "data" / "studies" / "WANG2020_TIDAL_HEAT_WGBS"
    status_dir.mkdir(parents=True)
    (status_dir / "status.yaml").write_text(yaml.safe_dump({
        "study_id": "WANG2020_TIDAL_HEAT_WGBS", "stage": "summarized", "profile": "raven", "machine": "raven",
        "history": [{"stage": "summarized", "date": "2026-11-02", "machine": "raven"}]}))
    data = build(repo, claims=[], mirrors={}, repo_url=URL)
    r = _by_acc(data)["PRJNA562805"]
    assert (r["state"], r["stage"], r["updated"]) == ("done", "merged", "2026-11-02")
    # Merged on the lead assembly, with no run recorded on the other: the check is still owed.
    assert r["second_assembly_check"] == "pending" and data["totals"]["second_assembly_check_pending"] == 1
    assert [(a["role"], a["stage"]) for a in r["assemblies"]] == [("lead", None), ("check", None)]
    assert [a["role"] for a in data["assemblies"]] == ["lead", "check"]
    status = yaml.safe_load((status_dir / "status.yaml").read_text())
    status["assemblies"] = {a["assembly"]: {"role": a["role"], "stage": "summarized", "date": "2026-11-03"}
                            for a in data["assemblies"]}
    (status_dir / "status.yaml").write_text(yaml.safe_dump(status))
    data = build(repo, claims=[], mirrors={}, repo_url=URL)
    r = _by_acc(data)["PRJNA562805"]
    assert r["second_assembly_check"] == "done" and data["totals"]["second_assembly_check_pending"] == 0
    assert data["totals"]["done"] == 1 and data["totals"]["by_stage"]["merged"] == 1
    assert r["branch_url"] == f"{URL}/tree/main/data/studies/WANG2020_TIDAL_HEAT_WGBS"


def _git_repo(repo):
    def git(*args):
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
                       cwd=repo, check=True, capture_output=True)
    git("init", "-q", "-b", "main")
    git("add", "-A")
    git("commit", "-q", "-m", "main")
    return git


def test_a_merged_branch_left_on_the_remote_is_not_a_claim(repo):
    """The study PR merged but its branch was kept: the study is done, not in progress."""
    status_dir = repo / "data" / "studies" / "WANG2020_TIDAL_HEAT_WGBS"
    status_dir.mkdir(parents=True)
    (status_dir / "status.yaml").write_text(yaml.safe_dump({
        "study_id": "WANG2020_TIDAL_HEAT_WGBS", "stage": "summarized", "profile": "raven", "machine": "raven",
        "history": [{"stage": "summarized", "date": "2026-11-02", "machine": "raven"}]}))
    git = _git_repo(repo)
    claim = _claim("PRJNA562805", "WANG2020_TIDAL_HEAT_WGBS", "summarized")
    git("update-ref", f"refs/remotes/origin/{claim['branch']}", "HEAD")
    data = build(repo, claims=[claim], mirrors={}, repo_url=URL)
    r = _by_acc(data)["PRJNA562805"]
    assert (r["state"], r["stage"]) == ("done", "merged")
    assert (data["totals"]["done"], data["totals"]["in_progress"]) == (1, 0)

    # A re-run pushed to the same branch after the merge is a claim again.
    git("commit", "-q", "--allow-empty", "-m", "re-run")
    git("update-ref", f"refs/remotes/origin/{claim['branch']}", "HEAD")
    git("reset", "-q", "--hard", "HEAD~1")
    r = _by_acc(build(repo, claims=[claim], mirrors={}, repo_url=URL))["PRJNA562805"]
    assert (r["state"], r["stage"]) == ("in progress", "summarized")


def test_parts_report_the_furthest_stage(repo):
    claims = [_claim("PRJEB60400", "POMS2023_ADAPTATION_WGBS", "aligned", part="gill"),
              _claim("PRJEB60400", "POMS2023_ADAPTATION_WGBS", "fastq_staged", "klone", part="mantle")]
    p = _by_acc(build(repo, claims=claims, mirrors=None, repo_url=URL))["PRJEB60400"]
    assert p["stage"] == "aligned" and p["parts"] == ["gill", "mantle"]


def test_unavailable_sources_are_flagged(repo):
    data = build(repo, claims=None, mirrors=None, repo_url=URL)
    assert not data["claims_available"] and not data["mirror_available"]
    assert all(s["mirror"] is None for s in data["studies"])


def _summary(sid, date, part=None):
    return {"study_id": sid, "part": part, "generated_on": date, "libraries": 2, "passed": 2, "failed": [],
            "qc": {"mapping_pct": {"median": 50.0}, "conversion_pct": {"median": 99.1}, "cpgs_5x": {"median": 3e6}},
            "cpg_methylation_pct": {"n": 2, "median": 12.5, "min": 12.0, "max": 13.0},
            "by_factor": [{"factor_id": "heat", "column": "heat", "reference_level": "C",
                           "levels": [{"level": "C", "n": 1, "mean": 12.0, "sd": None},
                                      {"level": "H", "n": 1, "mean": 13.0, "sd": None}]}]}


def test_findings_come_from_study_summaries(repo):
    d = repo / "data" / "studies" / "WANG2020_TIDAL_HEAT_WGBS"
    (d / LEAD).mkdir(parents=True)
    (d / LEAD / "study_summary.yaml").write_text(yaml.safe_dump(_summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01")))
    branch = [{"summary": _summary("WANG2014_FIRST_METHYLOMES_WGBS", "2026-11-05"),
               "ref": "study/PRJNA173440/WANG2014_FIRST_METHYLOMES_WGBS",
               "path": f"data/studies/WANG2014_FIRST_METHYLOMES_WGBS/{LEAD}/study_summary.yaml"}]
    f = build(repo, claims=[], mirrors={}, repo_url=URL, branch_summaries=branch)["findings"]
    assert [x["studies"] for x in f] == [["WANG2014_FIRST_METHYLOMES_WGBS"], ["WANG2020_TIDAL_HEAT_WGBS"]]
    newest, merged = f
    assert newest["status"].startswith("provisional") and "/blob/study/PRJNA173440/" in newest["link"]
    assert merged["status"] == "merged" and merged["goal"] == "1, 2"
    assert merged["title"] == "WANG2020_TIDAL_HEAT_WGBS: median CpG methylation 12.5% across 2 libraries"
    assert "3.0 M CpGs at ≥5×" in merged["summary"] and "By heat: C 12% (n=1), H 13% (n=1)." in merged["summary"]
    assert merged["link"] == f"{URL}/blob/main/data/studies/WANG2020_TIDAL_HEAT_WGBS/{LEAD}/study_summary.yaml"


def test_finding_names_the_snp_mask(repo):
    from whale.dashboard import finding
    s = _summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01")
    s["snp_mask"] = {"mask_id": "GCF_X.snpmask.v1", "cpgs_masked": 628253, "sha256": "x"}
    f = finding({"summary": s, "ref": None, "path": "p"}, None, URL)
    assert "leave out 628,253 CpGs on C/T SNPs (mask GCF_X.snpmask.v1)" in f["summary"]


def test_branch_summary_supersedes_main(repo):
    d = repo / "data" / "studies" / "WANG2020_TIDAL_HEAT_WGBS"
    (d / LEAD).mkdir(parents=True)
    (d / LEAD / "study_summary.yaml").write_text(yaml.safe_dump(_summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01")))
    branch = [{"summary": _summary("WANG2020_TIDAL_HEAT_WGBS", "2026-12-01"), "ref": "study/x/y", "path": "p"}]
    f = build(repo, claims=[], mirrors={}, repo_url=URL, branch_summaries=branch)["findings"]
    assert len(f) == 1 and f[0]["date"] == "2026-12-01"


def _gz(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)


def _gene_study(repo, sid="WANG2020_TIDAL_HEAT_WGBS"):
    """A merged study with gene matrices: 3 libraries (C, C, H), 3 genes."""
    d = repo / "data" / "studies" / sid
    summary = _summary(sid, "2026-11-01")
    summary["genome_assembly"] = LEAD
    summary["methylomes"] = {"url": "https://gannet.example/methylomes/X/"}
    (d / LEAD).mkdir(parents=True)
    (d / LEAD / "study_summary.yaml").write_text(yaml.safe_dump(summary))
    (d / "samplesheet.tsv").write_text("sample_id\theat\nA\tC\nB\tC\nC\tH\n")
    for cls in ("gene_body", "promoter"):
        # g1: covered everywhere; g2: one library under 5 CpGs; g3: never.
        _gz(d / LEAD / "genes" / f"{cls}.meth_pct.tsv.gz",
            [["gene_id", "A", "B", "C"], ["g1", "10.000", "20.000", "60.000"], ["g2", "50.000", "", "70.000"], ["g3", "", "", ""]])
        _gz(d / LEAD / "genes" / f"{cls}.cpgs.tsv.gz",
            [["gene_id", "A", "B", "C"], ["g1", 9, 9, 9], ["g2", 9, 0, 3], ["g3", 0, 0, 0]])
    write_gene_info([{"gene_id": "g1", "symbol": "HSP70", "description": "heat shock protein 70", "biotype": "protein_coding",
                      "chrom": "c", "start": 0, "end": 9, "strand": "+"}], gene_info_path(repo, LEAD))
    return {"summary": summary, "ref": None, "path": f"data/studies/{sid}/{LEAD}/study_summary.yaml"}


def test_gene_view(repo):
    v = gene_view(repo, _gene_study(repo), URL)
    assert (v["libraries"], v["genes"], v["named"], v["status"]) == (3, 3, True, "merged")
    cols = v["columns"]
    rows = {r[0]: dict(zip(cols, r, strict=True)) for r in v["rows"]}
    g1, g2, g3 = rows["g1"], rows["g2"], rows["g3"]
    assert (g1["symbol"], g1["gene_body"], g1["gene_body_n"]) == ("HSP70", 30.0, 3)
    assert (g1["gene_body:heat=C"], g1["gene_body:heat=H"]) == (15.0, 60.0)
    assert (g2["symbol"], g2["gene_body"], g2["gene_body_n"]) == ("", 50.0, 1)   # B and C under 5 CpGs
    assert (g3["gene_body"], g3["gene_body_n"]) == (None, 0)
    body = v["hist"][0]
    assert body["genes"] == 1 and body["bins"][15] == 1 and sum(body["bins"]) == 1   # only g1, at 30%
    assert v["tables"][0]["url"] == f"{URL}/raw/main/data/studies/WANG2020_TIDAL_HEAT_WGBS/{LEAD}/genes/gene_body.meth_pct.tsv.gz"
    assert v["per_sample_url"] == "https://gannet.example/methylomes/X/"


def test_gene_tables_are_written_beside_data_json(repo, tmp_path):
    _gene_study(repo)
    data = build(repo, claims=[], mirrors={}, repo_url=URL)
    assert len(data["genes"]) == 1 and "rows" in data["genes"][0]
    out = write(data, tmp_path / "site" / "data.json")
    written = json.loads(out.read_text())["genes"][0]
    assert "rows" not in written and written["file"] == "genes/WANG2020_TIDAL_HEAT_WGBS.json"
    table = json.loads((tmp_path / "site" / written["file"]).read_text())
    assert table["columns"][:4] == ["gene_id", "symbol", "description", "biotype"] and len(table["rows"]) == 3


def test_study_without_gene_matrices_has_no_gene_view(repo):
    d = repo / "data" / "studies" / "WANG2020_TIDAL_HEAT_WGBS"
    (d / LEAD).mkdir(parents=True)
    (d / LEAD / "study_summary.yaml").write_text(yaml.safe_dump(_summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01")))
    assert build(repo, claims=[], mirrors={}, repo_url=URL)["genes"] == []


def test_finding_card_fields(repo):
    """The page shows a few numbers, excluded libraries counted by reason, and details folded away."""
    s = _summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01")
    s["failed"] = [{"sample_id": "A", "reasons": "mapping 0.1% < 20.0%; conversion 2.12% < 98.0%; 1854 CpGs at >=5x < 1000000"},
                   {"sample_id": "B", "reasons": "3511 CpGs at >=5x < 1000000"}]
    f = finding({"summary": s, "ref": None, "path": "p"}, None, URL)
    assert [x["label"] for x in f["stats"]][:4] == ["Passed QC", "Mapping", "Conversion", "CpGs ≥5×"]
    assert f["excluded"] == {"n": 2, "reasons": [("< 1 M CpGs at ≥5×", 2), ("conversion < 98%", 1), ("mapping < 20%", 1)]}
    assert all("A (" not in d for d in f["details"])
    assert finding({"summary": _summary("WANG2020_TIDAL_HEAT_WGBS", "2026-11-01"), "ref": None, "path": "p"},
                   None, URL)["excluded"] is None


def test_mirror_summary_empty():
    assert mirror_summary(None) is None and mirror_summary({}) is None


def test_cli_writes_data_json(repo, tmp_path, monkeypatch):
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    monkeypatch.setenv("WHALE_REPO", str(repo))
    monkeypatch.setenv("GITHUB_REPOSITORY", "sr320/project-red-whale")
    out = tmp_path / "out" / "data.json"
    res = CliRunner().invoke(main, ["build-dashboard", "--no-claims", "--no-mirror", "--out", str(out)])
    assert res.exit_code == 0, res.output
    data = json.loads(out.read_text())
    assert data["repo_url"] == URL and data["totals"]["backlog"] == 5


def test_write(tmp_path):
    p = write({"a": 1}, tmp_path / "x" / "data.json")
    assert json.loads(p.read_text()) == {"a": 1}


def test_page_reads_every_key_it_uses(repo_root):
    """The page and the builder agree on field names."""
    html = (repo_root / "site" / "index.html").read_text()
    data = build(repo_root, claims=[], mirrors={}, repo_url=URL)
    for key in ("date", "title", "goal", "status", "link", "stats", "details", "excluded"):
        assert f"f.{key}" in html, key
    for key in ("study_id", "part", "libraries", "genes", "status", "hist", "tables", "per_sample_url", "file",
                "min_cpgs", "bin", "snp_mask"):
        assert f"v.{key}" in html, key
    for key in ("generated_at", "commit", "repo_url", "claims_available", "mirror_available", "stages",
                "totals", "studies", "findings", "genes", "assemblies", "pilots", "gene_map"):
        assert key in data and f"data.{key}" in html, key
    for key in data["totals"]:
        assert f"t.{key}" in html, key
    for key in ("study_id", "accession", "chemistry", "runs", "fastq_gb", "mirror", "stage", "stage_index",
                "state", "machine", "profile", "paired_rnaseq", "parts", "branch_url", "updated", "notes"):
        assert f"s.{key}" in html, key


def test_each_assembly_reports_its_own_progress(repo):
    claim = dict(_claim("PRJNA562805", "WANG2020_TIDAL_HEAT_WGBS", "summarized", "klone"),
                 assemblies={LEAD: "summarized"},
                 assembly_runs={LEAD: {"stage": "summarized", "date": "2026-12-02", "machine": "klone"}})
    row = _by_acc(build(repo, claims=[claim], mirrors={}, repo_url=URL))["PRJNA562805"]
    lead, check = row["assemblies"]
    assert (lead["role"], lead["stage"], lead["date"], lead["machine"]) == ("lead", "summarized", "2026-12-02", "klone")
    assert lead["stage_index"] is not None
    assert (check["role"], check["stage"], check["stage_index"], check["date"]) == ("check", None, None, None)


def test_pilot_view_from_the_recorded_pilot(repo):
    sid = "WANG2020_TIDAL_HEAT_WGBS"
    d = repo / "data" / "studies" / sid
    d.mkdir(parents=True, exist_ok=True)
    assert build(repo, claims=[], mirrors={}, repo_url=URL)["pilots"] == []
    (d / "pilot.yaml").write_text(yaml.safe_dump({
        "study_id": sid, "assembly": LEAD, "date": "2026-12-02", "decided_by": "T",
        "library_type": "non_directional", "bismark_mode_args": "--non_directional", "trim_args": "",
        "swap_mates": [], "overrides_suggestion": [], "note": None,
        "suggestion": {"reasons": ["all 2 pilot libraries are non_directional"]},
        "pilot_run": {"pilot_reads": 1000000},
        "libraries": {"A": {"library_type": "non_directional"}, "B": {"library_type": "non_directional"}}}))
    (d / "pilot.tsv").write_text(
        "sample_id\tmode\tmapping_pct\tpct_complementary_strands\n"
        "A\tdirectional\t30.0\t0.0\nA\tnon_directional\t58.0\t48.0\nA\tpbat\t29.0\t100.0\n"
        "B\tdirectional\t32.0\t0.0\nB\tnon_directional\t62.0\t52.0\nB\tpbat\t31.0\t100.0\n")
    (p,) = build(repo, claims=[], mirrors={}, repo_url=URL)["pilots"]
    assert p["library_type"] == "non_directional" and p["libraries"] == 2 and p["status"] == "merged"
    assert {m["mode"]: m["median"] for m in p["modes"]} == {"directional": 31.0, "non_directional": 60.0, "pbat": 30.0}
    assert p["complementary_median"] == 50.0 and p["link"].endswith(f"/blob/main/data/studies/{sid}/pilot.yaml")


def test_gene_map_summary_reads_the_committed_counts(repo, repo_root):
    assert build(repo, claims=[], mirrors={}, repo_url=URL)["gene_map"] is None
    shutil.copytree(repo_root / "data" / "reference" / "gene_map", repo / "data" / "reference" / "gene_map")
    gm = build(repo, claims=[], mirrors={}, repo_url=URL)["gene_map"]
    assert gm["one_to_one"] == gm["lead_by_relationship"]["one_to_one"] == gm["check_by_relationship"]["one_to_one"]
    # The page draws: one to one, no partner, and the rest as split or merged.
    assert gm["one_to_one"] + gm["lead_by_relationship"]["lead_only"] < gm["lead_genes"]
    assert gm["one_to_one"] + gm["check_by_relationship"]["check_only"] < gm["check_genes"]
