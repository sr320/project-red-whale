"""Tests for `whale build-gene-map` (src/whale/gene_map.py). No network access."""
from __future__ import annotations

import gzip
import hashlib
import shutil

import pytest
import yaml
from click.testing import CliRunner
from conftest import CHECK, LEAD, REPO

from whale import gene_map
from whale.cli import main
from whale.reference import gene_info_path, write_gene_info

HEADER = ("#gene category\tcurrent GeneID\tcurrent gene biotype\tcurrent assembly unit\tcurrent genomic accession\t"
          "current gene range\tcurrent gene strand\tprevious GeneID\tprevious gene biotype\tprevious assembly unit\t"
          "previous genomic accession\tprevious gene range\tprevious gene strand\ttranscript category\t"
          "current transcript accession\tcurrent protein accession\tcurrent transcript range\t"
          "previous transcript accession\tprevious protein accession\tprevious transcript range")


def _line(cat, cur, prev, tx="X"):
    c = [cur, "protein_coding", "U", "new1", "1-9", "+"] if cur else ["NA"] * 6
    p = [prev, "protein_coding", "U", "old1", "1-9", "+"] if prev else ["NA"] * 6
    return "\t".join([cat, *c, *p, "Similar", tx, "NA", "1-9", "NA", "NA", "NA"])


def _info(ids, chrom):
    return [{"gene_id": g, "symbol": f"LOC{g}", "description": "", "biotype": "protein_coding" if g != "9" else "lncRNA",
             "chrom": chrom, "start": 0, "end": 9, "strand": "+"} for g in ids]


@pytest.fixture
def repo(tmp_path):
    shutil.copytree(REPO / "config", tmp_path / "config")
    write_gene_info(_info(["1", "2", "3", "4", "5", "6", "9"], "old1"), gene_info_path(tmp_path, LEAD))
    write_gene_info(_info(["1", "20", "3", "40", "41", "5", "7", "9"], "new1"), gene_info_path(tmp_path, CHECK))
    lines = [
        _line("Identical", "1", "1"), _line("Identical", "1", "1", tx="Y"),   # two transcripts, one gene pair
        _line("Changed locus ID", "20", "2"),                                 # one to one, new GeneID
        _line("Changed locus type", "9", "9"),
        _line("Split", "40", "4"), _line("Split", "41", "4"),                 # one lead gene, two check genes
        _line("Merged", "5", "5"), _line("Merged", "5", "6"),                 # two lead genes, one check gene
        _line("Current-novel", "7", None), _line("Previous-unmapped", None, "3"),
    ]   # GeneID 3 is in both annotations and is not a pair: "3" on the check side is not in the file at all
    src = tmp_path / "compare_prev.txt.gz"
    with gzip.open(src, "wt") as fh:
        fh.write(HEADER + "\n" + "\n".join(lines) + "\n")
    return tmp_path


def test_map_pairs_genes_by_ncbis_table_not_by_gene_id(repo):
    res = gene_map.build_gene_map(repo, source_file=repo / "compare_prev.txt.gz", today="2026-12-01")
    rows = {(r["lead_gene_id"], r["check_gene_id"]): r for r in gene_map.load(repo)}
    assert rows[("1", "1")]["relationship"] == "one_to_one" and rows[("1", "1")]["support"] == "high"
    assert rows[("2", "20")]["relationship"] == "one_to_one" and rows[("2", "20")]["same_gene_id"] == "false"
    assert (rows[("9", "9")]["support"], rows[("9", "9")]["lead_biotype"]) == ("changed", "lncRNA")
    assert {rows[k]["relationship"] for k in (("4", "40"), ("4", "41"))} == {"one_to_many"}
    assert {rows[k]["relationship"] for k in (("5", "5"), ("6", "5"))} == {"many_to_one"}
    # GeneID 3 exists in both annotations but NCBI did not pair it: it is unpaired on both sides.
    assert (rows[("3", "")]["relationship"], rows[("3", "")]["ncbi_category"]) == ("lead_only", "Previous-unmapped")
    assert (rows[("", "3")]["relationship"], rows[("", "3")]["ncbi_category"]) == ("check_only", "not in comparison")
    assert rows[("", "7")]["ncbi_category"] == "Current-novel"

    c = res["counts"]
    assert (c["one_to_one"], c["one_to_one_by_support"]) == (3, {"high": 1, "changed": 2})
    assert c["gene_ids_in_both_annotations"] == 4 and c["gene_ids_in_both_but_not_paired_one_to_one"] == 2
    assert c["lead_genes_by_relationship"] == {"one_to_one": 3, "one_to_many": 1, "many_to_one": 2,
                                               "many_to_many": 0, "lead_only": 1}
    # Every gene of each annotation is in the map exactly once per partner, never dropped.
    assert {r["lead_gene_id"] for r in gene_map.load(repo)} - {""} == {"1", "2", "3", "4", "5", "6", "9"}
    assert {r["check_gene_id"] for r in gene_map.load(repo)} - {""} == {"1", "20", "3", "40", "41", "5", "7", "9"}
    assert gene_map.one_to_one(repo) == {"1": "1"}
    assert gene_map.one_to_one(repo, ("high", "changed")) == {"1": "1", "2": "20", "9": "9"}

    table, summary = gene_map.map_paths(repo)
    doc = yaml.safe_load(summary.read_text())
    assert (doc["lead_assembly"], doc["check_assembly"]) == (LEAD, CHECK) and doc["counts"] == c
    first = table.read_bytes()
    gene_map.build_gene_map(repo, source_file=repo / "compare_prev.txt.gz", today="2026-12-01")
    assert table.read_bytes() == first          # deterministic


def test_a_comparison_of_other_annotations_is_refused(repo):
    swapped = repo / "swapped.txt.gz"
    with gzip.open(swapped, "wt") as fh:   # current and previous the wrong way round
        fh.write(HEADER + "\n" + _line("Identical", "6", "40") + "\n" + _line("Identical", "4", "41") + "\n")
    with pytest.raises(gene_map.GeneMapError, match="not a comparison of these two annotations"):
        gene_map.build_gene_map(repo, source_file=swapped)
    (repo / "junk.txt.gz").write_bytes(gzip.compress(b"hello\n"))
    with pytest.raises(gene_map.GeneMapError, match="does not look like"):
        gene_map.build_gene_map(repo, source_file=repo / "junk.txt.gz")
    gene_info_path(repo, CHECK).unlink()
    with pytest.raises(gene_map.GeneMapError, match="build-gene-info"):
        gene_map.build_gene_map(repo, source_file=repo / "compare_prev.txt.gz")


def test_fetch_checks_ncbis_md5(repo, tmp_path):
    data = (repo / "compare_prev.txt.gz").read_bytes()
    folder = f"{CHECK}_NAME"
    name = f"Annotation_comparison/{folder}_compare_prev.txt.gz"

    good = hashlib.md5(data).hexdigest()

    def get_text(url, md5=None):
        md5 = md5 or good
        return f"{md5}  ./{name}\n" if url.endswith("md5checksums.txt") else f'<a href="{folder}/">x</a>'

    def download(url, dest):
        assert url.endswith(name)
        dest.write_bytes(data)

    res = gene_map.build_gene_map(repo, cache=tmp_path / "cache", get_text=get_text, download=download)
    assert res["counts"]["one_to_one"] == 3
    assert yaml.safe_load(res["summary"].read_text())["source"]["md5_ncbi"] == good
    with pytest.raises(gene_map.GeneMapError, match="does not match NCBI"):
        gene_map.build_gene_map(repo, cache=tmp_path / "c2", get_text=lambda u: get_text(u, md5="0" * 32), download=download)
    with pytest.raises(gene_map.GeneMapError, match="only for a"):
        gene_map.comparison_source(CHECK, get_text=lambda u: "" if u.endswith("md5checksums.txt") else f'<a href="{folder}/">x</a>')


def test_cli_and_the_committed_map(repo, monkeypatch):
    monkeypatch.setenv("WHALE_REPO", str(repo))
    res = CliRunner().invoke(main, ["build-gene-map", "--source", str(repo / "compare_prev.txt.gz")])
    assert res.exit_code == 0, res.output
    assert "3 genes pair one to one" in res.output and "never pair by GeneID alone" in res.output


def test_committed_map_covers_both_gene_tables():
    """The map in the repository lists every gene of both committed gene tables."""
    from whale.reference import read_gene_info

    table, summary = gene_map.map_paths(REPO)
    if not table.exists():
        pytest.skip("no gene map committed yet (Phase 2)")
    rows = gene_map.load(REPO)
    assert {r["lead_gene_id"] for r in rows} - {""} == set(read_gene_info(gene_info_path(REPO, LEAD)))
    assert {r["check_gene_id"] for r in rows} - {""} == set(read_gene_info(gene_info_path(REPO, CHECK)))
    counts = yaml.safe_load(summary.read_text())["counts"]
    one = [r for r in rows if r["relationship"] == "one_to_one"]
    assert len(one) == counts["one_to_one"] == len({r["lead_gene_id"] for r in one}) == len({r["check_gene_id"] for r in one})
