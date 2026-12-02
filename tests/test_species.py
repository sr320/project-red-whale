"""config/species.yaml is the one place the species and its assemblies are named (PLAN.md §5)."""
from __future__ import annotations

import re
import subprocess

from conftest import CHECK, LEAD, REPO

from whale import species
from whale.reference import load_assemblies, registry_problems

# Where White Whale may be named: the plan and the vendoring log.
ALLOWED = {"PLAN.md", "VENDORED_FROM_WHITE_WHALE.md", "tests/test_species.py"}
# White Whale's species, taxid and assembly. Built from pieces so this file passes its own check.
FOREIGN = re.compile("|".join(["gi" + "gas", "Maga" + "llana", "291" + "59", "GCF_9638" + "53765", "xbMag" + "Giga",
                               "Pacific" + " oyster"]), re.IGNORECASE)


def _files():
    """Tracked and untracked-but-not-ignored text files."""
    out = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard"], cwd=REPO,
                         capture_output=True, text=True, check=True).stdout.split("\n")
    return [f for f in out if f and f not in ALLOWED and (REPO / f).is_file()]


def _text(path):
    try:
        return path.read_text()
    except UnicodeDecodeError:
        return None


def test_no_literal_of_the_source_species_is_left():
    hits = []
    for f in _files():
        text = _text(REPO / f)
        for i, line in enumerate((text or "").splitlines(), 1):
            if FOREIGN.search(line):
                hits.append(f"{f}:{i}: {line.strip()[:100]}")
    assert not hits, "\n".join(hits)


def test_the_taxid_and_assemblies_are_written_only_in_their_own_files():
    """Code, workflows, schemas and site read them; only the two registries hold them.
    Tests and docs may quote them."""
    taxid = species.taxid(REPO)
    holders = {"config/species.yaml", "data/reference/genome_assemblies.yaml"}
    code = [f for f in _files() if f.startswith(("src/", "workflows/", "modules/", "schemas/", "site/", "config/"))
            and f not in holders]
    hits = []
    for f in code:
        text = _text(REPO / f) or ""
        for needle in (LEAD, CHECK):
            if needle in text:
                hits.append(f"{f}: {needle}")
        if re.search(rf"\b{taxid}\b", text):
            hits.append(f"{f}: taxid {taxid}")
    assert not hits, "\n".join(hits)


def test_species_file_and_assembly_registry_agree():
    assert species.assemblies(REPO) == [LEAD, CHECK] and species.lead_assembly(REPO) == LEAD
    assert species.check_assemblies(REPO) == [CHECK]
    assert (species.assembly_role(LEAD, REPO), species.assembly_role(CHECK, REPO)) == ("lead", "check")
    assert species.assembly_role("GCF_000000001.1", REPO) is None
    assert registry_problems(REPO) == []
    by_acc = {a["ncbi_assembly_accession"]: a for a in load_assemblies(REPO)}
    assert by_acc[LEAD].get("default") is True and by_acc[CHECK].get("check") is True
    assert all(a["species"] in species.deposited_names(REPO) for a in by_acc.values())


def test_a_registry_that_disagrees_is_reported(tmp_path):
    import shutil

    import yaml

    shutil.copytree(REPO / "config", tmp_path / "config")
    (tmp_path / "data" / "reference").mkdir(parents=True)
    doc = yaml.safe_load((REPO / "data" / "reference" / "genome_assemblies.yaml").read_text())
    for a in doc["assemblies"]:      # swap the roles
        a["default"], a["check"] = bool(a.get("check")), bool(a.get("default"))
    (tmp_path / "data" / "reference" / "genome_assemblies.yaml").write_text(yaml.safe_dump(doc))
    problems = registry_problems(tmp_path)
    assert any("lead assembly" in p for p in problems) and any("check: true" in p for p in problems)


def test_the_autopilot_was_left_behind():
    assert not (REPO / "src" / "whale" / "autopilot").exists()
    assert not (REPO / "config" / "autopilot.yaml").exists()
    from click.testing import CliRunner

    from whale.cli import main
    res = CliRunner().invoke(main, ["--help"])
    assert "autopilot" not in res.output and "assemblies" in res.output
