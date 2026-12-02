"""The species, its assemblies and the resource's own name: config/species.yaml.

Everything species-specific is read from that one file (PLAN.md §5), so the
code copied from White Whale holds no taxid, species name or assembly
accession of its own.

Assemblies are a list, lead first (PLAN.md §4.1). The lead assembly is what
the dashboard, the atlas and paper replication are built on; every other one
is a second-assembly check. Results are kept per assembly and never mixed.
"""
from __future__ import annotations

from functools import cache
from pathlib import Path

import yaml

from whale.paths import find_repo

SPECIES_FILE = Path("config/species.yaml")


class SpeciesError(RuntimeError):
    """config/species.yaml is missing or does not say what it must."""


@cache
def _load(path: Path) -> dict:
    if not path.exists():
        raise SpeciesError(f"{path} is missing; it names the species and assemblies.")
    doc = yaml.safe_load(path.read_text()) or {}
    for key in ("species", "ncbi_taxid", "assemblies", "resource", "repository"):
        if not doc.get(key):
            raise SpeciesError(f"{path} has no `{key}`.")
    if len(set(doc["assemblies"])) != len(doc["assemblies"]):
        raise SpeciesError(f"{path} lists an assembly twice.")
    return doc


def load_species(repo: Path | None = None) -> dict:
    return _load((Path(repo) if repo else find_repo()).resolve() / SPECIES_FILE)


def taxid(repo: Path | None = None) -> str:
    return str(load_species(repo)["ncbi_taxid"])


def species_name(repo: Path | None = None) -> str:
    return load_species(repo)["species"]


def deposited_names(repo: Path | None = None) -> list[str]:
    doc = load_species(repo)
    return list(doc.get("deposited_names") or [doc["species"]])


def resource_name(repo: Path | None = None) -> str:
    return load_species(repo)["resource"]


def repository_url(repo: Path | None = None) -> str:
    return f"https://github.com/{load_species(repo)['repository']}"


def assemblies(repo: Path | None = None) -> list[str]:
    """Every assembly a dataset is processed on, lead first."""
    return list(load_species(repo)["assemblies"])


def lead_assembly(repo: Path | None = None) -> str:
    return assemblies(repo)[0]


def check_assemblies(repo: Path | None = None) -> list[str]:
    return assemblies(repo)[1:]


def assembly_role(accession: str, repo: Path | None = None) -> str | None:
    """'lead', 'check', or None for an assembly this resource does not use."""
    names = assemblies(repo)
    if accession not in names:
        return None
    return "lead" if accession == names[0] else "check"
