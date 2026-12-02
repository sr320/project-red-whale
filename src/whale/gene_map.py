"""The gene ID map between the lead assembly's annotation and a check assembly's.

Results on two assemblies are compared only at gene level and only through
this map (PLAN.md §4.1, rule 6); lift-over is never used. The map is not
computed here. It is NCBI's own: when NCBI re-annotates a species on a new
assembly it publishes ``Annotation_comparison/*_compare_prev.txt.gz`` in the
new assembly's folder, pairing each gene with the gene it best matches in the
previous annotation, using alignments between the two assemblies and the
overlap of exons, and saying how the pair differs (README.txt in that folder).
For this species the current annotation is the check assembly's and the
previous one is the lead's.

``whale build-gene-map`` downloads that file, checks it against NCBI's MD5,
checks that it really compares these two annotations (its gene IDs and
sequence names must be the ones in the two committed gene tables), and writes

* ``data/reference/gene_map/<LEAD>__<CHECK>.tsv.gz``: one row per pair of
  matched genes, and one row for every gene with no partner;
* ``data/reference/gene_map/<LEAD>__<CHECK>.yaml``: where the file came from
  and how many genes pair one to one.

Two things the map makes explicit:

* **A shared GeneID is not a match.** NCBI carries a GeneID over to the new
  annotation when it can, but some carried-over genes sit in regions the two
  assemblies do not align ("Moved"). Pair genes by this table, never by ID.
* **Only one-to-one pairs are compared**, and `support` says how alike the two
  gene models are: `high` (NCBI: Identical or Similar), `changed` (the pair is
  unambiguous but the model, the locus type or its completeness changed) or
  `partial` (one side matches only part of the other: Split, Merged).
"""
from __future__ import annotations

import csv
import gzip
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import yaml

from whale import species
from whale.checksums import md5_file
from whale.reference import (
    ReferenceError,
    _http_download,
    _http_get_text,
    accession_dir_url,
    find_assembly_folder,
    gene_info_path,
    parse_md5_listing,
    read_gene_info,
)

MAP_DIR = Path("data/reference/gene_map")
COLUMNS = ["lead_gene_id", "check_gene_id", "relationship", "support", "ncbi_category",
           "lead_biotype", "check_biotype", "same_gene_id"]
HIGH = {"Identical", "Similar"}
PARTIAL = {"Split", "Merged"}
# NCBI's categories for a gene with no partner on the other side.
UNPAIRED = {"Current-novel", "Current-other", "Current-unmapped", "Previous-novel", "Previous-other",
            "Previous-unmapped"}
RELATIONSHIPS = ["one_to_one", "one_to_many", "many_to_one", "many_to_many", "lead_only", "check_only"]


class GeneMapError(RuntimeError):
    """The comparison file is missing, damaged, or not a comparison of these two annotations."""


def map_paths(repo: Path, lead: str | None = None, check: str | None = None) -> tuple[Path, Path]:
    lead = lead or species.lead_assembly(repo)
    check = check or species.check_assemblies(repo)[0]
    stem = Path(repo) / MAP_DIR / f"{lead}__{check}"
    return stem.with_name(stem.name + ".tsv.gz"), stem.with_name(stem.name + ".yaml")


def comparison_source(check: str, get_text=_http_get_text) -> dict:
    """URL and NCBI MD5 of the check assembly's compare_prev file, read from NCBI's listings."""
    parent = accession_dir_url(check)
    folder = find_assembly_folder(get_text(parent), check)
    base = f"{parent}{folder}/"
    name = f"Annotation_comparison/{folder}_compare_prev.txt.gz"
    md5s = parse_md5_listing(get_text(f"{base}md5checksums.txt"))
    if name not in md5s:
        raise GeneMapError(f"{name} is not listed in {base}md5checksums.txt: NCBI publishes it only for a "
                           "re-annotation of a species it had annotated before.")
    return {"url": f"{base}{name}", "ncbi_md5": md5s[name], "file": name.rsplit("/", 1)[1]}


def fetch_comparison(check: str, dest: Path, get_text=_http_get_text, download=_http_download) -> dict:
    src = comparison_source(check, get_text)
    path = Path(dest) / src["file"]
    path.parent.mkdir(parents=True, exist_ok=True)
    if not (path.exists() and md5_file(path) == src["ncbi_md5"]):
        download(src["url"], path)
    got = md5_file(path)
    if got != src["ncbi_md5"]:
        path.unlink(missing_ok=True)
        raise GeneMapError(f"{src['file']}: MD5 {got} does not match NCBI's {src['ncbi_md5']}; deleted, re-run")
    return {**src, "path": path}


def read_comparison(path: Path) -> list[dict]:
    """One dict per distinct (category, current gene, previous gene): the file has a line per transcript."""
    seen, out = set(), []
    with gzip.open(path, "rt") as fh:
        header = fh.readline()
        if not header.startswith("#gene category\tcurrent GeneID"):
            raise GeneMapError(f"{path} does not look like an NCBI compare_prev table")
        for f in csv.reader(fh, delimiter="\t"):
            key = (f[0], f[1], f[7])
            if key in seen:
                continue
            seen.add(key)
            out.append({"category": f[0], "current": None if f[1] == "NA" else f[1], "current_biotype": f[2],
                        "current_chrom": f[4], "previous": None if f[7] == "NA" else f[7],
                        "previous_biotype": f[8], "previous_chrom": f[10]})
    return out


def _support(category: str) -> str:
    return "high" if category in HIGH else "partial" if category in PARTIAL else "changed"


def build(comparison: list[dict], lead_info: dict[str, dict], check_info: dict[str, dict]) -> tuple[list[dict], dict]:
    """(map rows, counts). The comparison's current side must be the check annotation and its
    previous side the lead annotation, or this raises."""
    cur_ids = {r["current"] for r in comparison if r["current"]}
    prev_ids = {r["previous"] for r in comparison if r["previous"]}
    for side, ids, info, name in (("current", cur_ids, check_info, "check"), ("previous", prev_ids, lead_info, "lead")):
        unknown = ids - set(info)
        if not ids or len(unknown) > 0.01 * len(ids):
            raise GeneMapError(f"{len(unknown)} of {len(ids)} {side} GeneIDs are not in the {name} assembly's gene "
                               "table: this is not a comparison of these two annotations.")
    lead_chroms = {g["chrom"] for g in lead_info.values()}
    check_chroms = {g["chrom"] for g in check_info.values()}
    stray = ({r["previous_chrom"] for r in comparison if r["previous"]} - lead_chroms) | \
            ({r["current_chrom"] for r in comparison if r["current"]} - check_chroms)
    if stray:
        raise GeneMapError(f"the comparison names sequences that are in neither gene table: {sorted(stray)[:5]}")

    pairs = [r for r in comparison if r["current"] and r["previous"]
             and r["current"] in check_info and r["previous"] in lead_info]
    partners_of_check: dict[str, set[str]] = defaultdict(set)
    partners_of_lead: dict[str, set[str]] = defaultdict(set)
    for r in pairs:
        partners_of_check[r["current"]].add(r["previous"])
        partners_of_lead[r["previous"]].add(r["current"])

    rows = []
    for r in pairs:
        n_lead, n_check = len(partners_of_check[r["current"]]), len(partners_of_lead[r["previous"]])
        rel = ("one_to_one" if n_lead == 1 and n_check == 1 else "one_to_many" if n_lead == 1
               else "many_to_one" if n_check == 1 else "many_to_many")
        rows.append({"lead_gene_id": r["previous"], "check_gene_id": r["current"], "relationship": rel,
                     "support": _support(r["category"]), "ncbi_category": r["category"],
                     "lead_biotype": lead_info[r["previous"]]["biotype"],
                     "check_biotype": check_info[r["current"]]["biotype"],
                     "same_gene_id": "true" if r["previous"] == r["current"] else "false"})
    why = {}
    for r in comparison:
        if r["category"] in UNPAIRED:
            why[("check", r["current"]) if r["current"] else ("lead", r["previous"])] = r["category"]
    for gene in sorted(set(lead_info) - set(partners_of_lead), key=int):
        rows.append({"lead_gene_id": gene, "check_gene_id": "", "relationship": "lead_only", "support": "",
                     "ncbi_category": why.get(("lead", gene), "not in comparison"),
                     "lead_biotype": lead_info[gene]["biotype"], "check_biotype": "", "same_gene_id": ""})
    for gene in sorted(set(check_info) - set(partners_of_check), key=int):
        rows.append({"lead_gene_id": "", "check_gene_id": gene, "relationship": "check_only", "support": "",
                     "ncbi_category": why.get(("check", gene), "not in comparison"),
                     "lead_biotype": "", "check_biotype": check_info[gene]["biotype"], "same_gene_id": ""})
    rows.sort(key=lambda r: (RELATIONSHIPS.index(r["relationship"]), int(r["lead_gene_id"] or 0),
                             int(r["check_gene_id"] or 0)))

    one = [r for r in rows if r["relationship"] == "one_to_one"]
    coding = [r for r in one if r["lead_biotype"] == r["check_biotype"] == "protein_coding"]
    shared = set(lead_info) & set(check_info)
    paired_same = {r["lead_gene_id"] for r in one if r["same_gene_id"] == "true"}
    counts = {
        "lead_genes": len(lead_info),
        "check_genes": len(check_info),
        "one_to_one": len(one),
        "one_to_one_pct_of_lead": round(100 * len(one) / len(lead_info), 1),
        "one_to_one_pct_of_check": round(100 * len(one) / len(check_info), 1),
        "one_to_one_by_support": dict(Counter(r["support"] for r in one).most_common()),
        "one_to_one_protein_coding_both": len(coding),
        "one_to_one_protein_coding_high_support": sum(r["support"] == "high" for r in coding),
        "one_to_one_with_same_gene_id": len(paired_same),
        "one_to_one_with_different_gene_id": len(one) - len(paired_same),
        "gene_ids_in_both_annotations": len(shared),
        "gene_ids_in_both_but_not_paired_one_to_one": len(shared - paired_same),
        "relationships": {k: sum(r["relationship"] == k for r in rows) for k in RELATIONSHIPS},
        "lead_genes_by_relationship": {k: len({r["lead_gene_id"] for r in rows if r["relationship"] == k and r["lead_gene_id"]})
                                       for k in RELATIONSHIPS if k != "check_only"},
        "check_genes_by_relationship": {k: len({r["check_gene_id"] for r in rows if r["relationship"] == k and r["check_gene_id"]})
                                        for k in RELATIONSHIPS if k != "lead_only"},
        "ncbi_categories_one_to_one": dict(Counter(r["ncbi_category"] for r in one).most_common()),
        "unpaired_lead_genes_by_reason": dict(Counter(r["ncbi_category"] for r in rows if r["relationship"] == "lead_only").most_common()),
        "unpaired_check_genes_by_reason": dict(Counter(r["ncbi_category"] for r in rows if r["relationship"] == "check_only").most_common()),
    }
    return rows, counts


def write(repo: Path, rows: list[dict], counts: dict, source: dict, *, today: str | None = None) -> tuple[Path, Path]:
    repo = Path(repo)
    lead, check = species.lead_assembly(repo), species.check_assemblies(repo)[0]
    table, summary = map_paths(repo, lead, check)
    table.parent.mkdir(parents=True, exist_ok=True)
    # No mtime or name in the gzip header: the same input gives the same bytes.
    with open(table, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
        gz.write(("\t".join(COLUMNS) + "\n").encode())
        for r in rows:
            gz.write(("\t".join(r[c] for c in COLUMNS) + "\n").encode())
    doc = {
        "lead_assembly": lead,
        "check_assembly": check,
        "built_on": today or date.today().isoformat(),
        "source": {"what": "NCBI Eukaryotic Genome Annotation Pipeline, comparison of the check assembly's "
                           "annotation (current) with the lead assembly's (previous)",
                   "url": source.get("url"), "md5_ncbi": source.get("ncbi_md5")},
        "use": "Compare results between assemblies only for relationship == one_to_one, and say which "
               "`support` levels were used. Never pair genes by GeneID alone.",
        "counts": counts,
    }
    summary.write_text("# Written by `whale build-gene-map`; do not edit.\n" + yaml.safe_dump(doc, sort_keys=False))
    return table, summary


def build_gene_map(repo: Path, *, source_file: Path | None = None, cache: Path | None = None,
                   get_text=_http_get_text, download=_http_download, today: str | None = None) -> dict:
    """Fetch (or read) NCBI's comparison, build the map and write it. Returns the counts."""
    repo = Path(repo)
    checks = species.check_assemblies(repo)
    if len(checks) != 1:
        raise GeneMapError(f"the gene map is between the lead assembly and one check assembly; found {checks}")
    lead, check = species.lead_assembly(repo), checks[0]
    for acc in (lead, check):
        if not gene_info_path(repo, acc).exists():
            raise GeneMapError(f"{gene_info_path(repo, acc)} is missing: run `whale build-gene-info --assembly {acc}`")
    if source_file:
        source = {"url": None, "ncbi_md5": None, "path": Path(source_file)}
    else:
        try:
            source = fetch_comparison(check, cache or (repo / "data" / "reference" / check), get_text, download)
        except ReferenceError as exc:
            raise GeneMapError(str(exc)) from None
    rows, counts = build(read_comparison(source["path"]), read_gene_info(gene_info_path(repo, lead)),
                         read_gene_info(gene_info_path(repo, check)))
    table, summary = write(repo, rows, counts, source, today=today)
    return {"table": table, "summary": summary, "counts": counts}


def load(repo: Path) -> list[dict]:
    table, _ = map_paths(Path(repo))
    if not table.exists():
        raise GeneMapError(f"{table} is missing: run `whale build-gene-map`")
    with gzip.open(table, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def one_to_one(repo: Path, support: tuple[str, ...] = ("high",)) -> dict[str, str]:
    """lead GeneID -> check GeneID for the one-to-one pairs at the given support levels."""
    return {r["lead_gene_id"]: r["check_gene_id"] for r in load(repo)
            if r["relationship"] == "one_to_one" and r["support"] in support}
