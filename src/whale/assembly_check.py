"""The second-assembly check for methylation level (PLAN.md §4.1 and §7, phase 8).

Every study is run on the lead assembly and again on the check assembly. This
module compares the two runs of one study, reading only committed tables:

* data/studies/<ID>/<ASM>/qc_summary.tsv               per library, both assemblies
* data/studies/<ID>/<ASM>/genes/{region}.{meth,calls,cpgs}.tsv.gz
* data/reference/gene_map/<LEAD>__<CHECK>.tsv.gz       NCBI's pairing of the two annotations

It writes data/studies/<ID>/assembly_check/:

* libraries.tsv          mapping, CpGs at >=5x, global CpG methylation and the QC
                         verdict on each assembly, side by side
* {region}.genes.tsv.gz  one row per lead-assembly gene: its methylation on each
                         assembly and its outcome
* summary.yaml           counts and agreement statistics

Each lead-assembly gene gets one outcome, as phase 8 asks:

* ``holds``               a one-to-one partner exists, both are covered, and their
                          methylation differs by at most TOLERANCE_PP points;
* ``assembly_dependent``  as above but the difference is larger;
* ``not_comparable``      no one-to-one partner in the map, or too little coverage on
                          either assembly (``reason`` says which).

A gene's methylation on one assembly is its methylated calls over its total calls,
summed over the libraries that pass QC on both assemblies and have at least
MIN_CPGS covered CpGs in the gene on both. Coverage is enough when at least half of
those libraries (and at least two) qualify. Comparing only libraries that count on
both sides keeps a library lost on one assembly from looking like a gene effect.

Genes are paired only through the map, never by GeneID, and differential results
and the Goal 2 relationships are not compared here.
"""
from __future__ import annotations

import csv
import gzip
import io
import math
import statistics
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
import yaml

from whale import species
from whale.gene_map import map_paths

REGIONS = ["gene_body", "promoter"]
MIN_CPGS = 5            # covered CpGs in the gene, per library, on both assemblies
MIN_LIBRARY_SHARE = 0.5  # of the libraries passing QC on both assemblies
MIN_LIBRARIES = 2
TOLERANCE_PP = 10.0     # largest difference in methylation (percentage points) that still holds
OUT_DIR = "assembly_check"
LIB_COLUMNS = ["sample_id", "condition",
               "mapping_pct_lead", "mapping_pct_check", "mapping_pct_diff",
               "cpgs_5x_lead", "cpgs_5x_check", "cpgs_5x_ratio",
               "cpg_meth_pct_lead", "cpg_meth_pct_check", "cpg_meth_pct_diff",
               "qc_pass_lead", "qc_pass_check", "gene_r"]
GENE_COLUMNS = ["lead_gene_id", "check_gene_id", "support", "relationship", "libraries",
                "meth_pct_lead", "meth_pct_check", "diff_pp", "outcome", "reason"]


class AssemblyCheckError(Exception):
    pass


def _read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _float(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _bool(v) -> bool:
    return str(v).strip().lower() == "true"


def _matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    """genes x libraries table → (library ids, {gene_id: values})."""
    with gzip.open(path, "rt") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = {r[0]: [float(x) if x not in ("", "NA") else math.nan for x in r[1:]] for r in reader}
    return header[1:], rows


def _region_arrays(study_dir: Path, region: str, samples: list[str]) -> dict[str, dict[str, np.ndarray]]:
    """{metric: {gene_id: values for `samples`, in that order}} for meth, calls and cpgs."""
    out = {}
    for metric in ("meth", "calls", "cpgs"):
        cols, rows = _matrix(study_dir / "genes" / f"{region}.{metric}.tsv.gz")
        idx = [cols.index(s) for s in samples]
        out[metric] = {g: np.asarray(v)[idx] for g, v in rows.items()}
    return out


def read_map(repo: Path) -> list[dict]:
    table, _ = map_paths(repo)
    if not table.exists():
        raise AssemblyCheckError(f"no gene map at {table}; run `whale build-gene-map`")
    with gzip.open(table, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compare_libraries(lead_qc: list[dict], check_qc: list[dict]) -> list[dict]:
    check = {r["sample_id"]: r for r in check_qc}
    out = []
    for r in lead_qc:
        c = check.get(r["sample_id"])
        if c is None:
            continue
        row = {"sample_id": r["sample_id"], "condition": r.get("condition", "")}
        for col, kind in (("mapping_pct", "diff"), ("cpgs_5x", "ratio"), ("cpg_meth_pct", "diff")):
            a, b = _float(r.get(col)), _float(c.get(col))
            row[f"{col}_lead"], row[f"{col}_check"] = a, b
            if a is None or b is None:
                row[f"{col}_{kind}"] = None
            elif kind == "diff":
                row[f"{col}_diff"] = round(b - a, 3)
            else:
                row[f"{col}_ratio"] = round(b / a, 3) if a else None
        row["qc_pass_lead"], row["qc_pass_check"] = _bool(r.get("qc_pass")), _bool(c.get("qc_pass"))
        row["gene_r"] = None
        out.append(row)
    return out


def compare_genes(lead: dict, check: dict, gene_map: list[dict], n_libraries: int) -> tuple[list[dict], dict]:
    """One row per lead gene, and the per-library correlations of gene methylation.

    `lead` and `check` are _region_arrays() results over the same libraries, in the same order."""
    need = max(MIN_LIBRARIES, math.ceil(MIN_LIBRARY_SHARE * n_libraries))
    pairs = {m["lead_gene_id"]: m for m in gene_map if m["lead_gene_id"]}
    rows, per_lib = [], [[] for _ in range(n_libraries)]
    for gene in lead["meth"]:
        m = pairs.get(gene)
        row = {"lead_gene_id": gene, "check_gene_id": "", "support": "", "relationship": "",
               "libraries": 0, "meth_pct_lead": None, "meth_pct_check": None, "diff_pp": None}
        if m is not None:
            row["relationship"] = m["relationship"]
        if m is None or m["relationship"] != "one_to_one":
            rows.append({**row, "outcome": "not_comparable",
                         "reason": f"not one to one ({m['relationship'] if m else 'not in map'})"})
            continue
        cg = m["check_gene_id"]
        row["check_gene_id"], row["support"] = cg, m["support"]
        if cg not in check["meth"]:
            rows.append({**row, "outcome": "not_comparable", "reason": "partner not in check gene table"})
            continue
        ok = ((lead["cpgs"][gene] >= MIN_CPGS) & (check["cpgs"][cg] >= MIN_CPGS)
              & (lead["calls"][gene] > 0) & (check["calls"][cg] > 0))
        row["libraries"] = int(ok.sum())
        if ok.sum() < need:
            rows.append({**row, "outcome": "not_comparable", "reason": f"covered in {int(ok.sum())} of {need} libraries needed"})
            continue
        a = float(100 * lead["meth"][gene][ok].sum() / lead["calls"][gene][ok].sum())
        b = float(100 * check["meth"][cg][ok].sum() / check["calls"][cg][ok].sum())
        d = b - a
        row.update(meth_pct_lead=round(a, 3), meth_pct_check=round(b, 3), diff_pp=round(d, 3))
        row["outcome"], row["reason"] = ("holds", "") if abs(d) <= TOLERANCE_PP else ("assembly_dependent", "")
        lp = 100 * lead["meth"][gene] / np.where(lead["calls"][gene] > 0, lead["calls"][gene], np.nan)
        cp = 100 * check["meth"][cg] / np.where(check["calls"][cg] > 0, check["calls"][cg], np.nan)
        for i in np.flatnonzero(ok):
            per_lib[i].append((lp[i], cp[i]))
        rows.append(row)
    return rows, per_lib


def _pearson(x, y) -> float | None:
    if len(x) < 3:
        return None
    r = np.corrcoef(np.asarray(x, float), np.asarray(y, float))[0, 1]
    return None if np.isnan(r) else round(float(r), 4)


def _spearman(x, y) -> float | None:
    if len(x) < 3:
        return None
    rank = lambda v: np.argsort(np.argsort(np.asarray(v, float))).astype(float)  # noqa: E731 (ties are rare in pooled %)
    return _pearson(rank(x), rank(y))


def _stats(values) -> dict | None:
    values = [v for v in values if v is not None]
    if not values:
        return None
    return {"n": len(values), "median": round(statistics.median(values), 3),
            "min": round(min(values), 3), "max": round(max(values), 3)}


def check_study(repo: Path, study_id: str, *, write: bool = True) -> dict:
    repo = Path(repo)
    lead_asm, check_asm = species.lead_assembly(repo), species.check_assemblies(repo)[0]
    base = repo / "data" / "studies" / study_id
    lead_dir, check_dir = base / lead_asm, base / check_asm
    for d in (lead_dir, check_dir):
        if not (d / "qc_summary.tsv").exists():
            raise AssemblyCheckError(f"{study_id}: no results on {d.name}")
    lead_summary = yaml.safe_load((lead_dir / "study_summary.yaml").read_text())
    check_summary = yaml.safe_load((check_dir / "study_summary.yaml").read_text())
    libs = compare_libraries(_read_tsv(lead_dir / "qc_summary.tsv"), _read_tsv(check_dir / "qc_summary.tsv"))
    both = [r["sample_id"] for r in libs if r["qc_pass_lead"] and r["qc_pass_check"]]
    gene_map = read_map(repo)

    summary = {
        "study_id": study_id,
        "generated_on": date.today().isoformat(),
        "lead_assembly": lead_asm,
        "check_assembly": check_asm,
        "chemistry": lead_summary.get("chemistry"),
        "runs": {"lead": lead_summary.get("nextflow_run"), "check": check_summary.get("nextflow_run")},
        "rules": {"min_cpgs_per_gene_per_library": MIN_CPGS,
                  "min_libraries": f"max({MIN_LIBRARIES}, {MIN_LIBRARY_SHARE:g} x libraries passing QC on both)",
                  "tolerance_pp": TOLERANCE_PP,
                  "pairs": "one_to_one in the gene map only; never by GeneID"},
        "libraries": {
            "compared": len(libs),
            "pass_lead": sum(r["qc_pass_lead"] for r in libs),
            "pass_check": sum(r["qc_pass_check"] for r in libs),
            "pass_both": len(both),
            "pass_lead_only": [r["sample_id"] for r in libs if r["qc_pass_lead"] and not r["qc_pass_check"]],
            "pass_check_only": [r["sample_id"] for r in libs if r["qc_pass_check"] and not r["qc_pass_lead"]],
            "mapping_pct_diff": _stats([r["mapping_pct_diff"] for r in libs]),
            "cpgs_5x_ratio": _stats([r["cpgs_5x_ratio"] for r in libs]),
            "cpg_meth_pct_diff": _stats([r["cpg_meth_pct_diff"] for r in libs]),
        },
        "regions": {},
    }
    gene_rows = {}
    for region in REGIONS:
        if len(both) < MIN_LIBRARIES:
            summary["regions"][region] = {"skipped": f"only {len(both)} libraries pass QC on both assemblies"}
            continue
        lead = _region_arrays(lead_dir, region, both)
        check = _region_arrays(check_dir, region, both)
        rows, per_lib = compare_genes(lead, check, gene_map, len(both))
        gene_rows[region] = rows
        if region == "gene_body":
            r_by_lib = {s: _pearson([p[0] for p in pl], [p[1] for p in pl]) for s, pl in zip(both, per_lib, strict=True)}
            for r in libs:
                r["gene_r"] = r_by_lib.get(r["sample_id"])
        compared = [r for r in rows if r["outcome"] != "not_comparable"]
        a = [r["meth_pct_lead"] for r in compared]
        b = [r["meth_pct_check"] for r in compared]
        outcomes = Counter(r["outcome"] for r in rows)
        reasons = Counter(r["reason"].split(" (")[0] if r["reason"].startswith("not one") else
                          ("low coverage" if r["reason"].startswith("covered") else r["reason"])
                          for r in rows if r["outcome"] == "not_comparable")
        by_support = {}
        for s in ("high", "changed", "partial"):
            sub = [r for r in compared if r["support"] == s]
            if sub:
                by_support[s] = {"compared": len(sub),
                                 "holds": sum(r["outcome"] == "holds" for r in sub),
                                 "holds_pct": round(100 * sum(r["outcome"] == "holds" for r in sub) / len(sub), 1)}
        summary["regions"][region] = {
            "lead_genes": len(rows),
            "outcomes": {k: outcomes.get(k, 0) for k in ("holds", "assembly_dependent", "not_comparable")},
            "holds_pct_of_compared": round(100 * outcomes["holds"] / len(compared), 1) if compared else None,
            "not_comparable_reasons": dict(reasons.most_common()),
            "pearson_r": _pearson(a, b),
            "spearman_rho": _spearman(a, b),
            "abs_diff_pp": _stats([abs(r["diff_pp"]) for r in compared]),
            "by_support": by_support,
        }
    summary["libraries"]["gene_r"] = _stats([r["gene_r"] for r in libs])

    if write:
        out = base / OUT_DIR
        out.mkdir(exist_ok=True)
        _write(out / "libraries.tsv", LIB_COLUMNS, libs)
        for region, rows in gene_rows.items():
            _write(out / f"{region}.genes.tsv.gz", GENE_COLUMNS, rows)
        with open(out / "summary.yaml", "w") as fh:
            fh.write("# Written by `whale assembly-check` (src/whale/assembly_check.py); do not edit.\n")
            yaml.safe_dump(summary, fh, sort_keys=False)
    return summary


def _write(path: Path, columns: list[str], rows: list[dict]) -> None:


    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=columns, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: ("" if r.get(k) is None else str(r[k]).lower() if isinstance(r.get(k), bool) else r[k])
                    for k in columns})
    data = buf.getvalue().encode()
    if path.suffix == ".gz":
        data = gzip.compress(data, mtime=0)  # byte-identical on re-run
    path.write_bytes(data)


def studies_with_both(repo: Path) -> list[str]:
    lead, check = species.lead_assembly(repo), species.check_assemblies(repo)[0]
    base = Path(repo) / "data" / "studies"
    return sorted(d.name for d in base.iterdir()
                  if (d / lead / "qc_summary.tsv").exists() and (d / check / "qc_summary.tsv").exists())
