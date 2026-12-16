"""The second-assembly check for differential results and the methylation-expression
relationships (PLAN.md §7, phase 8). `assembly_check.py` does the same for methylation level.

For one study, compares what the lead and the check assembly each give, from committed
results (`whale differential`, `whale rnaseq-differential`) and `regulation.build` on each.
A study without RNA-seq is compared on its differential methylation alone.
It writes into data/studies/<ID>/assembly_check/:

* regulation.yaml            each relationship on both assemblies: over all genes of each, and
                             over the one-to-one genes measured on both; and whether it holds
* differential.genes.tsv.gz  one row per gene and test that is significant on the lead assembly,
                             with its outcome on the check assembly

A relationship ``holds`` when both assemblies give the same verdict.

A significant lead gene (FDR < 0.05) gets one outcome:

* ``holds``               its one-to-one partner is significant too, in the same direction;
* ``assembly_dependent``  its partner was tested and is not. ``same_direction`` says whether the
                          sign agrees: a gene just past the cut on one assembly often falls just
                          short on the other, so this is not proof of disagreement;
* ``not_comparable``      no one-to-one partner, or the partner was not tested (``reason``).

Genes are paired only through NCBI's gene map, never by GeneID. The two assemblies' results
are compared, never combined.
"""
from __future__ import annotations

import csv
import gzip
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
import yaml

from whale import species
from whale.assembly_check import OUT_DIR, _write, read_map
from whale.regulation import MIN_EFFECT, partial_spearman, spearman

ALPHA = 0.05
REGIONS = ("gene_body", "promoter")
COLUMNS = ["measure", "test", "lead_gene_id", "check_gene_id", "support", "effect_lead", "effect_check",
           "fdr_lead", "fdr_check", "same_direction", "outcome", "reason"]


def _num(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def read_tests(d: Path) -> dict[tuple[str, str], dict[str, tuple[float, float]]]:
    """Every fitted test of one study on one assembly:
    {(measure, test): {gene_id: (effect, FDR)}}, for genes with an FDR.

    Methylation (DSS) effects are differences in points, expression (DESeq2) effects log2 fold changes."""
    out: dict[tuple[str, str], dict[str, tuple[float, float]]] = {}
    for region in REGIONS:
        for path in sorted((d / "differential").glob(f"*.{region}.tsv.gz")):
            job = path.name[: -len(f".{region}.tsv.gz")]
            with gzip.open(path, "rt") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            for col in (c for c in (rows[0] if rows else {}) if c.startswith("fdr_")):
                coef = col[len("fdr_"):]
                # an interaction has no difference in points (column absent or empty): use the statistic
                eff = f"diff_{coef}"
                if not any(np.isfinite(_num(r.get(eff))) for r in rows):
                    eff = f"stat_{coef}"
                out[(f"methylation {region}", f"{job} {coef}")] = {
                    r["gene_id"]: (_num(r[eff]), _num(r[col])) for r in rows if np.isfinite(_num(r[col]))}
    for path in sorted((d / "rnaseq" / "differential").glob("*.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            out[("expression", path.name[: -len(".tsv.gz")])] = {
                r["gene_id"]: (_num(r["log2fc"]), _num(r["fdr"])) for r in csv.DictReader(fh, delimiter="\t")
                if np.isfinite(_num(r["fdr"]))}
    return out


def compare_test(lead: dict, check: dict, gene_map: dict[str, dict]) -> tuple[list[dict], dict]:
    """Outcome per significant lead gene, and the counts for one test."""
    rows = []
    for gene, (eff, fdr) in lead.items():
        if fdr >= ALPHA:
            continue
        m = gene_map.get(gene)
        row = {"lead_gene_id": gene, "effect_lead": eff, "fdr_lead": fdr, "outcome": "not_comparable"}
        if m is None or m["relationship"] != "one_to_one":
            rows.append({**row, "reason": f"not one to one ({m['relationship'] if m else 'not in map'})"})
            continue
        row.update(check_gene_id=m["check_gene_id"], support=m["support"])
        if m["check_gene_id"] not in check:
            rows.append({**row, "reason": "partner not tested"})
            continue
        e2, f2 = check[m["check_gene_id"]]
        same = bool(eff * e2 > 0)
        rows.append({**row, "effect_check": e2, "fdr_check": f2, "same_direction": same, "reason": "",
                     "outcome": "holds" if same and f2 < ALPHA else "assembly_dependent"})
    n = Counter(r["outcome"] for r in rows)
    shared = [(lead[g][0], check[m["check_gene_id"]][0]) for g, m in gene_map.items()
              if m["relationship"] == "one_to_one" and g in lead and m["check_gene_id"] in check]
    rho = spearman(*np.array(shared, dtype=float).T) if len(shared) > 2 else None
    return rows, {
        "significant_lead": len(rows), "significant_check": sum(f < ALPHA for _, f in check.values()),
        "outcomes": {k: n.get(k, 0) for k in ("holds", "assembly_dependent", "not_comparable")},
        "same_direction": sum(bool(r.get("same_direction")) for r in rows),
        "genes_tested_on_both": len(shared), "effect_rho": None if rho is None else round(rho, 3)}


def _measures(rows: list[dict], genes: list[str]) -> dict[str, dict]:
    """The relationships over the named genes, from regulation.build's per-gene rows."""
    by = {r["gene_id"]: r for r in rows}

    def col(k):
        return np.array([_num(by[g].get(k)) for g in genes], dtype=float)

    meth, expr = col("all.gene_body"), col("all.expr")
    return {"meth": meth, "expr": expr, "noise": col("all.noise"), "isoforms": col("all.isoform_entropy"),
            "k": col("isoforms")}


def shared_relationships(lead_rows: list[dict], check_rows: list[dict], gene_map: dict[str, dict]) -> dict:
    """Level, noise and isoform correlations on each assembly over the same one-to-one genes."""
    in_lead, in_check = {r["gene_id"] for r in lead_rows}, {r["gene_id"] for r in check_rows}
    pairs = [(g, m["check_gene_id"]) for g, m in gene_map.items()
             if m["relationship"] == "one_to_one" and g in in_lead and m["check_gene_id"] in in_check]
    if not pairs:
        return {}
    a = _measures(lead_rows, [p[0] for p in pairs])
    b = _measures(check_rows, [p[1] for p in pairs])
    out = {}
    for name, y, covs in (("level", "expr", []), ("noise", "noise", ["expr"]), ("isoforms", "isoforms", ["expr", "k"])):
        ok = np.ones(len(pairs), dtype=bool)
        for side in (a, b):
            for k in ("meth", y, *covs):
                ok &= np.isfinite(side[k])
        if ok.sum() < 30:
            continue
        vals = []
        for side in (a, b):
            r = (partial_spearman(side["meth"][ok], side[y][ok], [side[c][ok] for c in covs])[0] if covs
                 else spearman(side["meth"][ok], side[y][ok]))
            vals.append(None if r is None else round(r, 3))
        out[name] = {"genes": int(ok.sum()), "lead": vals[0], "check": vals[1]}
    return out


def _level_verdict(rho: float | None) -> str | None:
    if rho is None:
        return None
    return "negligible" if abs(rho) < MIN_EFFECT else "positive" if rho > 0 else "negative"


def relationships(lead: dict, check: dict, shared: dict) -> list[dict]:
    """One row per relationship, from each assembly's regulation study entry."""
    out = []

    def add(name, key, a, b):
        if a is None and b is None:
            return
        a, b = a or {}, b or {}
        comparable = a.get("verdict") is not None and b.get("verdict") is not None
        out.append({"relationship": name, "lead": a, "check": b,
                    **({"shared_genes": shared[key]} if key in shared else {}),
                    "outcome": "not_comparable" if not comparable else
                    "holds" if a["verdict"] == b["verdict"] else "assembly_dependent"})

    def level(s):
        g = s["pooled"]["gene_body"]
        return {"genes": g["genes"], "rho": g["rho"], "verdict": _level_verdict(g["rho"])}

    def opp(s, k):
        t = (s["pooled"].get("opportunity") or {}).get(k)
        return {"genes": t["genes"], "partial_rho": t["partial_rho"], "verdict": t["verdict"]} if t else None

    add("expression level", "level", level(lead), level(check))
    add("expression noise", "noise", opp(lead, "noise"), opp(check, "noise"))
    add("isoform diversity", "isoforms", opp(lead, "isoforms"), opp(check, "isoforms"))

    def contrasts(s):
        return {c["contrast_id"]: c for c in (s.get("change") or {}).get("contrasts") or []}

    def plastic(c):
        p = c.get("plasticity") or {}
        perm = p.get("permutation") or {}
        return {"genes": p.get("genes"), "partial_rho": p.get("partial_rho"), "shuffle_p": perm.get("p"),
                "verdict": p.get("verdict")} if p else None

    def co(c):
        t = (c.get("cochange") or {}).get("gene_body")
        return {"genes": t["genes"], "dm": t["dm"], "de": t["de"], "both": t["table"][0][0],
                "verdict": t["verdict"]} if t and "table" in t else None

    ca, cb = contrasts(lead), contrasts(check)
    for cid in ca:
        add(f"plasticity, {cid}", "", plastic(ca[cid]), plastic(cb.get(cid, {})))
        add(f"co-change, {cid}", "", co(ca[cid]), co(cb.get(cid, {})))
    return out


def differential_studies(repo: Path) -> list[str]:
    """Studies with committed differential methylation on the lead and on the check assembly."""
    base = Path(repo) / "data" / "studies"
    sides = [species.lead_assembly(repo), species.check_assemblies(repo)[0]]
    return sorted(d.name for d in base.iterdir()
                  if all(any((d / acc / "differential").glob("*.tsv.gz")) for acc in sides))


def check_study(repo: Path, study_id: str, lead: tuple[dict, list[dict]] | None = None,
                check: tuple[dict, list[dict]] | None = None, *, write: bool = True) -> dict:
    """lead and check: that study's (entry, per-gene rows) from regulation.build on each assembly.
    Leave both out for a study without RNA-seq; its `relationships` are then empty."""
    repo = Path(repo)
    lead_asm, check_asm = species.lead_assembly(repo), species.check_assemblies(repo)[0]
    base = repo / "data" / "studies" / study_id
    gene_map = {m["lead_gene_id"]: m for m in read_map(repo) if m["lead_gene_id"]}
    a, b = read_tests(base / lead_asm), read_tests(base / check_asm)
    rows, tests = [], []
    for key in a:
        if key not in b:
            tests.append({"measure": key[0], "test": key[1], "skipped": f"not run on {check_asm}"})
            continue
        r, counts = compare_test(a[key], b[key], gene_map)
        rows += [{"measure": key[0], "test": key[1], **x} for x in r]
        tests.append({"measure": key[0], "test": key[1], **counts})
    summary = {
        "study_id": study_id, "generated_on": date.today().isoformat(),
        "lead_assembly": lead_asm, "check_assembly": check_asm,
        "rules": {"fdr": ALPHA, "pairs": "one_to_one in the gene map only; never by GeneID",
                  "relationship_holds": "same verdict on both assemblies"},
        "relationships": relationships(lead[0], check[0], shared_relationships(lead[1], check[1], gene_map))
        if lead and check else [],
        "differential": tests,
    }
    if write:
        out = base / OUT_DIR
        out.mkdir(exist_ok=True)
        _write(out / "differential.genes.tsv.gz", COLUMNS, rows)
        with open(out / "regulation.yaml", "w") as fh:
            fh.write("# Written by `whale regulation-check` (src/whale/regulation_check.py); do not edit.\n")
            yaml.safe_dump(summary, fh, sort_keys=False)
    return summary
