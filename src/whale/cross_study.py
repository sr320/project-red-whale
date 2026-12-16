"""Cross-study views on the lead assembly (PLAN.md §7, phase 7): how far the chemistries
agree gene by gene, and what the paper replication reports say taken together.

**Chemistry.** Every study with masked gene tables, MBD-BS included, is compared with the
whole-genome (WGBS or EM-seq) study and with every other study. A study's value for a gene
is the mean over its samples with GENE_MIN_CPGS covered CpGs, kept when at least half of
its samples have them (as in atlas.concordance). Values are compared, never pooled.

Each study comes from one lab and mostly one tissue, so chemistry cannot be separated from
them. `ceiling` says how much of a shortfall is noise: the rho two studies would reach if they
measured the same values, given how well random halves of each one's samples agree. It covers
noise between a study's samples only, not a bias that all of them share, such as which CpGs a
method reaches.

**Replication.** A tally of data/studies/*/<lead>/replication.json. A verdict compares a paper's
claim with our gene-level result, so `not_replicated` is not a finding that the paper is wrong.
"""
from __future__ import annotations

import gzip
import io
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from whale import species
from whale.atlas import (
    CLASSES,
    DENSITY_BINS,
    LOW,
    WHOLE_GENOME,
    _pct,
    _r,
    _study_means,
    pool,
    spearman,
    units,
)
from whale.dashboard import GENE_MIN_CPGS, _git, summaries_on_main
from whale.enrichment import chemistry_tier
from whale.registry import load_studies
from whale.replication import VERDICTS

BINS = ((0, 2), (2, 10), (10, 25), (25, 50), (50, 75), (75, 100))   # % in the whole-genome study
MIN_BIN = 20            # genes a bin needs for its quartiles
MIN_PAIR = 50           # genes two studies must share for a rho
SPLITS, SEED = 20, 20261216
MBD = "enriched_base_resolution"

KINDS = {  # in page order
    "global_level": "Overall methylation level",
    "region_contrast": "Gene bodies against promoters",
    "methylated_fraction": "Share of genes or CpGs methylated",
    "group_difference": "Overall difference between groups",
    "clustering": "Samples separate, or not, by group",
    "dm_count": "How many loci respond",
    "dm_direction": "Direction of the responses",
    "dm_genes": "Named responsive genes",
    "not_testable": "Other claims",
}
REASONS = {"needs_cpg_level": "needs single-CpG results", "needs_other_regions": "needs regions we do not tabulate",
           "other_data": "rests on other data"}


def _frame(repo: Path, repo_url: str, now: str | None, assembly: str) -> dict:
    return {"generated_at": now or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "commit": _git(Path(repo), "rev-parse", "--short", "HEAD"), "repo_url": repo_url,
            "genome_assembly": assembly, "assembly_role": species.assembly_role(assembly, repo)}


# --------------------------------------------------------------------------- chemistry

def reliability(pct: np.ndarray, cols: list[int]) -> float | None:
    """How well a study's gene means would repeat on as many new samples of the same kind:
    mean rho between random halves of its samples, stepped up to full size (Spearman-Brown)."""
    if len(cols) < 4:
        return None
    rng, vals = np.random.default_rng(SEED), []
    for _ in range(SPLITS):
        p = rng.permutation(cols)
        r, n = spearman(_study_means(pct, list(p[: len(p) // 2])), _study_means(pct, list(p[len(p) // 2:])))
        if r is not None and n >= MIN_PAIR:
            vals.append(r)
    if not vals:
        return None
    r = float(np.mean(vals))
    return 2 * r / (1 + r) if r > 0 else None


def _rho(a: np.ndarray, b: np.ndarray) -> tuple[float | None, int]:
    r, n = spearman(a, b)
    return (r if n >= MIN_PAIR else None), n


def against_reference(ref: np.ndarray, other: np.ndarray) -> dict:
    """One study against the whole-genome study, over genes: rank agreement, level, and what it
    reads (and whether it measures the gene at all) at each level of the whole-genome study."""
    both = ~np.isnan(ref) & ~np.isnan(other)
    x, y = ref[both], other[both]
    rho, n = _rho(ref, other)
    part = np.where(ref >= LOW, ref, np.nan)
    rho_meth, n_meth = _rho(part, other)
    bins = []
    for lo, hi in BINS:
        inside = (ref >= lo) & ((ref < hi) | (hi == 100))       # NaN compares false
        v = other[inside & both]
        q = np.percentile(v, [25, 50, 75]) if len(v) >= MIN_BIN else [None] * 3
        bins.append({"lo": lo, "hi": hi, "genes": int(inside.sum()), "measured": int(len(v)),
                     "reference": _r(np.median(ref[inside]), 1) if inside.any() else None,
                     "q25": _r(q[0], 1), "median": _r(q[1], 1), "q75": _r(q[2], 1)})
    grid = np.zeros((DENSITY_BINS, DENSITY_BINS), dtype=int)
    step = 100 / DENSITY_BINS
    np.add.at(grid, (np.minimum((y // step).astype(int), DENSITY_BINS - 1),
                     np.minimum((x // step).astype(int), DENSITY_BINS - 1)), 1)
    return {"genes": n, "rho": _r(rho), "genes_methylated": n_meth, "rho_methylated": _r(rho_meth),
            "median_diff": _r(np.median(y - x), 1) if n else None,
            "mean_abs_diff": _r(np.abs(y - x).mean(), 1) if n else None, "bins": bins, "density": grid.tolist()}


def _compare(u: dict, studies: list[dict], cls: str, ref: str | None) -> tuple[dict, np.ndarray]:
    pct = _pct(*(u["matrices"][(cls, m)] for m in ("meth", "calls", "cpgs")))
    sids = [s["study_id"] for s in studies]
    cols = {sid: [j for j, m in enumerate(u["units"]) if m["study_id"] == sid] for sid in sids}
    means = np.column_stack([_study_means(pct, cols[s]) for s in sids])
    rel = {s: reliability(pct, cols[s]) for s in sids}

    def matrix(mx):
        n = len(sids)
        rho, genes = [[None] * n for _ in range(n)], [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                r, k = _rho(mx[:, i], mx[:, j]) if i != j else (None, int((~np.isnan(mx[:, i])).sum()))
                rho[i][j] = rho[j][i] = _r(r)
                genes[i][j] = genes[j][i] = k
        return rho, genes

    rho, genes = matrix(means)
    everywhere = ~np.isnan(means).any(axis=1)
    out = {"measured": {s: genes[i][i] for i, s in enumerate(sids)}, "reliability": {s: _r(rel[s]) for s in sids},
           "rho": rho, "genes": genes, "common": {"genes": int(everywhere.sum()), "rho": matrix(means[everywhere])[0]},
           "against": []}
    if ref:
        tissue = {s["study_id"]: set(s["tissues"]) for s in studies}
        k = sids.index(ref)
        for i, s in enumerate(sids):
            if s == ref:
                continue
            ceiling = (rel[s] * rel[ref]) ** 0.5 if rel[s] and rel[ref] else None
            out["against"].append({"study_id": s, "shared_tissue": sorted(tissue[s] & tissue[ref]),
                                   "ceiling": _r(ceiling), **against_reference(means[:, k], means[:, i])})
    return out, means


def _span(xs: list, d: int) -> str:
    """'0.90-0.94', or one number when both ends print the same."""
    lo, hi = f"{min(xs):,.{d}f}", f"{max(xs):,.{d}f}"
    return lo if lo == hi else f"{lo}-{hi}"


def chemistry_headline(data: dict) -> list[str]:
    ref = data["reference"]
    if not ref:
        return []
    by = {s["study_id"]: s for s in data["studies"]}
    rows = data["classes"]["gene_body"]["against"]
    out = []
    for group, label in (("mbd", "MBD-BS"), ("base", "Reduced-representation")):
        own = [r for r in rows if (by[r["study_id"]]["tier"] == MBD) == (group == "mbd") and r["rho"] is not None
               and by[r["study_id"]]["chemistry"] not in WHOLE_GENOME]
        if not own:
            continue
        rhos = [r["rho"] for r in own]
        low = [r["bins"][1]["median"] for r in own if r["bins"][1]["median"] is not None]
        high = [r["bins"][4]["median"] for r in own if r["bins"][4]["median"] is not None]
        meth = [r["rho_methylated"] for r in own if r["rho_methylated"] is not None]
        n = [r["genes"] for r in own]
        out.append(f"{label} ({len(own)} {'study' if len(own) == 1 else 'studies'}) ranks gene bodies like the "
                   f"whole-genome study at rho {_span(rhos, 2)}, over {_span(n, 0)} genes"
                   + (f"; {_span(meth, 2)} among genes at {LOW}% or more, so much of the agreement is which genes are "
                      f"methylated at all." if meth else "."))
        if low and high:
            out.append(f"{label} levels: a gene at 2-10% in the whole-genome study reads {_span(low, 0)}% (medians by "
                       f"study), and one at 50-75% reads {_span(high, 0)}%.")
    return out


def build_chemistry(repo: Path, *, repo_url: str = "", now: str | None = None) -> tuple[dict, dict]:
    """(chemistry.json data, {"genes", "studies", "means"} for the downloadable table), lead assembly only."""
    repo = Path(repo)
    pooled = pool(repo, species.lead_assembly(repo), mbd_bs=True)
    u = units(pooled)
    wgs = [s for s in pooled["studies"] if s["chemistry"] in WHOLE_GENOME]
    ref = max(wgs, key=lambda s: s["units"])["study_id"] if wgs else None
    rank = {"wgbs": 0, "emseq": 0}
    tiers = {s["study_id"]: chemistry_tier(repo, s["chemistry"]) for s in pooled["studies"]}
    # whole-genome first, then base-resolution, then MBD-BS, so like sits beside like in the matrix
    studies = sorted(pooled["studies"], key=lambda s: (s["study_id"] != ref, rank.get(s["chemistry"], 1),
                                                       tiers[s["study_id"]] == MBD, s["study_id"]))
    data = {**_frame(repo, repo_url, now, pooled["genome_assembly"]), "total_genes": len(pooled["genes"]),
            "min_cpgs": GENE_MIN_CPGS, "low": LOW, "min_pair": MIN_PAIR, "reference": ref,
            "studies": [{k: s[k] for k in ("study_id", "chemistry", "tissues", "units")}
                        | {"tier": tiers[s["study_id"]]} for s in studies],
            "excluded": pooled["excluded"], "classes": {}, "tables": []}
    table = {"genes": pooled["genes"], "studies": [s["study_id"] for s in studies], "means": {}}
    if studies:
        for c, _ in CLASSES:
            data["classes"][c], table["means"][c] = _compare(u, studies, c, ref)
            data["tables"].append(f"tables/{c}.study_means.tsv.gz")
    data["headline"] = chemistry_headline(data) if studies else []
    return data, table


# --------------------------------------------------------------------------- replication

def _capped(rule: str) -> bool:
    """Whether `partly` is the best verdict the claim could get (replication.py): the paper counts CpGs
    or regions where we count genes, our model pools levels the paper kept apart, or the test
    statistics are inflated."""
    return rule.startswith("units differ") or "at most partly" in rule


def build_replication(repo: Path, *, repo_url: str = "", now: str | None = None) -> dict:
    """replication.json: every claim of every report on the lead assembly, with tallies."""
    repo = Path(repo)
    lead, registry = species.lead_assembly(repo), load_studies(repo)
    studies, claims, without = [], [], []
    for e in sorted(summaries_on_main(repo, lead), key=lambda e: e["summary"]["study_id"]):
        sid = e["summary"]["study_id"]
        reg = registry.get(sid) or {}
        base = e["path"].rsplit("/", 1)[0]
        path = repo / base / "replication.json"
        if not path.exists():
            paper = reg.get("paper") or {}
            without.append({"study_id": sid, "reason": "no replication report yet" if paper.get("doi") or paper.get("pmid")
                            else "no paper found"})
            continue
        rep = json.loads(path.read_text())
        studies.append({"study_id": sid, "chemistry": reg.get("chemistry") or "", "counts": rep["counts"],
                        "samples": rep["based_on"].get("samples"), "report": f"{base}/replication.md",
                        "sources": [{k: s.get(k) for k in ("citation", "doi", "url")} for s in rep["sources"]]})
        for c in rep["claims"]:
            claims.append({"study_id": sid, **{k: c.get(k) or "" for k in
                                               ("id", "kind", "statement", "verdict", "re_derived", "rule", "reason")},
                           "capped": _capped(c.get("rule") or "")})
    total = Counter(c["verdict"] for c in claims)
    kinds = []
    for k, label in KINDS.items():
        own = [c for c in claims if c["kind"] == k]
        if own:
            n = Counter(c["verdict"] for c in own)
            kinds.append({"kind": k, "label": label, "claims": len(own), "capped": sum(c["capped"] for c in own),
                          "counts": {v: n.get(v, 0) for v in VERDICTS}})
    data = {**_frame(repo, repo_url, now, lead), "verdicts": VERDICTS, "studies": studies, "without": without,
            "counts": {v: total.get(v, 0) for v in VERDICTS}, "kinds": kinds, "claims": claims,
            "reasons": [{"reason": k, "label": REASONS.get(k, k or "other"), "claims": n} for k, n in Counter(
                c["reason"] for c in claims if c["verdict"] == "not_testable").most_common()],
            "excluded": [], "tables": []}
    data["headline"] = replication_headline(data)
    return data


def replication_headline(data: dict) -> list[str]:
    if not data["claims"]:
        return []
    n = data["counts"]
    tested = len(data["claims"]) - n["not_testable"] - n["pending"]
    out = [f"{len(data['claims'])} claims from {len(data['studies'])} papers. {tested} could be tested: {n['replicated']} "
           f"replicated, {n['partly']} partly, {n['not_replicated']} did not, {n['inconclusive']} inconclusive."]
    k = {x["kind"]: x for x in data["kinds"]}

    def tally(names):
        own = [k[x] for x in names if x in k]
        good = sum(x["counts"]["replicated"] for x in own)
        return good, sum(x["claims"] - x["counts"]["not_testable"] - x["counts"]["pending"] for x in own)

    good, of = tally(("global_level", "region_contrast"))
    if of:
        out.append(f"Broad patterns hold: {good} of {of} claims about overall level and gene bodies against "
                   f"promoters replicated.")
    good, of = tally(("dm_genes",))
    if of:
        out.append(f"Named responsive genes do not: {good} of {of} such claims replicated"
                   + (f" ({k['dm_genes']['capped']} of them could reach 'partly' at best)." if k["dm_genes"]["capped"]
                      else "."))
    capped = sum(x["capped"] for x in data["kinds"])
    if capped:
        partly = sum(c["capped"] and c["verdict"] == "partly" for c in data["claims"])
        out.append(f"For {capped} of the {tested} tested claims 'partly' was the best verdict possible, because our "
                   f"model or our units differ from the paper's or the test statistics are inflated. That covers "
                   f"{partly} of the {n['partly']} 'partly' verdicts.")
    return out


# --------------------------------------------------------------------------- write

def write(chem: dict, table: dict, rep: dict, out_dir: Path) -> None:
    out_dir = Path(out_dir)
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    for c, means in table["means"].items():
        # mtime=0: the same tables give the same bytes.
        with open(out_dir / "tables" / f"{c}.study_means.tsv.gz", "wb") as raw, \
                gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8", newline="\n")
            text.write("\t".join(["gene_id", *table["studies"]]) + "\n")
            for g, row in zip(table["genes"], means, strict=True):
                text.write(g + "\t" + "\t".join("" if np.isnan(v) else f"{v:.2f}" for v in row) + "\n")
            text.flush()
            text.detach()
    for name, data in (("chemistry", chem), ("replication", rep)):
        (out_dir / f"{name}.json").write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False) + "\n")
