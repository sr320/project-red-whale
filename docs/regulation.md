# Methylation and expression

`whale build-regulation` relates gene methylation to gene expression in the
merged studies with paired RNA-seq (PLAN.md §3, goal 1). It writes the data
behind `site/atlas/regulation.html`, one assembly at a time (default: the
lead). The code comes from White Whale; what was changed is in
[VENDORED_FROM_WHITE_WHALE.md](../VENDORED_FROM_WHITE_WHALE.md).

## Results on the lead assembly (2026-12-17)

| | Venkataraman 2024 | Downey-Wall 2020 | Johnson 2020 Dermo | URI 2022 nutrients |
|---|---|---|---|---|
| Methylation; RNA-seq | WGBS; paired-end | MBD-BS; paired-end | epiGBS; 3' Tag-seq | MBD-BS; paired-end |
| Libraries (methylation / RNA-seq) | 16 / 16, females | 23 / 24 | 28 / 39 | 12 / 12 |
| **Level:** gene-body methylation vs expression, ρ (genes) | 0.63 (37,516) | 0.43 (34,248) | 0.38 (14,704) | 0.47 (17,945) |
| **Variability:** vs expression noise at equal expression, partial ρ | −0.30 | −0.36 | −0.25 | −0.21 |
| **Isoform diversity** at equal expression, partial ρ | −0.04, negligible | −0.03, negligible | not measurable | −0.02, no association |
| **Co-change:** genes changed in both / methylation / expression | 1 / 32 / 19 | 0 / 82 / 35 | 0 / 15, 4, 7 / 0, 0, 11 | 0 / 58 / 19 |
| **Plasticity** | no more than noise | no more than noise | no more than noise (B, C, D) | negligible |

- **Highly methylated genes are more expressed, in every study.** In the WGBS
  study, 37% of genes under 10% methylation have TPM ≥ 1, against 97% at
  50–70%. There, expression climbs steeply to
  about 40% methylation, then slowly; in the two MBD-BS studies it is nearly flat to
  about 60%, then climbs.
- **They are also steadier.** At equal expression, more methylated genes vary
  less between replicate animals, in every study.
- **No sign that a change in methylation goes with a change in expression, but
  little power to see one.** Few genes change on either side, so chance alone
  would put fewer than one gene in both sets, and the overlap is not tested.
- **Methylation does not predict which genes respond to treatment.** Less
  methylated genes do show larger fold changes (partial ρ −0.10 to −0.27, p as
  low as 1e-298). Shuffling the group labels gives correlations just as strong
  (p 0.29 to 0.89), so this is the replicate noise above, not a response.

Counts under co-change are genes tested on both sides. They are lower than each
test's own totals.

**These hold on the 2025 assembly.** Every conclusion in the table is the same there;
see [assembly_check.md](assembly_check.md), which also shows that single
treatment-responsive genes are much less stable.

## Which studies, and how they are paired

A study is analysed when its gene tables are SNP-masked, its RNA-seq is
quantified on the same assembly, and its registration says which libraries go
together, in `paired_rnaseq.match`. Each entry selects libraries by
sample-sheet columns: `samplesheet.tsv` for methylation,
`rnaseq/samplesheet.tsv` for RNA-seq.

```yaml
paired_rnaseq:
  match:
  - label: 500 uatm                  # the first group is the reference
    methylation: {pco2: 500 uatm}
    rnaseq: {pco2: 500 uatm}
  - label: 2600 uatm
    methylation: {pco2: 2600 uatm}
    rnaseq: {pco2: 2600 uatm}
  match_note: Why these groups, and what is left out.
  replicates_within: [exposure_day]  # optional: columns that split a group into true replicates
```

- Libraries are matched by group, not animal to animal, although all four
  studies would allow it.
- A study with several strata can give each group a `set`. Each set has its own
  reference and its own DESeq2 model.
- `replicates_within` columns become DESeq2 covariates and split the noise cells.
- Libraries that failed QC are dropped on both sides.

**Venkataraman 2024 uses females only:** its male RNA-seq is mostly genomic DNA.
Its DSS models include pCO2 within each sex, so the methylation test covers the
same animals as the expression test.

**URI 2022: do not read its treatment contrast as an effect of nutrients.** The level
and variability results compare genes within the same oysters, so they do not depend on
it. The contrast does:

- Nutrients were added to buckets, two per treatment, but the models count oysters as
  independent, so the p-values are too small.
- Treatment is confounded with MBD library order and with position.
- 62 of the 63 gene bodies that differ are less methylated in the enriched group. A
  one-sided shift fits a library or capture difference as well as a biological one.
- Its libraries pass a depth gate of 10,000 CpGs at 5x, lowered after the first results
  were known.

## What is computed

- **A group's methylation:** each gene's methylated calls over total calls,
  summed over the group's libraries. The median library needs 5 covered CpGs.
- **A group's expression:** mean log2(TPM + 1) over its RNA-seq libraries.

**Level.** Expression is binned by 10 points of gene-body methylation, with
Spearman's ρ. A two-lines test (Simonsohn 2018) asks whether expression rises
and then falls. All four studies are called rising overall. Many single samples
are called bell-shaped, but the fall is above 75–95% methylation, where there are
few genes. Promoters are treated the same way, split by promoter CpG
observed/expected.

**Variability and isoforms.** Each is correlated with gene-body methylation with
expression held constant (partial Spearman).

- Noise is log2 CV² across replicate libraries, minus the median of genes
  expressed as highly. It is variation between animals, not between cells.
- Isoform diversity is the normalized entropy of a gene's isoform shares, from
  the transcript matrix on the data host (checked by SHA-256, cached in
  `~/.cache/whale/regulation`). It is never computed for 3' tag libraries.
- A partial ρ under 0.1 is called negligible, whatever its p: with thousands of
  genes, ρ = 0.03 is "significant".

**Co-change.** Do genes whose methylation changed (DSS, FDR < 0.05) overlap those
whose expression changed (DESeq2, FDR < 0.05)?

- The overlap is tested (Fisher's exact test, odds ratio) only when chance alone
  would put at least one gene in both sets. Below that, one shared gene looks
  significant, and the correction for empty cells gives a large odds ratio from no
  overlap at all.
- A pooled odds ratio needs three base-resolution studies that pass that rule.
  MBD-BS is reported per study and never pooled (PLAN.md §4.2). There is no
  pooled estimate yet.

**Plasticity.** Is the fold change larger in genes with less methylation in the
reference group? Genes need a DESeq2 base mean of 20.

- "Supported" needs a partial ρ of −0.1 or stronger, and stronger than 95% of 200
  shuffles of the group labels (within `replicates_within` cells).
- The shuffles matter because noisier genes show larger fold changes when nothing
  has changed, and less methylated genes are noisier.

## Running it

```bash
whale build-gene-info                     # once per assembly: promoter CpG o/e and tx2gene (committed)
```

```bash
whale rnaseq-differential --study <ID>    # once per study: DESeq2 between the matched groups (committed)
```

```bash
whale build-regulation                    # the page's data; built by the Pages workflow, not committed
```

`rnaseq-differential` runs DESeq2 1.50.2 in a pinned container (`--engine docker`
or `apptainer`) and writes `data/studies/<ID>/<ACCESSION>/rnaseq/differential/`.
Methylation results come from `whale differential`.

## Caveats

- These are associations across genes. They do not show that methylation sets
  expression.
- p-values treat genes as independent, which they are not. Read the size of ρ.
- The studies differ in chemistry, tissue and sex, so the sizes of their ρ are
  not comparable.
- MBD-BS only sees regions that were captured, and epiGBS covers few CpGs per
  gene. Genes they miss are left out, not counted as unmethylated.
- The URI 2022 contrast is confounded (above).
- Dermo infection was natural, so its contrasts are not effects of a treatment.
