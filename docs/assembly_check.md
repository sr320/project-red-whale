# Second-assembly check: methylation level (2026-12-12; Downey-Wall and Roberts added 2026-12-13, URI 2022 added 2026-12-17)

This is the first part of phase 8 (PLAN.md §7). Each study was run on the lead
assembly, `GCF_002022765.2` (C_virginica-3.0), and again on the check assembly,
`GCF_053477285.1` (2025). This page compares the two runs, per library and per
gene. Differential results and methylation against expression are compared
[below](#differential-results-and-methylation-against-expression-2026-12-17), for
the four studies with RNA-seq.

Produced by `whale assembly-check --all` (`src/whale/assembly_check.py`) from
committed tables only. Each study's output is in
`data/studies/<ID>/assembly_check/`:

- `libraries.tsv`: per library.
- `gene_body.genes.tsv.gz` and `promoter.genes.tsv.gz`: one row per lead gene,
  with its outcome.
- `summary.yaml`: the numbers on this page.

## How a gene is judged

- **Pairing.** Genes are paired only through NCBI's gene map
  (`data/reference/gene_map/`), and only when the pairing is one to one. That
  is 22,165 of the lead assembly's 39,505 genes. A shared GeneID alone is never
  treated as a match.
- **Libraries used.** Only libraries that pass QC on both assemblies are used.
  In each of those, a gene counts only if it has at least 5 covered CpGs on
  both assemblies.
- **Coverage needed.** A gene is compared only when at least half of those
  libraries qualify, and at least 2.
- **Methylation level.** A gene's level on each assembly is its methylated
  calls over its total calls, summed over the qualifying libraries.
- **Outcome.**
  - **holds:** the two levels differ by no more than 10 percentage points.
  - **assembly-dependent:** they differ by more than 10 points.
  - **not comparable:** the gene has no one-to-one partner, or too little
    coverage.

## Per library

Each difference is check minus lead, as a median over libraries.

| Study | Chemistry | Pass lead / check / both | Mapping (pts) | CpGs ≥5x (ratio) | Global CpG meth (pts) | Gene-body r per library |
|---|---|---|---|---|---|---|
| VENKATARAMAN2024_PCO2_GONAD_WGBS | WGBS | 26 / 26 / 26 | +0.8 | 0.89 | +0.28 | 0.944 |
| VENKATARAMAN2020_OA_GONAD_MBDBS | MBD-BS | 9 / 9 / 9 | +3.6 | 1.04 | +0.09 | 0.925 |
| JOHNSON2020_DERMO_GILL_EPIGBS | epiGBS | 28 / 27 / 27 | **−19.1** | 0.81 | +0.66 | 0.864 |
| JOHNSON2020_SALINITY_GILL_EPIGBS | epiGBS | 46 / 45 / 45 | −2.7 | 0.94 | −0.13 | 0.917 |
| DOWNEYWALL2020_OA_MANTLE_MBDBS | MBD-BS | 23 / 23 / 23 | +3.4 | 0.99 | −0.12 | 0.912 |
| ROBERTS2018_CRUDE_OIL_GILL_MBDBS | MBD-BS | 4 / 4 / 4 | +5.1 | 1.09 | +0.43 | 0.941 |
| URI2022_NUTRIENT_GUT_MBDBS | MBD-BS | 12 / 12 / 12 | +3.0 | 1.22 | +0.30 | 0.932 |

- **Global methylation agrees within 1 point in every library of every study.**
- **QC verdicts agree** except for one library in each epiGBS study. Each
  passes on the lead assembly only, and only just fails on the check
  assembly:
  - SRR10993913 (DERMO): conversion 97.985% against the 98% threshold.
  - SRR7767169 (salinity): 19,778 CpGs at ≥5x against the 20,000 threshold.
- **The 2025 assembly covers about 11% fewer CpGs at ≥5x for WGBS.** This
  matches it being 156 Mb smaller. MBD-BS does not lose coverage. All four
  MBD-BS studies map 3–5 points better on the 2025 assembly, and Roberts 2018
  has 9% more CpGs at ≥5x there.
- **URI 2022 has 22% more CpGs at ≥5x on the 2025 assembly, but only 2% more at
  ≥1x.** The library is so shallow that only about 2% of its covered CpGs reach
  5x, so a small gain in mapped reads could move that count a lot. The cause was
  not tested.
- **DERMO maps 19 points lower on the 2025 assembly because of how its reads
  were submitted, not because of the assembly.** The other studies range from
  2.7 points lower to 5.1 points higher. Global methylation and gene-level
  agreement are not affected. See *The DERMO mapping gap* below.

### The DERMO mapping gap (tested 2026-12-17)

The submitters uploaded each DERMO library to SRA as a coordinate-sorted BAM
aligned to the lead assembly (NCBI lists `GL16_sorted.bam` and
`GCF_002022765.2_C_virginica_3.0_genomic.fna` as the original files for
SRR10993894). The FASTQ that SRA serves comes from those BAMs. It is in genome
order: consecutive reads sit at the same or increasing positions 85% of the
time. It holds almost only reads that aligned to the lead assembly.

Test: 1M read pairs per library (after skipping the first 250,000), with the
study's own settings (Trim Galore paired, Bismark directional,
`--score_min L,0,-0.6`). Four DERMO libraries, plus one salinity library
(same lab, chemistry and tissue) as a control. The job script is
`env/dermo_mito.sh` under the klone project root. Its outputs were deleted
on 2026-12-18; the table below keeps the numbers.

| Library | Lead mapping | Check mapping | Mitochondrial pairs | Unaligned on lead | Lead-aligned pairs lost on check | Pairs aligned on check only |
|---|---|---|---|---|---|---|
| DERMO SRR10993894 | 96.9% | 79.5% | 0 | 5,259 | 193,450 (20.0%) | 19,372 |
| DERMO SRR10993900 | 97.4% | 82.3% | 0 | 4,765 | 167,763 (17.2%) | 15,990 |
| DERMO SRR10993907 | 96.9% | 78.7% | 0 | 5,874 | 201,358 (20.8%) | 18,771 |
| DERMO SRR10993913 | 97.8% | 81.7% | 0 | 4,158 | 175,054 (17.9%) | 13,127 |
| Salinity SRR7767185 | 52.9% | 50.1% | 14 | 406,898 | 129,531 (24.6%) | 101,376 |

- **The mitochondrion plays no part.** No DERMO pair aligns to it.
- **Both studies lose a similar share of their lead-aligned reads on the 2025
  assembly:** 17–21% for DERMO, 25% for salinity. About half of the DERMO
  losses align nowhere on the 2025 assembly. The other half align equally well
  to more than one place there (non-unique pairs rise from 17,000–26,000 to
  80,000–102,000 per library).
- **Only salinity gains reads back.** Its files hold the reads that did not
  align to the lead, and about 101,000 of them align to the 2025 assembly, so
  its net change is −2.8 points. The DERMO files hold few such reads, so their
  losses are not offset.
- So DERMO's lead mapping rate (about 97%) is inflated by the submission. Its
  mapping difference between assemblies says nothing about either assembly.

Limits: because the files are in genome order, each 1M-pair slice covers
mostly one stretch of lead chromosome 1 (12–56 Mb), not the whole genome. The
slices still show the full study's gap (15–18 points here, 19.1 in the
study). That the uploaded BAMs held only aligned reads is inferred from the
0.5% of pairs that fail to align on the lead. The original BAMs were not
downloaded.

## Per gene

| Study | Region | Holds | Assembly-dependent | Not comparable | Holds, % of compared | Spearman ρ | Median abs diff (pts) |
|---|---|---|---|---|---|---|---|
| 2024 WGBS | gene body | 19,255 | 2,678 | 17,572 | 87.8 | 0.93 | 0.87 |
| 2024 WGBS | promoter | 19,567 | 1,757 | 18,181 | 91.8 | 0.71 | 0.16 |
| 2020 MBD-BS | gene body | 15,353 | 3,444 | 20,708 | 81.7 | 0.94 | 1.89 |
| 2020 MBD-BS | promoter | 4,824 | 1,641 | 33,040 | 74.6 | 0.83 | 2.44 |
| DERMO epiGBS | gene body | 6,057 | 1,472 | 31,976 | 80.4 | 0.91 | 0.89 |
| DERMO epiGBS | promoter | 1,122 | 17 | 38,366 | 98.5 | 0.82 | 0.02 |
| Salinity epiGBS | gene body | 1,105 | 129 | 38,271 | 89.5 | 0.92 | 0.48 |
| Salinity epiGBS | promoter | 92 | 0 | 39,413 | 100.0 | 0.97 | 0.01 |
| Downey-Wall MBD-BS | gene body | 16,483 | 3,905 | 19,117 | 80.8 | 0.93 | 1.85 |
| Downey-Wall MBD-BS | promoter | 9,469 | 3,838 | 26,198 | 71.2 | 0.75 | 2.13 |
| Roberts 2018 MBD-BS | gene body | 16,588 | 3,243 | 19,674 | 83.6 | 0.92 | 1.78 |
| Roberts 2018 MBD-BS | promoter | 8,738 | 2,037 | 28,730 | 81.1 | 0.66 | 1.22 |
| URI 2022 MBD-BS | gene body | 10,555 | 1,462 | 27,488 | 87.8 | 0.93 | 1.97 |
| URI 2022 MBD-BS | promoter | 255 | 47 | 39,203 | 84.4 | 0.91 | 2.05 |

**Not comparable.** In every study, 17,340 genes are not comparable because
they have no one-to-one partner, the limit the map sets (PLAN.md, Phase 2
results). The rest of the not-comparable genes lack coverage. That is the
main limit for the shallow studies: URI 2022 has only 302 compared promoters, and salinity has 1,234 compared gene
bodies, against 21,933 for the 2024 WGBS.

**Assembly-dependent genes.** These are not biased in one direction. In every
study, about half are higher on each assembly. Matched gene models agree
better than changed ones. In gene bodies, the share that holds is:

| Study | high support (NCBI: Identical or Similar) | changed |
|---|---|---|
| 2024 WGBS | 88.9% | 86.0% |
| 2020 MBD-BS | 87.8% | 69.6% |
| DERMO | 81.6% | 77.7% |
| Salinity | 91.0% | 85.6% |
| Downey-Wall | 87.5% | 68.8% |
| Roberts 2018 | 89.3% | 72.9% |
| URI 2022 | 91.4% | 77.1% |

So part of the disagreement comes from the gene's region being drawn
differently on each assembly, not from where the reads land. The gap is
widest for MBD-BS: 69–77% of changed gene models hold in the four
MBD-BS studies, against 78–86% for the others.

**The 2024 promoter Pearson r is 0.63, against a Spearman ρ of 0.71.** Most
promoters are close to 0% methylated, so a few hundred genes that move from
low to intermediate pull the Pearson r down. 91.8% still hold, so the summary
gives Spearman and the absolute difference as well.

**Sensitivity to the 10-point tolerance.** The share of compared gene bodies
that holds at each tolerance:

| Study | 5 pts | 10 pts | 20 pts |
|---|---|---|---|
| 2024 WGBS | 77.1% | 87.8% | 95.7% |
| 2020 MBD-BS | 69.5% | 81.7% | 91.2% |
| DERMO | 70.6% | 80.4% | 90.4% |
| Salinity | 79.8% | 89.5% | 96.7% |
| Downey-Wall | 68.9% | 80.8% | 90.3% |
| Roberts 2018 | 71.0% | 83.6% | 93.0% |
| URI 2022 | 73.4% | 87.8% | 96.0% |

## What this says about the choice of lead assembly

Nothing here argues for changing the lead:

- Global methylation is the same on both assemblies.
- Gene-level methylation agrees for 80–90% of compared gene bodies in all
  seven studies.
- The 2025 assembly maps WGBS and MBD-BS slightly better, but covers fewer
  CpGs.

C_virginica-3.0 stays the lead (PLAN.md §4.1). The cost of the choice is in
the gene map, not the methylation: 44% of lead genes cannot be checked on the
2025 assembly at all.

## Differential results and methylation against expression (2026-12-17)

`whale regulation-check` (`src/whale/regulation_check.py`) compares the two
assemblies for all six studies with differential results. Four have RNA-seq;
the 2020 gonad and salinity studies are compared on methylation alone. Each
study's `assembly_check/` holds `regulation.yaml` (every number) and
`differential.genes.tsv.gz` (one row per gene and test significant on the lead).

**Every relationship in [regulation.md](regulation.md) holds**, meaning both
assemblies lead to the same conclusion. The last columns use only one-to-one genes
measured on both.

| Study | Relationship | Lead | Check | Lead, shared genes | Check, shared genes |
|---|---|---|---|---|---|
| 2024 WGBS | expression level, ρ | 0.63 | 0.62 | 0.68 | 0.69 |
| 2024 WGBS | expression noise, partial ρ | −0.30 | −0.35 | −0.36 | −0.39 |
| Downey-Wall | expression level, ρ | 0.43 | 0.42 | 0.47 | 0.47 |
| Downey-Wall | expression noise, partial ρ | −0.36 | −0.40 | −0.43 | −0.45 |
| DERMO | expression level, ρ | 0.38 | 0.42 | 0.43 | 0.46 |
| DERMO | expression noise, partial ρ | −0.25 | −0.27 | −0.27 | −0.29 |
| URI 2022 | expression level, ρ | 0.47 | 0.49 | 0.48 | 0.50 |
| URI 2022 | expression noise, partial ρ | −0.21 | −0.26 | −0.23 | −0.26 |

Isoform diversity is negligible or not associated on both, and plasticity is no more
than noise on both. In URI 2022, `regulation.yaml` calls plasticity
`assembly_dependent` because partial ρ falls either side of the 0.1 cut-off (−0.100,
"negligible"; −0.104, "no more than noise"). Neither label supports plasticity. Co-change has too few changed genes to test on either, which is the same
verdict but not evidence for or against it.

**Single significant genes hold much less often.** A gene significant on the lead
(FDR < 0.05) holds when its one-to-one partner is significant in the same
direction. Gene bodies and expression:

| Study | Test | Significant on lead | Comparable | Hold | Same direction |
|---|---|---|---|---|---|
| 2024 WGBS | methylation, sex | 9,351 | 6,674 | 5,628 (84%) | 98% |
| 2024 WGBS | methylation, pCO2 in females | 47 | 15 | 3 (20%) | 93% |
| 2024 WGBS | methylation, pCO2 in males | 181 | 81 | 13 (16%) | 86% |
| Downey-Wall | methylation, pCO2 | 97 | 55 | 23 (42%) | 98% |
| 2020 MBD-BS | methylation, pCO2 | 76 | 40 | 11 (28%) | 37 of 40 |
| Salinity | methylation, site LF / SL / VB | 0 / 3 / 1 | 0 / 1 / 1 | 0 / 0 / 0 | 0 of 2 |
| DERMO | methylation, infection B / C / D | 20 / 4 / 11 | 10 / 2 / 1 | 3 / 0 / 0 | 12 of 13 |
| URI 2022 | methylation, nutrients (confounded) | 63 | 33 | 12 (36%) | 97% |
| 2024 WGBS | expression, pCO2 in females | 19 | 12 | 9 (75%) | 100% |
| Downey-Wall | expression, pCO2 | 58 | 31 | 24 (77%) | 97% |
| DERMO | expression, infection D | 71 | 46 | 18 (39%) | 93% |
| URI 2022 | expression, nutrients (confounded) | 83 | 43 | 18 (42%) | 95% |

- **Directions agree, except in the salinity study; the significance cut does not
  carry over.** Treatment effects
  are small, so most genes sit near the cut, and a slightly different count on
  the other assembly moves them across it.
- **Do not rest a conclusion on one treatment-responsive methylation gene from the
  lead alone.** Look it up in `differential.genes.tsv.gz` first.
- Genes with matching models (high support) hold more often than changed ones, in
  every test above with at least 12 comparable genes.
- **The salinity study is too thin to judge.** Only 147 gene bodies were tested on
  both assemblies, and only two of its four significant genes are comparable.
  Both point the other way on the 2025 assembly. Across all 147, the effects do
  correlate (ρ 0.45–0.74, by site), so this is a warning about those two genes,
  not about the whole study. The models also differ by one library: 46 on the
  lead, 45 on the check.
- The one gene that changed both methylation and expression in the 2024 females,
  LOC111110661, is split in two on the 2025 assembly, so it counts as not
  comparable. One of the two pieces, 144627364, also changes in both there.
