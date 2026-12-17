# Cross-study views

Phase 7 (PLAN.md §7). Three pages on the lead assembly, built from committed
tables in the Pages workflow:

| Page | Data | Command |
|---|---|---|
| `landscape.html` | `atlas.json` (`landscape.whole_genome`) | `whale build-atlas` |
| `chemistry.html` | `chemistry.json` | `whale build-cross-study` |
| `replication.html` | `replication.json` | `whale build-cross-study` |

Numbers below are from 2026-12-16 (URI2022_NUTRIENT_GUT_MBDBS added 2026-12-17); the pages are rebuilt when a study merges.

## Landscape

VENKATARAMAN2024_PCO2_GONAD_WGBS is the only whole-genome study, so it is shown
on its own, female gonad and sperm apart. In both, about 62% of gene
bodies are under 10% methylated. Sperm has more highly methylated gene bodies:
24% at 50% or more, against 20% in female gonad. Promoters are mostly
unmethylated (86% under 10% in gonad, 86% in sperm).

`sample_curation.tsv` for that study records the male samples as sperm, as the
paper does. The deposit says gonad for both sexes.

## Methods compared

A study's value for a gene is the mean over its samples with at least 5 covered
CpGs, kept when at least half of its samples have them. Values are compared
between studies and never pooled: MBD-BS stays out of the landscape,
concordance and gene-class pages.

Gene bodies against the WGBS study:

| Study | Method, tissue | Genes measured | ρ | Most possible ρ | ρ, genes ≥ 10% | Median difference |
|---|---|---|---|---|---|---|
| JOHNSON2020_DERMO_GILL_EPIGBS | epiGBS, gill | 39% | 0.81 | 0.96 | 0.47 | 0.0 points |
| JOHNSON2020_SALINITY_GILL_EPIGBS | epiGBS, gill | 7% | 0.84 | 0.97 | 0.55 | −0.2 points |
| DOWNEYWALL2020_OA_MANTLE_MBDBS | MBD-BS, mantle | 89% | 0.94 | 0.98 | 0.70 | +18.1 points |
| ROBERTS2018_CRUDE_OIL_GILL_MBDBS | MBD-BS, gill | 85% | 0.90 | 0.96 | 0.71 | +9.4 points |
| VENKATARAMAN2020_OA_GONAD_MBDBS | MBD-BS, gonad | 80% | 0.94 | 0.98 | 0.70 | +21.4 points |
| URI2022_NUTRIENT_GUT_MBDBS | MBD-BS, gut | 49% | 0.91 | 0.97 | 0.68 | +15.6 points |

- **"Most possible"** is the ρ expected if only noise between samples separated the
  two studies. It is the geometric mean of their reliabilities (random halves of
  each study's samples, 20 splits, stepped up with Spearman-Brown). It does not
  cover a bias all of a study's samples share, such as which CpGs a method
  reaches.
- **MBD-BS ranks genes well but cannot give their level.** It captures methylated
  fragments, so a gene with a few methylated copies looks mostly methylated. Do
  not apply a percentage cut-off from WGBS to MBD-BS.
- **Much of the agreement is between methylated and unmethylated genes.** Leaving
  out genes under 10% in WGBS lowers ρ for every study.
- **Tissue matters little at this scale.** Mantle MBD-BS agrees with gonad WGBS as
  well as gonad MBD-BS does. Chemistry, lab and tissue still cannot be fully
  separated, since each study is one lab and mostly one tissue.
- **Promoters agree less**, above all in epiGBS, which measures few of them.

## Paper replication

A tally of every `replication.json`. Five papers, 115 claims, 47 testable.

- **"Did not replicate" is not "wrong".** Papers mostly tested single CpGs or small
  regions. We test whole genes and promoters, where one CpG can be averaged away.
- **"Partly" was the best possible verdict for 21 of the 47**, and 17 of the 20 "partly"
  verdicts are among them. The reasons: the paper counts CpGs or regions while we
  count genes, our model pools levels the paper kept apart, or the test
  statistics are inflated. The page shows how many per kind of claim.
- ROBERTS2018_CRUDE_OIL_GILL_MBDBS and URI2022_NUTRIENT_GUT_MBDBS have no paper, so
  they have no report.
