# Replication: VENKATARAMAN2020_OA_GONAD_MBDBS

Written by `whale replicate` (src/whale/replication.py) from `claims.yaml` and the study's committed results. Do not edit by hand; edit the claims or re-run.

## Sources

- **V2020**: Venkataraman YR, Downey-Wall AM, Ries J, Westfield I, White SJ, Roberts SB, Lotterhos KE (2020) General DNA methylation patterns and environmentally-induced differential methylation in the eastern oyster (Crassostrea virginica). Front Mar Sci 7:225. doi:10.3389/fmars.2020.00225 — read: full text of the publisher's HTML page (Abstract, Methods, Results, Discussion, Conclusion, figure legends, Table 1); figures themselves and the supplementary repository (Venkataraman 2020, figshare 10.6084/m9.figshare.11923479) were not read

## Re-derived from

- Pipeline run `distraught_nightingale` on GCF_002022765.2, SNP mask `None`, 9 QC-passing samples
- Shared differential model: not run yet

## Caveats

- Treatment labels: the registry levels are 400 (control) and 2800 (high pCO2); the paper reports measured pCO2 of 492 +/- 50 uatm (control; 491 +/- 49 in the abstract) and 2550 +/- 211 uatm (elevated) over a 28-day exposure, five gonad samples per treatment.
- The libraries are MBD-enriched (MethylMiner, single high-salt elution) before bisulfite conversion (Pico Methyl-Seq), so methylation levels and methylated shares describe the enriched fraction, not the whole genome; the paper's genome-wide figure (22% of CpGs methylated) is an extrapolation from the enriched loci.
- Paper's trimming: TrimGalore! 0.4.5 with 10 bp removed from both the 5' and 3' ends of reads (100 bp paired-end).
- Paper's alignment: Bismark 0.19.0 with Bowtie 2 2.3.4, non-directional, --score_min L,0,-1.2, to GCA_002022765.4; deduplicated with deduplicate_bismark; 49.4% of trimmed read pairs mapped.
- Paper's coverage filter: CpGs with at least 5x coverage in each sample (Methods); the Results and the Figure 1 legend describe the same 4,304,257 loci as having 5x coverage "across all samples combined" / "summed across all ten samples", so which filter defined the landscape set is ambiguous in the text.
- Paper's differential test: methylKit 1.7.9 calculateDiffMeth (logistic regression) on single CpGs; a DML needs a methylation difference of at least 50 percentage points between treatments and q < 0.01 (SLIM). Our model tests whole genes (gene body or promoter, summed calls, beta-binomial, FDR < 0.05), so a gene holding one DML need not differ as a gene, and counts of DML and of significant genes are not the same quantity.
- Paper's features: promoters are the 1 kb upstream of transcription start sites; exons, introns, UTR, transposable elements (RepeatMasker) and intergenic regions are separate tracks, and a CpG can fall in more than one, so feature counts do not sum to the totals.
- Internal inconsistencies in the paper, recorded as printed: 42 DML in putative promoters but 44 hyper- plus 23 hypomethylated promoter DML; the all-loci PCA's first two components explain 29.8% (Results) or 29.2% (Figure 4 legend); methylated CpGs in introns are given as 1,448,786 and 47.3% of methylated loci (1,448,786 / 3,181,904 is 45.5%); the abstract gives intron overlap of DML as 31.9% while 192 / 598 is 32.1%.
- The authors note that the gonad samples mixed sexes and maturation stages and contained both gametic and somatic cells, which may confound the treatment effect.

## Summary

| replicated | partly | not_replicated | inconclusive | not_testable | pending |
|---|---|---|---|---|---|
| 2 | 0 | 0 | 1 | 18 | 6 |

## Claims

| id | where | claim (paraphrased) | verdict | re-derived | rule |
|---|---|---|---|---|---|
| C01 | V2020 Results, first paragraph (sequencing and coverage) | 4,304,257 CpG loci had at least 5x coverage, 30.7% of the 14,458,703 CpGs in the genome; 3,255,049 of them (75.6%) were in genic regions, in 33,126 of 38,929 annotated genes. | **not_testable** | a count of covered CpGs; our committed tables are per gene |  |
| C02 | V2020 Results, general methylation landscape; Figure 1 | 73.9% of MBD-enriched CpG loci with 5x coverage (3,181,904) were methylated, defined as at least 50% methylation. | **not_testable** | our tables are per gene, not per CpG |  |
| C03 | V2020 Results, general methylation landscape; Figure 1 | 11.2% of MBD-enriched CpG loci (481,788) were sparsely methylated, defined as 10-50% methylation. | **not_testable** | our tables are per gene, not per CpG |  |
| C04 | V2020 Results, general methylation landscape; Figure 1 | 14.9% of MBD-enriched CpG loci (640,565) were unmethylated, defined as less than 10% methylation. | **not_testable** | our tables are per gene, not per CpG |  |
| C05 | V2020 Abstract; Results, general methylation landscape; Discussion | About 22% of all CpGs in the gonad genome (2.7% of total cytosines) were estimated to be methylated above 50%. | **not_testable** | our tables are per gene, not per CpG |  |
| C06 | V2020 Abstract; Results, general methylation landscape; Discussion | Methylation was found primarily in gene bodies: 79.2% of methylated CpGs (2,521,653) were in genic regions against 3.3% (106,111) in putative promoters. The paper compares where methylated CpGs lie, not mean levels; tested here as gene-body level above promoter level. | **replicated** | gene_body 77.77% vs promoter 56.19% (CpG calls pooled over all genes, mean over samples) | direction only |
| C07 | V2020 Results, general methylation landscape | Methylated CpGs were found in 25,496 genes; that is 77.0% of the 33,126 genes with covered CpGs and 65.5% of the 38,929 annotated genes (both percentages derived here from the paper's counts, not printed in it). A gene counts when it holds at least one methylated CpG. | **inconclusive** | 87.2% of 22670 genes have mean gene_body methylation >= 10%, 63.8% >= 50% (9 samples, all samples); paper 77.0% | the paper's definition has no methylation cut-off to compare with |
| C08 | V2020 Results, general methylation landscape; Figure 2 | Methylated CpGs by feature: introns 1,448,786 (printed as 47.3%), exons 1,013,691 (31.9%), transposable elements 755,222 (23.7%), intergenic 660,197 (20.7%), UTR 128,585 (4.0%), putative promoters 106,111 (3.3%), none of exon, intron, transposable element or promoter 372,047 (11.7%). | **not_testable** | shares of methylated CpGs per feature; we have gene bodies and promoters only, per gene, and no exon, intron, UTR, transposable-element or intergenic tables |  |
| C09 | V2020 Results, general methylation landscape; Figure 2 | The distribution of methylated CpGs across features differed from that of all CpGs (chi-squared = 1,311,600, df = 6, P < 2.2e-16); exons held a larger share of methylated CpGs than of all CpGs, while introns were not over-represented. | **not_testable** | needs CpG counts per feature, with exons and introns apart |  |
| C10 | V2020 Results, methylation islands | 37,063 methylation islands were identified (median 30 methylated CpGs, median length 1,024 bp); 30,773 (83.0%) overlapped genic regions. | **not_testable** | islands are built from the positions of single methylated CpGs along chromosomes |  |
| C11 | V2020 Discussion, second paragraph | There was no overall genome-wide increase in methylation under high pCO2; the changes were at individual CpGs, in both directions. The paper reports no test or per-treatment mean. | **replicated** | pco2_uatm 2800 75.01% vs 400 73.88% (difference -1.13 points, permutation p = 0.688) | the paper reports no difference: p >= 0.05 replicated; inconclusive when the group sizes cannot reach p < 0.05 |
| C12 | V2020 Abstract; Results, differential methylation; Figure 3 | 598 CpG loci were differentially methylated between control and high pCO2 (at least 50% methylation difference, q < 0.01). | **pending** | the shared differential model has not been run for this study |  |
| C13 | V2020 Results, DML within genes; Figure 5B | 560 DML lay in 481 genes; 48 genes held 2 DML, 16 held 3, 6 held 4 and 1 held 5, the rest one each (410, derived here by subtraction). | **pending** | the shared differential model has not been run for this study |  |
| C14 | V2020 Results, differential methylation and DML location | Of the 598 DML, 310 (51.8%) were hypermethylated and 288 (48.2%) hypomethylated in high pCO2: a near-even split with a slight hypermethylated majority. | **pending** | the shared differential model has not been run for this study |  |
| C15 | V2020 Abstract; Results, DML location; Figure 6 | DML were mostly genic, 368 in exons (61.5% in the abstract) and 192 in introns (31.9% in the abstract), with 27 in UTR, 57 in transposable elements, 38 in intergenic regions and 21 outside exons, introns, transposable elements and promoters; exons held more DML than expected from the MBD-enriched loci (chi-squared = 401.09, df = 6, P < 2.2e-16). | **not_testable** | DML counts per feature; we test whole gene bodies and promoters, with no exon, intron, UTR, transposable-element or intergenic split |  |
| C16 | V2020 Results, DML location | 42 DML were in putative promoter regions (1 kb upstream of transcription start sites); the same paragraph gives 44 hyper- and 23 hypomethylated promoter DML, the one feature where the split was not near even. | **not_testable** | a count of single CpGs within promoters, and the paper's two figures disagree (42 vs 67); dm_count has no region key, so a promoter-only gene count cannot be asked for here |  |
| C17 | V2020 Results, DML location | 537 of the 598 DML were inside methylation islands. | **not_testable** | needs the methylation islands and the positions of single DML |  |
| C18 | V2020 Results, DML location; Figure 7; Discussion | Within genes, DML were not concentrated in any part of the gene, and hyper- and hypomethylated DML were distributed alike along the gene. | **not_testable** | needs the position of each DML within its gene |  |
| C19 | V2020 Results, differential methylation; Figure 5A | DML were spread across the genome; chromosome 5 had the most DML per CpG and the most genes, without being the largest chromosome. | **not_testable** | needs DML positions and CpG counts per chromosome |  |
| C20 | V2020 Results, DML within genes; Figure 5C; Discussion | Genes holding several DML could have them in the same or in opposite directions. | **not_testable** | a per-gene test gives one direction per gene and cannot show mixed CpGs within it |  |
| C21 | V2020 Results, differential methylation; Figure 4A | In a PCA of all CpG loci with 5x coverage, the first two components explained 29.8% of sample variation (29.2% in the figure legend). The text does not say whether treatments separate. | **not_testable** | the paper states the variance explained, not a separation by treatment, so there is no direction to test; the figure itself was not read |  |
| C22 | V2020 Results, differential methylation; Figure 4B | In a PCA of the DML only, the first two components explained 57.1% of the variation. | **not_testable** | a PCA restricted to the paper's 598 DML, which are single CpGs chosen for differing |  |
| C23 | V2020 Abstract; Results, last paragraph; Figure 8 | No gene ontology category was significantly enriched (GO-MWU on each gene's smallest CpG P-value, 10% FDR), although the majority of genes with DML were involved in protein ubiquitination. | **not_testable** | needs GO annotation and an enrichment test, which are not among our results |  |
| C24 | V2020 Results, last paragraph; Discussion (biomineralization) | Four biomineralization genes held DML: calmodulin-regulated spectrin-associated protein (three hypomethylated, one hypermethylated), and EF-hand protein with calcium-binding domain, calmodulin-binding transcription activator and calmodulin-lysine N-methyltransferase (one or two hypermethylated DML each). | **pending** | the shared differential model has not been run for this study |  |
| C25 | V2020 Discussion (protein ubiquitination) | Genes involved in protein ubiquitination, including those for malate dehydrogenase, ubiquitin-protein ligase, RNA polymerase-associated protein and DNA damage-binding protein, were hypermethylated under high pCO2. | **pending** | the shared differential model has not been run for this study |  |
| C26 | V2020 Discussion (stress response) | The heat shock protein 75 kDa gene held a hypomethylated DML. | **pending** | the shared differential model has not been run for this study |  |
| C27 | V2020 Discussion (stress response) | No DML were found in genes for superoxide dismutase, cytochrome c, peroxiredoxin or NADH dehydrogenase. | **not_testable** | a claim of absence; dm_genes scores a named gene as replicated only when it is significant, so it cannot express "not differentially methylated" |  |

## Reading this

Differential results here are per gene (gene body or promoter, summed calls, DSS beta-binomial model, FDR < 0.05), on GCF_002022765.2. Papers count CpGs or regions, so counts are compared by presence, and named genes are matched by symbol or product description. This is paper replication; whether a result also holds on the other assembly is the second-assembly check (PLAN.md §4.1).
