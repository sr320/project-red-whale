.PHONY: install test lint validate stub real-run rnaseq-stub rnaseq-real-run enrichment-stub enrichment-real-run clean

install:
	pip install -e ".[dev]"

test:
	pytest -q

lint:
	ruff check src tests

validate:
	whale assemblies
	whale validate-study
	whale validate-status
	whale validate-curation

# The test profile runs two fixture assemblies, TEST and TEST2 (PLAN.md §4.1). The
# methylation and RNA-seq workflows take both in one run; a SNP mask and an
# enrichment run are for one assembly at a time.
stub:
	nextflow run workflows/pilot -profile test -stub
	nextflow run workflows/methylation -profile test -stub
	nextflow run workflows/snp_mask -profile test -stub --genome_assembly TEST
	nextflow run workflows/rnaseq -profile test -stub
	nextflow run workflows/enrichment -profile test -stub --genome_assembly TEST
	nextflow run workflows/enrichment -profile test -stub --genome_assembly TEST2

# Every real command, in Docker, on the simulated fixtures; then check the calls,
# and that the SNP mask finds C/T SNPs planted in a copy of the reference.
real-run:
	nextflow run workflows/pilot -profile test,docker
	python3 tests/check_pilot_run.py results/test/TEST2026_FIXTURE_WGBS/pilot/TEST
	nextflow run workflows/methylation -profile test,docker
	python3 tests/check_real_run.py results/test/TEST2026_FIXTURE_WGBS/TEST
	python3 tests/check_real_run.py results/test/TEST2026_FIXTURE_WGBS/TEST2
	python3 tests/plant_snps.py results/test/snp_reference
	nextflow run workflows/snp_mask -profile test,docker --genome_assembly TEST --reference_dir results/test/snp_reference
	python3 tests/plant_snps.py --check results/test/snp_reference results/test/snp_mask

# The RNA-seq workflow on its own (docs/rnaseq.md): DAG, then every tool in Docker on
# simulated stranded reads, checked against the fragments they were made from.
rnaseq-stub:
	nextflow run workflows/rnaseq -profile test -stub

rnaseq-real-run:
	nextflow run workflows/rnaseq -profile test,docker
	python3 tests/check_rnaseq_run.py results/test/TEST2026_FIXTURE_WGBS/TEST/rnaseq
	test -s results/test/TEST2026_FIXTURE_WGBS/TEST2/rnaseq/matrices/gene_tpm.tsv.gz

# The enrichment tier (MeDIP, MBD-seq; docs/enrichment.md).
enrichment-stub:
	nextflow run workflows/enrichment -profile test -stub

enrichment-real-run:
	rm -rf results/test/bowtie2_index
	nextflow run workflows/enrichment -profile test,docker --genome_assembly TEST
	python3 tests/check_enrichment_run.py results/test/TEST2026_FIXTURE_MEDIP/TEST

clean:
	rm -rf work results .nextflow .nextflow.log*
