# Adding a study

1. **Pick it from the backlog.** `whale backlog` lists every known public
   *C. virginica* methylation BioProject and whether it is free. A study not in
   the backlog: add it to `registry/backlog.tsv` in a small PR to `main` first.
2. **Name it.** `FIRSTAUTHOR<YEAR>_<TOPIC>[_<CHEMISTRY>]`, e.g.
   `WANG2020_TIDAL_HEAT_WGBS`. If AREE has registered the same deposit, reuse
   its `study_id` and set `aree_study_id`.
3. **Claim it** for the machine that will run it (see
   [running studies on several machines](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/running_studies_on_several_machines.md)):

   ```bash
   whale start-study --accession <PRJ…> --study-id <STUDY_ID> --profile <desktop|raven|klone>
   ```

   A study already registered on `main` (the eight from the first sweep) is
   claimed the same way and keeps its YAML; it is free until it has a
   `status.yaml`.
4. **Fill the YAML** in the new worktree, from the deposit first (ENA/SRA run
   and BioSample metadata) and the paper second. Leave anything neither states
   as `null`. Record pooling, shared BioSamples, confounded designs and missing
   spike-ins as quality flags. Iterate with

   ```bash
   whale validate-study registry/studies/<STUDY_ID>.yaml
   ```

   until it is clean, then `--strict`.
5. **Generate the sample sheet and FASTQ manifest** from ENA, never by hand.
   First see what the submitters deposited:

   ```bash
   whale fetch-samplesheet --bioproject <PRJ…> --show-attributes
   ```

   then name the attributes that define the groups, in order:

   ```bash
   whale fetch-samplesheet --bioproject PRJNA682817 \
     --condition-attribute ploidy --condition-attribute water_pH \
     --attribute replicate --attribute tissue
   ```

   This writes `samplesheet.tsv` (the columns the workflow reads:
   `sample_id`, `run_accession`, `fastq_1`, `fastq_2`, plus the design),
   `fastq_manifest.tsv` (URLs with ENA's MD5s) and `ena_provenance.json` into
   `data/studies/<STUDY_ID>/`; inside a study worktree `--study` is taken from
   the branch. It keeps only methylation runs (Bisulfite-Seq, MeDIP-Seq,
   MBD-Seq, MRE-Seq) unless `--library-strategy` says otherwise, refuses runs
   that are not the taxid in `config/species.yaml`, and reports, without keeping, any other runs in
   the project: often the paired RNA-seq, which goes under `paired_rnaseq`.
   Its summary prints the numbers for `samples.n_runs`, `samples.n_libraries`
   and `data_availability.fastq_size_gb`, and warns when a quality flag is
   probably needed (`shared_biosample`, `low_replication`).

   When the design is not in the BioSample attributes:
   - in a run-level string (`library_name`, `experiment_title`): add
     `--label-field library_name --label-pattern '<regex with named groups>'`
     and use the group names as condition attributes;
   - only in the authors' own table: commit it under `data/studies/<STUDY_ID>/`
     and add `--design-table <tsv> --design-join <attribute> --design-source <url>`;
     add the `design_from_paper` quality flag.

   When the deposit files this species' reads under another taxon (gut tissue
   under a metagenome, say), `fetch-samplesheet` refuses the runs. Check from
   the deposit or paper that the animals are the right species, then name the
   exception in the study YAML, with the `deposited_under_other_taxon` flag:

   ```yaml
   data_availability:
     taxon_exception:
       bioproject: PRJ…
       taxid: <the taxid the runs are filed under>
       reason: <how the species is known>
   ```

   It covers that BioProject and taxid in that study only, and is written to
   `ena_provenance.json`.

   With the YAML valid and these three files committed,
   `whale set-status --stage registered`.
6. **Stage FASTQ** with

   ```bash
   whale fetch-fastq --dry-run        # what is verified already, what is left, free space
   whale fetch-fastq --mark-staged    # download, verify, record, and move to fastq_staged
   ```

   It reads `data/studies/<STUDY_ID>/fastq_manifest.tsv` and writes into
   `$WHALE_RAW/<STUDY_ID>/`. Files already mirrored on gannet
   (`whale mirror-fastq`, [FASTQ mirror](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/fastq_mirror.md)) are copied from
   there and checked against the mirror ledger's MD5; the rest come from ENA
   and are checked against ENA's. (Copies converted from NCBI's `.sra` hold
   the same reads as ENA's files but different bytes, so the two MD5s differ.)
   A mirror copy that fails falls back to ENA. Each file downloads to
   `<name>.part` and resumes from where it stopped (re-run the same command
   after an interruption); a mismatch deletes it. Verified files get a
   `<name>.md5` sidecar so re-runs skip them, and are listed in
   `data/studies/<STUDY_ID>/fastq_staged.tsv` with their source, ENA's MD5,
   the machine and the date (committed). `--jobs` sets parallel downloads
   (default 2), `--run` limits it to some runs, `--source ena|mirror` forces
   one source. It refuses to start if free space is short, and refuses a
   second downloader into the same directory. On klone, run it as an
   `sbatch` job on the first non-preemptible partition with room, not on
   `ckpt-all` and not on a login node
   ([choosing a partition](compute_profiles.md#choosing-a-partition)).

   If a study is not mirrored yet, mirror it from raven first
   (`whale mirror-fastq --accession <PRJ…>`): ENA is slow from most machines
   ([speeds](compute_profiles.md#where-fastq-comes-from-and-how-fast)).
7. **Set `chemistry`** in `config/<STUDY_ID>.config` to match the YAML
   (`start-study` writes it as `null`; `whale validate-study` fails while a
   filled-in YAML and its config disagree) and
   run the workflow with the profile you claimed, from the study's worktree
   (`workflows/methylation`; MeDIP and MBD studies use `workflows/enrichment`,
   see [enrichment tier](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/enrichment.md)),
   with `whale` on the head job's `PATH` (or `WHALE_CMD` set to it).
   On a desktop or raven, `whale fetch-fastq --launch` does steps 6 and 7 in
   one go: it stages and marks the FASTQ as in step 6, then starts
   `nextflow run` for the claimed profile in the foreground (run it under
   `tmux` or `screen`), and exits with the run's status. It checks that it
   is in the study's worktree, that `nextflow` is on `PATH`, that the config
   sets the YAML's `chemistry` and that every file will be staged (no
   `--run`) before it downloads anything. On klone, submit the run as an `sbatch` head job
   instead ([compute profiles](compute_profiles.md)).

   **Run the pilot step first.** A full run will not start until the study
   has `data/studies/<STUDY_ID>/pilot.yaml`. With the FASTQ staged and
   `chemistry` set:

   ```bash
   nextflow run workflows/pilot -c config/<STUDY_ID>.config -profile <profile>
   ```

   It takes a million reads from each of two libraries (`--pilot_samples`
   names others, or `all`), aligns each slice to the lead assembly as a
   directional, a non-directional and a PBAT library, and writes
   `pilot.tsv`, `pilot_mbias.tsv` and `pilot.json` to
   `<WHALE_METHYLOMES>/<STUDY_ID>/pilot/<ASSEMBLY>/`. `pilot.tsv` has each
   mode's mapping rate and the strands the alignments came from;
   `pilot.json` ends with a suggestion and its reasons. Read them, then

   ```bash
   whale record-pilot --results <WHALE_METHYLOMES>/<STUDY_ID>/pilot/<ASSEMBLY>
   ```

   writes `pilot.yaml` with the suggestion (`--library-type`, `--trim-args`,
   `--swap-mates` and `--note` record a different choice) and prints the
   lines the study config needs. Commit the pilot files and the config
   together. If it suggested clipping, add it and run the pilot again to see
   the read ends flat. The full run checks its `bismark_align_args` mode,
   `trim_args` and `swap_mates` against `pilot.yaml` and stops if they
   differ.

   What the pilot is looking for: the library kit is rarely in the deposit,
   and two kinds need a setting in the study config.
   - *Non-directional* (Zymo Pico Methyl-Seq and similar). FastQC's per-base
     content shows read 1 with as much C as G (~9% each); a directional
     library has under 1% C in read 1. Directional mode maps only half of
     such a library's pairs (ROBERTS2022: 30%). Add `--non_directional` to
     `bismark_align_args`.
   - *A synthetic tail on read 2* (adaptase-based kits). The M-bias table
     (`<sample>.dedup.M-bias.txt`) shows the first ~15 positions of read 2
     highly methylated in CpG **and** CHH context, and non-CpG methylation
     of 2-4% that looks like poor conversion (WANG2023). Clip it with
     `trim_args` (`--clip_r2 18 --three_prime_clip_r1 18`); do not lower
     `qc_min_conversion` for it.

   The gate's thresholds depend on the chemistry (`qcGate()` in
   `workflows/methylation/main.nf`). `mbd_bs` has its own conversion (97.5%)
   and CpG (500,000 at >=5x) thresholds, provisional since 2026-12-02, and
   `epigbs` its own CpG threshold (100,000 at >=5x), provisional since
   2026-12-07: each was set after one study and is to be reviewed when a
   second has run. A
   `qc_min_*` value in a study config overrides the chemistry's; say why in
   the study's curation notes.

   - *Unconverted reads* (ROBERTS2018). Non-CpG methylation far above the
     1-2% of a converted library in every mode of `pilot.tsv` (ROBERTS2018:
     CHH 23-72%), with CpG methylation pushed up with it, means part of the
     DNA was never bisulfite-converted. Set `filter_non_conversion = true` in
     the study config (Bismark's `filter_non_conversion`, `--threshold 3` by
     default, `non_conversion_args` to change it) and run the pilot again:
     it then judges the library type on converted reads only. The full run
     filters after deduplication, and `qc_summary.tsv` reports the share
     removed (`non_conversion_removed_pct`). Say why in the curation notes.

   Every paired library also reads low at the first two bases of read 2
   (end repair); the workflow leaves them out of the calls
   (`params.ignore_r2 = 2`).
8. **Nothing to record by hand.** A run aligns to every assembly in
   `config/species.yaml` (reads are trimmed once), or to the ones named with
   `--genome_assembly`, and writes each assembly's outputs to
   `<WHALE_METHYLOMES>/<STUDY_ID>/<ACCESSION>/`. When it succeeds it calls
   `whale record-run` once per assembly, lead first. Each call commits
   `qc_summary.tsv`, `run_manifest.json`, `methylome_manifest.tsv`,
   `study_summary.yaml` and the gene x sample matrices (`genes/`) under
   `data/studies/<STUDY_ID>/<ACCESSION>/`, uploads that assembly's per-sample
   methylomes to the data host, and records how far the assembly got under
   `assemblies` in `status.yaml`. Only the lead assembly's run moves the
   study's own stage through `aligned`, `called`, `qc_passed` and
   `summarized`, pushes, and marks the PR ready (where the `gh` CLI is
   installed; raven has none, so mark a raven study's PR ready from another machine). The dashboard shows the
   study's finding from `study_summary.yaml` within three hours. If the
   upload failed (the machine has no key for gannet), the study stops at
   `qc_passed`; run `whale record-run --results <WHALE_METHYLOMES>/<STUDY_ID>/<ACCESSION>`
   from a machine that can reach the host, or again once the key is in place.
   Then work through the PR checklist.
