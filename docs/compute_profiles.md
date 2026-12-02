# Compute profiles: desktop, raven, klone

**klone does the work, gannet holds the files, raven is used as little as
possible** (PLAN.md §4.4). Claim every study with `--profile klone`. Raven
mirrors FASTQ to gannet and runs no alignment. The `desktop` and `raven`
profiles still work and are kept for tests and for a study that has to run
elsewhere. Machine facts below marked with a date were recorded for White
Whale; check them before relying on them.

## Keep this project apart from White Whale

Both projects use the `whale` command and the same `WHALE_*` variables. On a
machine that also runs White Whale:

- use a separate Python environment for each project;
- set `WHALE_RAW`, `WHALE_METHYLOMES` and `WHALE_REFERENCE` for this project
  in the job script or a per-project env file, not in a shell profile that
  White Whale's jobs also read. A value exported for White Whale sends this
  project's files into its directories;
- the work directory defaults are this project's own (`.../red-whale/work` on
  klone and raven). The container image caches are shared with White Whale on
  purpose: the images are the same.

## Storage: nothing is kept on Hyak

Space on Hyak is limited. Gannet stages the inputs and keeps every output.

| Step | Where the files are |
|---|---|
| 1. `whale mirror-fastq` (raven) | FASTQ on gannet, `raw/<BioProject>/`, before the study is claimed |
| 2. `whale fetch-fastq` (klone, as a job) | one study's FASTQ copied from gannet to `$WHALE_RAW/<STUDY_ID>/` |
| 3. the run | work directory on `/gscratch/srlab`; outputs on `/gscratch/scrubbed`, waiting for upload |
| 4. `whale record-run`, once per assembly | per-sample outputs on gannet, `methylomes/<STUDY_ID>/<ACCESSION>/`; summaries committed |
| 5. by hand, after checking the upload | the study's FASTQ, work directory and outputs deleted from klone |

Stage one study at a time unless two are small enough to share the space.

### Where files live on klone

Set 2026-12-01. `config/klone.env.sh` exports these; source it in every job
script. The `klone` profile uses the same places when it was not sourced.

| What | Where | Why |
|---|---|---|
| Reference bundles and their Bismark and Salmon indexes, both assemblies | `/gscratch/srlab/$USER/red-whale/reference` | Used by every study: on the lab fileset, which is not purged |
| Nextflow work directory, `NXF_TEMP` | `/gscratch/srlab/$USER/red-whale/work`, `.../tmp` | A run dies if its work directory fills or is purged; clear it once the run is recorded |
| FASTQ staged from gannet | `/gscratch/scrubbed/$USER/red-whale/raw` | Temporary and only read; the copy of record is on gannet |
| Outputs waiting to go to gannet | `/gscratch/scrubbed/$USER/red-whale/methylomes` | Temporary: `record-run` uploads them, then they are deleted |

Scrubbed deletes files untouched for 21 days, has no backup, and its quota is
shared by every Hyak user: when it fills, writes fail for everyone. So
nothing may exist only there for long. Record and upload a run as soon as it
ends, and check `hyakstorage /gscratch/scrubbed` and `hyakstorage
/gscratch/srlab` before staging a study.

Before step 5, confirm that `record-run` reported the upload (the study is at
`summarized` for that assembly) and that the files listed in
`data/studies/<STUDY_ID>/<ACCESSION>/methylome_manifest.tsv` answer at their
URLs. `record-run` uploads CpG calls, feature tables and QC reports. It does
**not** upload deduplicated BAMs: if a SNP mask is to be called from a study,
build the mask, or copy the BAMs to gannet, before clearing it.

A study is claimed for one profile (`whale start-study --profile …`), and the
workflow runs with the matching Nextflow profile from `config/base.config`.
No config file names a path on one machine; each machine sets environment
variables instead.

| Variable | Meaning | Default |
|---|---|---|
| `WHALE_RAW` | directory holding `<STUDY_ID>/` FASTQ folders | `data/raw` |
| `WHALE_REFERENCE` | directory holding `<ASSEMBLY>/genomic.fna` etc. | `data/reference` |
| `WHALE_BISMARK_INDEX` | directory holding the cached indexes, `<ASSEMBLY>/bismark_genome/` | each assembly's reference bundle |
| `WHALE_SALMON_INDEX` | directory holding the cached `salmon_index/` (workflows/rnaseq) | the reference bundle |
| `WHALE_BOWTIE2_INDEX` | directory holding the cached `bowtie2_genome/` index ([enrichment tier](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/enrichment.md)) | the reference bundle |
| `WHALE_METHYLOMES` | where per-sample outputs are published, one folder per assembly: `<STUDY_ID>/<ASSEMBLY>/` (RNA-seq under `<STUDY_ID>/<ASSEMBLY>/rnaseq/`) | `data/methylomes` |
| `WHALE_WORKDIR` | Nextflow work directory, on fast local disk | `work` (klone: `/gscratch/srlab/$USER/red-whale/work`) |
| `WHALE_MAX_CPUS`, `WHALE_MAX_MEMORY` | local executor limits (desktop, raven) | 10 / 28 GB; 36 / 180 GB |
| `WHALE_SLURM_ACCOUNT`, `WHALE_SLURM_QUEUE` | klone: pin every task to one partition | unset: the [partition order](#choosing-a-partition) |
| `WHALE_APPTAINER_CACHEDIR` | klone (shared with White Whale: the images are the same) | `/gscratch/scrubbed/$USER/whale/apptainer-cache` |

Alternatively symlink `data/raw`, `data/methylomes` and
each `data/reference/<ACCESSION>` to the machine's drives; `start-study`
carries those links into each new worktree. Avoid exFAT and paths with spaces.

## Every machine, once

```bash
whale assemblies          # the assemblies every dataset is processed on, lead first
whale fetch-reference --assembly <ACCESSION> --rnaseq   # once for each; into $WHALE_REFERENCE/<ACCESSION>
whale fetch-reference --assembly <ACCESSION> --check    # any time: files against the recorded checksums
```

## Where FASTQ comes from, and how fast

Speed depends on the path between the machine and the source, not on the
tools. Measured 2026-10-23 (MB/s):

| Source → machine | Speed | Measured by |
|---|---|---|
| ENA HTTPS → lab Mac | ~0.09 per connection | `curl`, 30 s |
| ENA HTTPS → raven | ~0.04–1 per connection | `curl`, 30 s; [FASTQ mirror](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/fastq_mirror.md) |
| NCBI's AWS bucket (`sra-pub-run-odp`, `.sra`) → raven | ~25 | [FASTQ mirror](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/fastq_mirror.md) |
| gannet mirror → lab Mac | ~2–3 total, 4 files at once | `whale fetch-fastq`, 530 MB in 4 min |
| ENA → klone | ~12 aggregate through the proxy | AREE, October 2026 |

NCBI's bucket is the fast source, but its runs arrive as `.sra` and must be
converted (`fasterq-dump`). So the lab's FASTQ reaches studies in two steps:

1. `whale mirror-fastq` on raven pulls each backlog study from NCBI's bucket
   (ENA as fallback), converts it, verifies it and puts it on gannet, ahead
   of any claim ([FASTQ mirror](https://github.com/RobertsLab/project-white-whale/blob/69f3080/docs/fastq_mirror.md)).
2. `whale fetch-fastq` on the machine that runs the study copies the files
   from gannet, and takes from ENA only what the mirror does not have yet.

A study that is not mirrored yet is still faster to mirror on raven first
than to fetch from ENA on a desktop: Wang 2014's 36 GB is days from ENA on
the Mac.

## desktop

Lab Macs and workstations: the local executor, one Bismark alignment at a
time. Good for studies up to ~150 GB of FASTQ, and for QC, summaries and the
analysis notebooks.

```bash
export WHALE_WORKDIR=/Volumes/<fast-ssd>/whale/work
nextflow run workflows/methylation -c config/<STUDY_ID>.config -profile desktop,docker
```

## raven

The Roberts Lab server (`raven.fish.washington.edu`), inspected 2026-10-23:

| | |
|---|---|
| CPU | Intel Xeon Gold 5220R, 24 cores / 48 threads |
| Memory | 247 GB (+ 99 GB swap) |
| OS | Ubuntu 24.04 |
| Fast disk | `/home/shared/16TB_HDD_01`: 14 TB NVMe RAID0 (8 × 1.7 TB) despite its name; ~1.5 TB free. Fast, **no redundancy** |
| Bulk disk | `/home/shared/8TB_HDD_03` (3.1 TB free), `/home/shared/8TB_HDD_01` (2.1 TB free), HDD |
| Containers | **Singularity CE 3.10** (`/usr/bin/singularity`, setuid): runs local images and pulls `docker://` images. Docker needs membership of the `docker` group; the Apptainer 1.2.4 in `/home/shared/apptainer` fails on unprivileged user namespaces |
| Java / Nextflow | OpenJDK 21; **Nextflow not installed** |

The machine is shared (load ~8 of 48 when inspected), so the profile leaves
headroom: 36 CPUs and 180 GB for the run, 12 CPUs per alignment, three
alignments at once. It enables Singularity itself and defaults the work
directory and image cache to the NVMe RAID:

| Setting | Default | Override |
|---|---|---|
| work dir | `/home/shared/16TB_HDD_01/$USER/red-whale/work` | `WHALE_WORKDIR` |
| image cache | `/home/shared/16TB_HDD_01/$USER/whale/singularity-cache` | `WHALE_SINGULARITY_CACHEDIR` |
| executor limits | 36 CPUs, 180 GB | `WHALE_MAX_CPUS`, `WHALE_MAX_MEMORY` |

Keep FASTQ and published methylomes on a bulk disk, not the RAID0:

```bash
# one-time, if Nextflow is not on PATH (Java 21 is already installed)
curl -s https://get.nextflow.io | bash && mkdir -p ~/bin && mv nextflow ~/bin/

export WHALE_RAW=/home/shared/8TB_HDD_03/$USER/whale/raw
export WHALE_METHYLOMES=/home/shared/8TB_HDD_03/$USER/whale/methylomes
export WHALE_REFERENCE=/home/shared/8TB_HDD_03/$USER/whale/reference
nextflow run workflows/methylation -c config/<STUDY_ID>.config -profile raven
```

Good for studies of ~150-500 GB; the work directory needs about twice the
FASTQ size, so check `df -h /home/shared/16TB_HDD_01` before a large run. Run
long jobs inside `tmux` or `screen` so a dropped SSH session does not stop
them. Bismark 0.24.0 and BS-SNPer are also installed under `/home/shared`,
but the workflow uses its pinned containers, not those.

## klone

UW Hyak, where every study runs. Tasks start on the checkpoint partition
(preemptible, 4.5 h each) and move down the partition order below when they
fail there; Apptainer is enabled by the profile. Lessons carried from AREE
([running_on_klone.md](https://github.com/sr320/AREE/blob/main/docs/running_on_klone.md)):

- Run the Nextflow **head job** on a non-preemptible partition (`srlab`
  `cpu-g2-mem2x` first; see [Choosing a partition](#choosing-a-partition)),
  2 CPUs, 8 GB, a few days. Never on a login node.
- The head job records the run when it ends (`whale record-run`), so it needs
  `whale` on its `PATH` (`sbatch` passes on the submitting shell's
  environment) or `WHALE_CMD` set, and must be launched from the study's
  worktree, which pushes to GitHub. Uploading the methylomes needs an SSH key
  for gannet on the machine; without one the study stops at `qc_passed`.
- **Do not export `TMPDIR`** in the head job; Slurm forwards it to every task
  and into containers. Use `NXF_TEMP` for Nextflow's own temporary files.
- `/gscratch/scrubbed` deletes files untouched for 21 days and is often >97%
  full. Its quota is shared by every Hyak user, so when it fills, any write
  there fails with "Disk quota exceeded" however little you use; on
  2026-11-25 that killed the FALLET2022 and GAWRA2023 runs at 98%. Keep the
  **work directory, `NXF_TEMP` and logs on the lab fileset,
  `/gscratch/srlab`** (the profile's default work directory); staged FASTQ,
  which is only read, can stay on scrubbed. Check `hyakstorage
  /gscratch/scrubbed` and `hyakstorage /gscratch/srlab` first, and clear a
  study's work directory once its run is recorded.
- To move a run that has already started, point `WHALE_WORKDIR` at the new
  directory and relaunch with `-resume`: Nextflow reuses finished tasks
  where they are and writes only new tasks to the new directory (tested on
  klone, Nextflow 26.04).
- Read-sized intermediates go to the node's `/scr`.
- ENA downloads through the cluster proxy ran at ~12 MB/s aggregate in
  October 2026: plan ~15 h per 600 GB, as a job on a non-preemptible
  partition (the first with room, as for the head job), not `ckpt-all`.
- Select a subset of libraries with a directory of links, not a brace pattern
  in a glob.
- Put Klone-only settings (e.g. chunk size, once chunked alignment lands) in a
  run-only config passed last with `-c`, so a study config's workstation time
  limits do not override the profile.

```bash
#SBATCH --account=srlab --partition=cpu-g2-mem2x --cpus-per-task=2 --mem=8G --time=4-00:00:00
source config/klone.env.sh     # this project's directories on klone; see "Where files live on klone"
nextflow run workflows/methylation -c config/<STUDY_ID>.config -profile klone
```

Stage the FASTQ beforehand the same way, as its own job on the first
partition with room, with `--time` sized from the rate above:

```bash
#SBATCH --account=srlab --partition=cpu-g2-mem2x --cpus-per-task=2 --mem=8G --time=1-00:00:00
source config/klone.env.sh
whale fetch-fastq --mark-staged
```

### Choosing a partition

The order, set 2026-12-01 (PLAN.md §4.4). Anything that can run on
checkpoint runs there first:

| Order | Account | Partition | Use |
|---|---|---|---|
| 1 | `srlab` | `ckpt-all` | Every task that finishes in 4.5 h and can be preempted. Idle nodes across Hyak: the cheapest place to queue many tasks |
| 2 | `srlab` | `cpu-g2-mem2x` | All of the lab's share |
| 3 | `coenv` | `compute` | |
| 4 | `coenv` | `cpu-g2` | **At most 60 CPUs in use at once** |

`hyakalloc` shows what each account has, and has in use, right now. A share
is for everything running under that account and partition at once, the head
job included.

**The profile follows the order by itself.** A task is tried three times on
`ckpt-all` at 4 h 30 min. If it still fails, or keeps being preempted, the
next try goes to `cpu-g2-mem2x`, the one after to `compute`, and the last to
`cpu-g2`, each with a 48 h limit and the right `--account`. Two settings
change this, in a study config or on the command line:

| Setting | Default | Effect |
|---|---|---|
| `klone_ckpt_attempts` | 3 | Tries on checkpoint before moving on. `0` starts every task at step 2 |
| `klone_long_time` | `48h` | Time limit off checkpoint |

`WHALE_SLURM_QUEUE` and `WHALE_SLURM_ACCOUNT` pin every task to one
partition and switch the order off.

The profile cannot see how many CPUs the lab already has in use, so **the
60-CPU limit on `coenv cpu-g2` is not enforced**. It is the last step, reached
only after five failures, but check `hyakalloc` when a run gets there, and
cap `maxForks` (below) if several tasks arrive at once.

| Work | Where |
|---|---|
| FastQC, trimming, alignment, extraction: every task that finishes in 4.5 h | the profile's order, starting on `ckpt-all` |
| Nextflow head job (2 CPUs, 8 GB, days; a preempted head job stops the run) | step 2, else the next with room |
| A task known not to finish in 4.5 h | step 2, as a per-process override |
| `fetch-fastq` from gannet (on `ckpt-all` it is preempted mid-file) | step 2, else the next with room, via `sbatch`, never a login node |
| Interactive tests | `ckpt-all` via `salloc`, never a login node |

Before moving a task off `ckpt-all` for good, try splitting it so it fits
the window. Signs that a task needs to move:
`sacct -u $USER -S today --format=JobName,Partition,State,Elapsed` shows it
failing at the time limit, or being preempted again and again.

To start one process off checkpoint, put the override in a run-only config
passed after the study config, never in the study config itself. Set the
account with the partition:

```groovy
// config/<STUDY_ID>.klone.config
// nextflow run workflows/methylation -c config/<STUDY_ID>.config -c config/<STUDY_ID>.klone.config -profile klone
process {
    withName: 'BISMARK_ALIGN' {
        queue          = 'cpu-g2-mem2x'
        clusterOptions = '--account=srlab'
        time           = '24h'
        maxForks       = 2    // sized to the lab's share; the head job runs there too
    }
}
```

If `srlab cpu-g2-mem2x` is full, change `queue` and `clusterOptions` to the
next row (`compute` with `--account=coenv`, then `cpu-g2` with
`--account=coenv`, keeping `cpus x maxForks` at or under 60 there).

## Smoke test, any machine

```bash
nextflow run workflows/methylation -profile test -stub
```

runs the whole DAG on two tiny fixture samples without executing any tool.

```bash
make real-run      # nextflow run workflows/methylation -profile test,docker, then the check
```

runs every tool for real, in the pinned containers, on the same fixtures: a
30 kb synthetic genome and 1,500 bisulfite read pairs (S1) and single reads
(S2) simulated with known methylation by `tests/fixtures/make_fixtures.py`.
`tests/check_real_run.py` then checks that nearly every read maps, that
CpG methylation comes out near the simulated 83%, and that CHG/CHH stay near
0%. It takes a few minutes and needs Docker; CI runs both on every PR.
