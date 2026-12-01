# Where this project's files live on klone (UW Hyak). Source this in every
# job script and login shell that runs `whale` or Nextflow for Red Whale:
#
#     source config/klone.env.sh
#
# Set 2026-12-01 (PLAN.md §4.4):
#   /gscratch/srlab     files used again and again: reference genomes and their
#                       indexes, the Nextflow work directory
#   /gscratch/scrubbed  files on their way somewhere else: FASTQ staged from
#                       gannet, and outputs waiting to be uploaded to gannet.
#                       Scrubbed deletes files untouched for 21 days and has
#                       no backup, so nothing may live only there.
#
# These paths are this project's own. White Whale uses the same WHALE_*
# variable names, so do not put them in a shell profile its jobs also read.

export WHALE_REFERENCE="/gscratch/srlab/${USER}/red-whale/reference"
export WHALE_WORKDIR="/gscratch/srlab/${USER}/red-whale/work"
export WHALE_RAW="/gscratch/scrubbed/${USER}/red-whale/raw"
export WHALE_METHYLOMES="/gscratch/scrubbed/${USER}/red-whale/methylomes"
export WHALE_APPTAINER_CACHEDIR="/gscratch/scrubbed/${USER}/whale/apptainer-cache"   # shared with White Whale: same images
export NXF_TEMP="/gscratch/srlab/${USER}/red-whale/tmp"

mkdir -p "$WHALE_REFERENCE" "$WHALE_WORKDIR" "$WHALE_RAW" "$WHALE_METHYLOMES" "$NXF_TEMP"
