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

# Nextflow comes from a conda environment on srlab (with its own Java), made
# once with:
#     mamba create -y -p /gscratch/srlab/$USER/red-whale/nxf -c conda-forge -c bioconda nextflow
# NXF_VER pins the version the workflows were tested on, whatever conda
# installed; NXF_HOME keeps Nextflow's downloads off the home quota.
export NXF_HOME="/gscratch/srlab/${USER}/red-whale/nxf_home"
export NXF_VER="26.04.6"
case ":${PATH}:" in
    *":/gscratch/srlab/${USER}/red-whale/nxf/bin:"*) ;;
    *) export PATH="/gscratch/srlab/${USER}/red-whale/nxf/bin:${PATH}" ;;
esac

mkdir -p "$WHALE_REFERENCE" "$WHALE_WORKDIR" "$WHALE_RAW" "$WHALE_METHYLOMES" "$NXF_TEMP" "$NXF_HOME"
