#!/usr/bin/env bash
# Red Whale pilot step: take a slice of each FASTQ of one library and report
# its base composition.
#
#   pilot_subsample.sh <sample_id> <n_reads> <skip_reads> <fastq_1> [<fastq_2>]
#
# Writes pilot_<sample_id>_<1|2>.fastq.gz (reads skip+1 .. skip+n of each
# file, so mates stay paired) and <sample_id>.base_composition.tsv. The start
# of a FASTQ comes from the edge of the flow cell, hence the skip; a file
# with no reads past the skip is sliced from its first read instead.
#
# Base composition is the quickest sign of the library type: in a directional
# bisulfite library read 1 has almost no C (and read 2 almost no G); with
# mates swapped it is the other way round; a non-directional library has
# about as much C as G in both.
set -eu

sample_id=$1; n_reads=$2; skip=$3; shift 3

slice() {   # slice <fastq.gz> <skip_reads> <out.fastq.gz>
    # gzip is cut off when awk has its reads: its complaint is expected.
    (gzip -cd "$1" 2>/dev/null || true) \
        | awk -v s=$(( $2 * 4 )) -v e=$(( ($2 + n_reads) * 4 )) 'NR > e { exit } NR > s' \
        | gzip > "$3"
}

printf 'sample_id\tread\tbases\tpct_A\tpct_C\tpct_G\tpct_T\n' > "${sample_id}.base_composition.tsv"
i=1
for fq in "$@"; do
    out="pilot_${sample_id}_${i}.fastq.gz"
    slice "$fq" "$skip" "$out"
    if [ "$(gzip -cd "$out" | head -n 4 | wc -l)" -lt 4 ]; then
        slice "$fq" 0 "$out"
    fi
    if [ "$(gzip -cd "$out" | head -n 4 | wc -l)" -lt 4 ]; then
        echo "pilot_subsample.sh: no reads in $fq" >&2
        exit 1
    fi
    gzip -cd "$out" | awk -v sid="$sample_id" -v read="$i" '
        NR % 4 == 2 {
            x = toupper($0)
            a += gsub(/A/, "", x); c += gsub(/C/, "", x); g += gsub(/G/, "", x); t += gsub(/T/, "", x)
        }
        END {
            n = a + c + g + t
            if (n == 0) n = 1
            printf "%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\n", sid, read, a + c + g + t, 100*a/n, 100*c/n, 100*g/n, 100*t/n
        }' >> "${sample_id}.base_composition.tsv"
    i=$(( i + 1 ))
done
