#!/usr/bin/env bash

# Globals
regex='.+\.hifi_reads\.bc[0-9]{4}\.bam$'
header='pool_ID,pool_path,i7_barcode,i5_barcode'

# Parse args
eval set -- "$(getopt -o s:p: -l set:,path: -- "$@")"
while [ "$1" != -- ]; do
    case "$1" in
        -s|--set) VALUE=$2; shift 2 ;;
        -p|--path) INPATH=$2; shift 2 ;;
    esac
done

[[ "$VALUE" =~ ^[1-3]$ ]] || { echo "Error: --set must be 1, 2, or 3" >&2; exit 1; }

mapfile -d '' fpaths < <(find /mnt/bioceph/pacbio/vega/r21235_20260519_163302/1_A01/hifi_reads/ -iname '*.bam' -print0)

# set
setn="set${VALUE}"
i7=$(find LongPlex/barcodes/ -iname "*_${setn}_i7_trimmed_adapters.fa")
i5=$(find LongPlex/barcodes/ -iname "*_${setn}_i5_trimmed_adapters.fa")

echo "${header}"

# pool IDs
for i in ${fpaths[@]}; do
    if [[ ${i} =~ ${regex} ]]; then
        noext=${i%.bam};
        poolid=${noext##*.};
        echo "${poolid},${i},${i7},${i5}";
    fi
done
