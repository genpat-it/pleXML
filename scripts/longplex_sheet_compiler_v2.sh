#!/usr/bin/env bash
# Python's standard library handles CSV quoting and portable directory traversal.
exec python3 - "$@" <<'PYTHON'
import argparse
import csv
import os
from pathlib import Path
import re
import sys


BAM = re.compile(r".+\.hifi_reads\.(bc[0-9]{4})\.bam")
ADAPTER = re.compile(
    r"(?:.*_)?set([0-9]+)_(i[75])_trimmed_adapters\.(?:fa|fasta)", re.IGNORECASE
)


def raise_walk_error(error):
    raise error


def matching_files(directory, pattern):
    for root, _, names in os.walk(directory, onerror=raise_walk_error):
        for name in names:
            match = pattern.fullmatch(name)
            if match:
                path = Path(root, name)
                if path.is_file():
                    yield path, match


def find_adapters(directory, selected_set):
    sets = {}
    for path, match in matching_files(directory, ADAPTER):
        set_id, index = match.groups()
        sets.setdefault(set_id, {}).setdefault(index.lower(), []).append(path)

    if selected_set is None:
        if not sets:
            raise ValueError(f"No barcode sets found in {directory}. Check --barcode-dir.")
        if len(sets) > 1:
            choices = ", ".join(sorted(sets, key=int))
            raise ValueError(f"Multiple barcode sets found in {directory}. Choose --set from {choices}.")
        selected_set = next(iter(sets))
    if selected_set not in sets:
        raise ValueError(f"Barcode set {selected_set} was not found in {directory}.")

    adapters = sets[selected_set]
    for index in ("i7", "i5"):
        paths = adapters.get(index, [])
        if not paths:
            raise ValueError(f"Missing {index} adapter for set {selected_set} in {directory}.")
        if len(paths) > 1:
            matches = ", ".join(str(path) for path in sorted(paths))
            raise ValueError(f"Multiple {index} adapters for set {selected_set}: {matches}")
    return adapters["i7"][0], adapters["i5"][0]


def main():
    parser = argparse.ArgumentParser(
        prog="longplex_sheet_compiler_v2.sh",
        description="Write one CSV row per *.hifi_reads.bcNNNN.bam file to stdout.",
    )
    parser.add_argument("-p", "--path", type=Path, default=Path.cwd(), metavar="DIR",
                        help="search DIR recursively for pool BAMs (default: current directory)")
    parser.add_argument("-b", "--barcode-dir", type=Path, metavar="DIR",
                        help="search DIR recursively for setN_i7/i5_trimmed_adapters.fa or .fasta "
                             "(default: ./LongPlex/barcodes if present, otherwise --path)")
    parser.add_argument("-s", "--set", metavar="N",
                        help="barcode set number (automatic when only one set is present)")
    args = parser.parse_args()
    try:
        run_dir = args.path.resolve()
        barcode_dir = args.barcode_dir
        if barcode_dir is None:
            conventional_dir = Path.cwd() / "LongPlex" / "barcodes"
            barcode_dir = conventional_dir if conventional_dir.is_dir() else run_dir
        barcode_dir = barcode_dir.resolve()
        for directory in (run_dir, barcode_dir):
            if not directory.is_dir():
                raise ValueError(f"Directory does not exist or is not a directory: {directory}")

        pools = sorted((path, match[1]) for path, match in matching_files(run_dir, BAM))
        if not pools:
            raise ValueError(f"No *.hifi_reads.bcNNNN.bam files found in {run_dir}.")
        i7, i5 = find_adapters(barcode_dir, args.set)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")

    writer = csv.writer(sys.stdout)
    writer.writerow(("pool_ID", "pool_path", "i7_barcode", "i5_barcode"))
    for path, pool_id in pools:
        writer.writerow((pool_id, path, i7, i5))


main()
PYTHON
