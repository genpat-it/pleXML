#!/usr/bin/env python3

"""
PleXML: build PacBio dataset's parent XML from LongPlex per-sample XMLs (requires Python 3.10+).

Creates a new combined parent XML with enriched child XMLs. Does not read or alter the BAMs.
Counts and BAM/index membership come from the sample XMLs, while collection metadata comes from a native PacBio source XML.
"""

import argparse
import sys
from pathlib import Path

# ADD 'AS' KEYWORD AND ALIAS FOR THESE IMPORTS
import module_classes
import module_constants
import module_utils


def main(argv=None):
	tool_version = f"{module_constants.TOOL_NAME} {module_constants.VERSION}"
	parser = argparse.ArgumentParser(prog=module_constants.TOOL_NAME, description=__doc__)
	parser.add_argument("--version", action="version", version=tool_version)
	parser.add_argument("--source-xml", type=Path, help="Native per-pool XML supplying original collection metadata")
	parser.add_argument("--pool-id", help="Pool identifier, e.g. bc2010")
	inputs = parser.add_mutually_exclusive_group()
	inputs.add_argument("--sample-xmls", type=Path, nargs="+", help="LongPlex per-sample XML files")
	inputs.add_argument("--samples-json", type=Path, help='JSON containing {"samples": [{"sample_id": "...", "xml": "..."}]}')
	parser.add_argument("--output-dir", type=Path, help="New or empty destination directory")
	parser.add_argument("--name", help="Combined dataset display name (default: <pool-id> (combined))")
	parser.add_argument("--barcode-map", type=Path, help="Optional complete CSV sample_id,barcode_name; only genuine secondary barcodes")
	parser.add_argument("--check-files", action="store_true", help="Also require local BAM/index/supplemental files to exist")
	parser.add_argument("--validate", type=Path, metavar="BUNDLE", help="Validate an existing output bundle without changing it")
	args = parser.parse_args(argv)
	try:
		if args.validate:
			if args.source_xml or args.pool_id or args.sample_xmls or args.samples_json or args.output_dir or args.name or args.barcode_map:
				parser.error("--validate is used alone, optionally with --check-files")
			result = module_utils.validate_bundle(args.validate, args.check_files)
			print(f"{tool_version}: Validated {len(result['samples'])} samples and parent/child links: {args.validate}")
		else:
			if not args.source_xml or not args.pool_id or not args.output_dir or not (args.sample_xmls or args.samples_json):
				parser.error("Building requires --source-xml, --pool-id, --output-dir and a sample input option")
			result = module_utils.build_dataset(args.source_xml, args.pool_id, args.output_dir,
								   args.sample_xmls, args.samples_json, args.name, args.barcode_map, args.check_files)
			print(f"{tool_version}: Built {len(result['samples'])} samples; {result['parent']['num_records']:,} reads; "
				  f"{result['parent']['total_length']:,} bases")
			print(f"Parent XML: {args.output_dir.resolve() / result['parent']['xml']}")
			if not args.barcode_map:
				print("Biological sample names included; no secondary barcode assignments were invented.")
	except (module_classes.DatasetError, OSError, KeyError, TypeError) as exc:
		print(f"{tool_version}: ERROR: {exc}", file=sys.stderr)
		return 2
	return 0


if __name__ == "__main__":
	raise SystemExit(main())
