#!/usr/bin/env python3

'''
PleXML: build PacBio dataset's parent XML from LongPlex per-sample XMLs (requires Python 3.10+).

Creates a new combined parent XML with enriched child XMLs. Does not read or alter the BAMs.
Counts and BAM/index membership come from the sample XMLs, while collection metadata comes from a native PacBio source XML.
'''

import argparse
import sys
from pathlib import Path

# ADD 'AS' KEYWORD AND ALIAS FOR THESE IMPORTS
import module_classes
import module_constants
import module_utils
import module_validate


def main(argv: list[str] | None = None) -> int:

	tool_version = f'{module_constants.TOOL_NAME} {module_constants.VERSION}'

	### CLI ###
	###########
	parser = argparse.ArgumentParser(prog=module_constants.TOOL_NAME, description=__doc__)

	parser.add_argument('-v', '--version', action='version', version=tool_version)
	commands = parser.add_subparsers(dest='command', required=True)

	# subcommand: build
	build = commands.add_parser('build', help='Build a linked dataset bundle')
	build.add_argument('-s', '--source-xml', type=Path, required=True, help='Native per-pool XML supplying original metadata for the collection')
	build.add_argument('-p', '--pool-id', required=True, help='Pool identifier / PacBio barcode, e.g. bc2010')

	inputs = build.add_mutually_exclusive_group(required=True)
	inputs.add_argument('-x', '--sample-xmls', type=Path, nargs='+', help='LongPlex per-sample XML files')
	inputs.add_argument('-j', '--samples-json', type=Path, help="JSON containing: {'samples': [{'sample_id': '...', 'xml': '...'}]}")
	build.add_argument('-o', '--output-dir', type=Path, required=True, help='New or empty destination directory')
	build.add_argument('-n', '--name', help='Combined dataset display name (default: <pool-id> (combined))')
	build.add_argument('-b', '--barcode-map', type=Path, help='CSV or TSV with sample_id and barcode_name columns covering every sample')
	build.add_argument('-c', '--check-files', action='store_true', help='Also require local BAM/index/supplemental files to exist')

	# subcommand: validate
	validate = commands.add_parser('validate', help='Validate an existing output bundle')
	validate.add_argument('bundle', type=Path, metavar='BUNDLE', help='Path to the output bundle')
	validate.add_argument('-c', '--check-files', action='store_true', help='Also require local BAM/index/supplemental files to exist')

	args = parser.parse_args(argv)


	### MAIN ###
	############
	try:

		if args.command == 'validate':
			result = module_validate.validate_bundle(args.bundle, args.check_files)
			print(f"{tool_version}: validated {len(result['samples'])} samples and parent/child links: {args.bundle}")
		else:
			result = module_utils.build_dataset(args.source_xml,
												args.pool_id,
												args.output_dir,
												args.sample_xmls,
												args.samples_json,
												args.name,
												args.barcode_map,
												args.check_files)


			print(f"{tool_version}: Built {len(result['samples'])} samples; {result['parent']['num_records']:,} reads; "
				  f"{result['parent']['total_length']:,} bases")
			print(f"Parent XML: {args.output_dir.resolve() / result['parent']['xml']}")
			if not args.barcode_map:
				print('Biological sample names included; no secondary barcode assignments were invented.')
	except (module_classes.DatasetError, OSError, KeyError, TypeError) as e:
		print(f'{tool_version}: ERROR: {e}', file=sys.stderr)
		return 2
	return 0


### MAIN GUARD ###
##################

if __name__ == '__main__':
	raise SystemExit(main())
