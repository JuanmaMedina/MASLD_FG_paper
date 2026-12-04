#!/usr/bin/env python3
"""Extract selected records from a FASTA file.

Requested identifiers must match the complete FASTA header exactly. The leading
'>' is optional in the request list or on the command line.
"""

import argparse
import gzip
import sys
import textwrap


def open_text(filename, mode="r"):
    """Open a plain-text or gzip-compressed text file."""
    filename = str(filename)
    if filename.lower().endswith(".gz"):
        return gzip.open(filename, mode + "t", encoding="utf-8", newline="")
    return open(filename, mode, encoding="utf-8", newline="")


def normalise_header(value):
    """Return a requested FASTA header with exactly one leading '>'."""
    value = value.strip()
    if not value:
        return None
    if not value.startswith(">"):
        value = ">" + value
    return value


def read_requested_headers(list_file=None, records=None):
    """Read and normalise the requested FASTA headers."""
    if list_file is not None:
        with open_text(list_file) as handle:
            raw_headers = [line.rstrip("\r\n") for line in handle]
    else:
        raw_headers = records or []

    headers = [normalise_header(header) for header in raw_headers]
    headers = [header for header in headers if header is not None]
    if not headers:
        raise ValueError("The list of requested FASTA records is empty.")
    return headers


def iter_fasta_records(handle):
    """Yield (header, original_header_line, sequence_lines) from a FASTA file."""
    header = None
    header_line = None
    sequence_lines = []

    for line in handle:
        if line.startswith(">"):
            if header_line is not None:
                yield header, header_line, sequence_lines
            header = line.rstrip("\r\n")
            header_line = line
            sequence_lines = []
        elif header_line is not None:
            sequence_lines.append(line)

    if header_line is not None:
        yield header, header_line, sequence_lines


def write_record(handle, header_line, sequence_lines):
    handle.write(header_line)
    handle.writelines(sequence_lines)


def report_results(requested, matched_headers, output_count, output_name, to_stdout):
    """Print a concise summary without contaminating FASTA written to stdout."""
    report_stream = sys.stderr if to_stdout else sys.stdout
    missing = [header for header in requested if header not in matched_headers]
    found_requested = len(requested) - len(missing)

    if found_requested == 0:
        print("No sequences found", file=report_stream)
    else:
        print(
            "Found {} of {} requested sequence(s).".format(
                found_requested, len(requested)
            ),
            file=report_stream,
        )
        if missing:
            print("Could not find {} requested sequence(s):".format(len(missing)), file=report_stream)
            for header in missing:
                print(header, file=report_stream)

    if not to_stdout:
        print("{} sequence record(s) written to: {}".format(output_count, output_name), file=report_stream)


def build_parser():
    description = (
        "Retrieve selected FASTA records from a FASTA file. Requested records "
        "must match the complete FASTA header exactly."
    )
    epilog = textwrap.dedent(
        """\
        Records can be specified using a list file (--list/-l) or individually
        on the command line (--records/-r). The leading '>' is optional.

        Example list file:
            sequence1
            sequence2
            sequence3

        Examples:
            python3 faSomeRecords.py -f all_sequences.fasta -l targets.txt
            python3 faSomeRecords.py -f all_sequences.fasta -r sequence1 sequence2 --keep
        """
    )

    parser = argparse.ArgumentParser(
        prog="faSomeRecords.py",
        formatter_class=argparse.RawTextHelpFormatter,
        description=description,
        epilog=epilog,
    )
    parser.add_argument(
        "--fasta", "-f", metavar="FASTA_FILE", required=True,
        help="FASTA file containing the sequences (plain text or .gz).",
    )

    request_group = parser.add_mutually_exclusive_group(required=True)
    request_group.add_argument(
        "--list", "-l", metavar="LIST", type=str,
        help="File containing one exact FASTA header per line.",
    )
    request_group.add_argument(
        "--records", "-r", metavar="RECORD", nargs="+", type=str,
        help="One or more exact FASTA headers.",
    )

    parser.add_argument(
        "--outfile", "-o", default="records.fasta", metavar="FILE",
        help="Output file (default: %(default)s). A .gz suffix creates compressed output.",
    )
    parser.add_argument(
        "--stdout", "-s", action="store_true",
        help="Write FASTA records to standard output.",
    )
    parser.add_argument(
        "--keep", "-k", action="store_true",
        help="Preserve the order of records in the request list (uses memory to store matches).",
    )
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    try:
        requested = read_requested_headers(args.list, args.records)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    requested_set = set(requested)
    matched_headers = set()
    output_count = 0

    try:
        with open_text(args.fasta) as fasta_handle:
            if args.keep:
                # Store only requested records, then write them in request order.
                stored_records = {}
                for header, header_line, sequence_lines in iter_fasta_records(fasta_handle):
                    if header in requested_set:
                        stored_records[header] = (header_line, sequence_lines)
                        matched_headers.add(header)

                output_handle = sys.stdout if args.stdout else open_text(args.outfile, "w")
                try:
                    for header in requested:
                        record = stored_records.get(header)
                        if record is not None:
                            write_record(output_handle, record[0], record[1])
                            output_count += 1
                finally:
                    if not args.stdout:
                        output_handle.close()

            else:
                output_handle = sys.stdout if args.stdout else open_text(args.outfile, "w")
                try:
                    for header, header_line, sequence_lines in iter_fasta_records(fasta_handle):
                        if header in requested_set:
                            write_record(output_handle, header_line, sequence_lines)
                            matched_headers.add(header)
                            output_count += 1
                finally:
                    if not args.stdout:
                        output_handle.close()

    except OSError as error:
        parser.error(str(error))

    report_results(
        requested=requested,
        matched_headers=matched_headers,
        output_count=output_count,
        output_name=args.outfile,
        to_stdout=args.stdout,
    )


if __name__ == "__main__":
    main()
