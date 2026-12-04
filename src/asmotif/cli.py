"""Command line interface: `asmotif decomp`, `asmotif plot` and `asmotif run`."""

import argparse
import sys
from pathlib import Path

from asmotif import __version__, decompose, plot

MOTIF_HELP = "Main repeat unit (e.g. CGG); N matches any base (e.g. GCN)"


def build_parser():
    parser = argparse.ArgumentParser(
        prog="asmotif",
        description="Customizable tandem repeat decomposition and plotting tool for long-read assembly sequences",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", metavar="<command>")

    p = subparsers.add_parser(
        "decomp", help="split each repeat into units",
        description="Decompose a tandem repeat into repeat units given its motif.",
    )
    p.add_argument("fasta", type=Path, help="Input FASTA containing repeats with flanking sequence")
    p.add_argument("motif", help=MOTIF_HELP)
    p.add_argument(
        "-o", "--out_fasta", type=Path,
        help="Output FASTA of decomposed repeats with flanking sequence "
        "(default: <input stem>_decomp.fa next to the input)",
    )
    decompose.add_arguments(p)

    p = subparsers.add_parser(
        "plot", help="plot decomposed repeats as an HTML table",
        description="Plot the output of `asmotif decomp` as an HTML table.",
    )
    p.add_argument("fasta", type=Path, help="Decomposed FASTA from `asmotif decomp`")
    p.add_argument(
        "-o", "--output", type=Path,
        help="Output HTML file (default: <input stem without _decomp>.html)",
    )
    plot.add_arguments(p)

    p = subparsers.add_parser(
        "run", help="decompose, then plot",
        description="Decompose the repeats, then plot the result. Accepts all "
        "`decomp` and `plot` options.",
    )
    p.add_argument("fasta", type=Path, help="Input FASTA containing repeats with flanking sequence")
    p.add_argument("motif", help=MOTIF_HELP)
    p.add_argument(
        "-o", "--out_prefix", type=Path,
        help="Write <prefix>_decomp.fa and <prefix>.html (default: the input "
        "path without its extension)",
    )
    decompose.add_arguments(p)
    plot.add_arguments(p)

    return parser, subparsers.choices


def main(argv=None):
    parser, subparsers = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        sys.exit(0)

    if args.command == "plot":
        if args.output is None:
            args.output = plot.default_output(args.fasta)
        try:
            plot.plot_from_args(args)
        except ValueError as e:
            sys.exit(f"Error: {e}")
        return

    if args.command == "run":
        prefix = args.out_prefix or args.fasta.with_suffix("")
        args.out_fasta = prefix.with_name(prefix.name + "_decomp.fa")
        args.output = prefix.with_name(prefix.name + ".html")
    decompose.finalize_args(subparsers[args.command], args)
    decompose.decompose(args)

    if args.command == "run":
        args.fasta = args.out_fasta
        try:
            plot.plot_from_args(args)
        except ValueError as e:
            sys.exit(f"Error: {e}")
