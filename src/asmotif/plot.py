"""Plot decomposed tandem repeats as an HTML table.

Reads the FASTA written by `asmotif decomp` (one line per segment: left
flank, each repeat unit, right flank) and draws every distinct allele as a row
of colored dots, one dot per repeat unit, with the number of haplotypes that
carry it. Haplotypes are identified by the first word of their FASTA header,
whatever its format.
"""

import html
import itertools
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Tuple

GOLDEN_ANGLE = 137.508
# Palette indices whose hues are too close to their neighbours to tell apart.
SKIPPED_COLOR_INDICES = frozenset(range(5, 13))
BAR_MAX_WIDTH_PX = 65
BAR_HEIGHT_PX = 17
BAR_COLOR = "#d4b791"
EXAMPLE_HAPS = 4
CSS = """
:root { --mono: Menlo, Consolas, 'DejaVu Sans Mono', 'Liberation Mono', monospace; }
body { font-family: Arial, sans-serif; margin: 20px; }
table td { padding-right: 12px; }
table th { padding-right: 12px; font-size: 13px; }
.mono { font-family: var(--mono); }
.nowrap { white-space: nowrap; }
.legend { list-style-type: none; padding: 0; }
.legend li { margin: 5px 0; font-size: 13px; }
.dot { font-size: 20px; font-family: var(--mono); }
.more { color: black; font-family: sans-serif; font-size: 22px; letter-spacing: 2px; }
.count { height: %(bar_h)dpx; background-color: %(bar_color)s; }
""" % {"bar_h": BAR_HEIGHT_PX, "bar_color": BAR_COLOR}


class Allele(NamedTuple):
    units: Tuple[str, ...]
    flank_before: str
    flank_after: str


def read_decomposed(path: Path) -> Dict[Allele, List[str]]:
    """Read a decomposed FASTA into {allele: names of the haplotypes with it}."""
    haps_per_allele: Dict[Allele, List[str]] = defaultdict(list)
    name: Optional[str] = None
    lines: List[str] = []

    def add_record():
        if name is None:
            return
        if len(lines) < 3:
            raise ValueError(
                f"{path}: record {name} has {len(lines)} lines, expected a left "
                "flank, at least one repeat unit and a right flank; is this the "
                "output of `asmotif decomp`?"
            )
        haps_per_allele[Allele(tuple(lines[1:-1]), lines[0], lines[-1])].append(name)

    with open(path) as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                add_record()
                # The first word is the ID; decompose may append a note after it.
                name = line[1:].split()[0]
                lines = []
            else:
                lines.append(line.strip())
    add_record()
    if not haps_per_allele:
        raise ValueError(f"{path}: no records found")
    return haps_per_allele


def unit_color(i: int) -> str:
    """HSL color for palette index `i`, spaced by the golden angle so that
    consecutive indices are far apart in hue."""
    hue = i * GOLDEN_ANGLE
    lightness = (((i + 50) * GOLDEN_ANGLE) % 30) + 20
    return f"hsl({hue},100%,{lightness}%)"


def assign_unit_colors(units_by_frequency: List[str]) -> Dict[str, str]:
    palette = (
        unit_color(i) for i in itertools.count(1) if i not in SKIPPED_COLOR_INDICES
    )
    return dict(zip(units_by_frequency, palette))


def render_dots(units: Tuple[str, ...], colors: Dict[str, str],
                max_units_per_line: int, indent_ch: int) -> str:
    """One dot per unit, wrapped every `max_units_per_line` units. Continuation
    lines are indented by `indent_ch` characters to sit under the first dot."""
    dots = [
        f'<span class="dot" style="color: {colors[u]};" title="{html.escape(u)}">●</span>'
        for u in units
    ]
    lines = [
        "".join(dots[i:i + max_units_per_line])
        for i in range(0, len(dots), max_units_per_line)
    ]
    separator = (
        '<span class="more">&nbsp;...</span><br/>'
        f'<span style="display: inline-block; width: {indent_ch}ch;"></span>'
    )
    return separator.join(lines)


def legend(entries: List[Tuple[str, str, str]]) -> str:
    """Legend list from (color, symbol, label) entries."""
    items = "".join(
        f'<li class="mono nowrap"><span style="color: {color}; font-size: 16px">'
        f'{symbol}</span> {html.escape(label)}</li>'
        for color, symbol, label in entries
    )
    return f'<hr /><ul class="legend">{items}</ul>'


def plot_html(
    decomposed_fasta: Path,
    sort_by: str = "samples",
    min_haps: int = 0,
    min_repeats: int = 0,
    max_units_per_line: int = 100,
    hide_samples: bool = False,
) -> Tuple[str, Dict[str, int]]:
    """Render the alleles in `decomposed_fasta` as an HTML page.

    Returns the HTML and the number of repeat units of every haplotype
    plotted.
    """
    haps_per_allele = read_decomposed(decomposed_fasta)

    # Rank units by how often they occur across distinct alleles; the most
    # common ones get the first colors.
    unit_counts = Counter(u for allele in haps_per_allele for u in allele.units)
    colors = assign_unit_colors([u for u, _ in unit_counts.most_common()])

    if sort_by == "samples":
        alleles = sorted(
            haps_per_allele.items(), key=lambda kv: (-len(kv[1]), len(kv[0].units))
        )
    else:
        alleles = sorted(haps_per_allele.items(), key=lambda kv: len(kv[0].units))
    max_haps = max(len(haps) for _, haps in alleles)

    header = ["", "Repeats", "Haplotypes"]
    if not hide_samples:
        header.append("Example Haps")

    rows = []
    units_per_hap: Dict[str, int] = {}
    units_shown = set()
    for allele, haps in alleles:
        n_units = len(allele.units)
        if len(haps) < min_haps or n_units < min_repeats:
            continue
        units_shown.update(allele.units)
        for hap in haps:
            units_per_hap[hap] = n_units

        dots = render_dots(
            allele.units, colors, max_units_per_line, len(allele.flank_before)
        )
        cells = [
            f'<td class="mono nowrap">{html.escape(allele.flank_before)}{dots}'
            f'{html.escape(allele.flank_after)}</td>',
            f"<td>{n_units}</td>",
            f'<td><div class="count" style="width: '
            f'{len(haps) / max_haps * BAR_MAX_WIDTH_PX}px;">&nbsp;{len(haps)}</div></td>',
        ]
        if not hide_samples:
            cells.append(f"<td>{html.escape(','.join(haps[:EXAMPLE_HAPS]))}</td>")
        rows.append(f"<tr>{''.join(cells)}</tr>")

    legends = [
        legend([(colors[u], "●", u) for u, _ in unit_counts.most_common() if u in units_shown])
    ]
    page = (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="UTF-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1.0">\n'
        f"<title>asmotif repeat plot</title>\n<style>{CSS}</style>\n</head>\n<body>\n"
        '<section>\n<table style="text-align: left">\n'
        f'<tr style="font-size: 11px;">{"".join(f"<th>{h}</th>" for h in header)}</tr>\n'
        + "\n".join(rows)
        + "\n</table>\n</section>\n"
        + "\n".join(legends)
        + "\n</body>\n</html>\n"
    )
    return page, units_per_hap


def plot(
    decomposed_fasta: Path,
    output: Path,
    sort_by: str = "samples",
    min_haps: int = 0,
    min_repeats: int = 0,
    max_units_per_line: int = 100,
    hide_samples: bool = False,
    len_per_sample: Optional[Path] = None,
) -> None:
    page, units_per_hap = plot_html(
        decomposed_fasta, sort_by, min_haps, min_repeats, max_units_per_line,
        hide_samples,
    )
    output.write_text(page)
    print(f"Plotted {len(units_per_hap)} haplotypes to {output}")

    if len_per_sample:
        with open(len_per_sample, "w") as f:
            f.write("haplotype\trepeat_units\n")
            for hap, n_units in sorted(
                units_per_hap.items(), key=lambda kv: kv[1], reverse=True
            ):
                f.write(f"{hap}\t{n_units}\n")
        print(f"Wrote repeat units per haplotype to {len_per_sample}")


def add_arguments(parser):
    """Add the plotting options (everything except the input and output paths)
    to `parser`."""
    parser.add_argument(
        "-s", "--sort_by", choices=["samples", "repeats"], default="samples",
        help="Sort alleles by the number of haplotypes they occur in, or by "
        "number of repeat units (default: samples)",
    )
    parser.add_argument(
        "--min_haps", type=int, default=0,
        help="Only plot alleles that occur in at least this many haplotypes",
    )
    parser.add_argument(
        "--min_repeats", type=int, default=0,
        help="Only plot alleles with at least this many repeat units",
    )
    parser.add_argument(
        "--max_units_per_line", type=int, default=100,
        help="Break alleles with more repeat units than this over several "
        "lines (default: 100)",
    )
    parser.add_argument(
        "--hide_samples", action="store_true",
        help="Do not list example haplotype names in the table",
    )
    parser.add_argument(
        "--len_per_sample", type=Path,
        help="Also write a TSV with the number of repeat units of every haplotype",
    )


def default_output(decomposed_fasta: Path) -> Path:
    stem = decomposed_fasta.stem
    if stem.endswith("_decomp"):
        stem = stem[: -len("_decomp")]
    return decomposed_fasta.with_name(stem + ".html")


def plot_from_args(args) -> None:
    if args.min_haps < 0 or args.min_repeats < 0:
        raise SystemExit("Error: --min_haps and --min_repeats must be >= 0")
    if args.max_units_per_line < 1:
        raise SystemExit("Error: --max_units_per_line must be >= 1")
    plot(
        args.fasta, args.output, args.sort_by, args.min_haps, args.min_repeats,
        args.max_units_per_line, args.hide_samples, args.len_per_sample,
    )
