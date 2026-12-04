#!/usr/bin/env python3
"""Decompose tandem repeats into individual repeat units given a motif.

For every sequence in the input FASTA the repeat tract is located by scanning
for motif-like windows, trimmed, and then split into units by dynamic
programming. The DP chooses the segmentation with the lowest total cost, where
each unit costs its edit distance to the motif, plus its length difference
from the motif, plus a small penalty if it starts or ends on a different base
than the motif.

Output has one line per segment: the left flank, each repeat unit, then the
right flank.
"""

import math
import sys
from collections import Counter
from contextlib import nullcontext
from pathlib import Path
from typing import NamedTuple

import edlib
from Bio import SeqIO

# Floor for how far a repeat boundary may be nudged to a better motif match.
# Short motifs with a lax --min_identity match many stray flank windows, so
# their detected edge can sit several bp inside the flank even though few
# edits are allowed.
MIN_BOUNDARY_SHIFT_BP = 3
# Window hits within this many motif lengths of each other form one cluster.
DEFAULT_MAX_GAP_MOTIFS = 3
# The ends of the repeat must be a run of at least this many consecutive units;
# shorter runs of hits at either end are treated as flank.
DEFAULT_MIN_EDGE_UNITS = 3
# Default unit length range, as multiples of the motif length.
MIN_UNIT_FACTOR = 0.75
MAX_UNIT_FACTOR = 1.25
# A runner-up cluster at least 1 / AMBIGUITY_RATIO the span of the largest
# makes the repeat location ambiguous.
AMBIGUITY_RATIO = 1.2
# Edits allowed between a sequence's flank and the consensus flank before the
# sequence is dropped as divergent.
DEFAULT_MAX_FLANK_EDITS = 3
# Edits allowed when matching the flank anchors across sequences.
DEFAULT_ANCHOR_MAX_EDITS = 1
# Unit cost = edit distance + length_penalty * |length difference| + a penalty
# when the first / last base differs from the motif's.
DEFAULT_LENGTH_PENALTY = 1
DEFAULT_FIRST_BASE_PENALTY = 2
DEFAULT_LAST_BASE_PENALTY = 1

# N in the motif matches any base (e.g. GCN for polyalanine).
MOTIF_EQUALITIES = [("N", base) for base in "ACGT"]

COMPLEMENT = str.maketrans("ACGTRYKMBDHVSWN", "TGCAYRMKVHDBSWN")


class RepeatLocation(NamedTuple):
    seq: str  # reverse-complemented if the repeat was found on the minus strand
    start: int
    end: int
    is_ambiguous: bool
    reverse: bool


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def strand_is_indistinguishable(motif):
    """True if the motif's reverse complement is a rotation of the motif (e.g.
    CGTA, GTAC), so a repeat of it reads the same on both strands."""
    return reverse_complement(motif) in motif + motif


def edit_distance(query, target):
    return edlib.align(query, target, mode="NW", task="edit")["editDistance"]


def motif_distance(motif, target):
    """Edit distance of `target` to `motif`, where N in the motif matches any base."""
    return edlib.align(
        motif, target, mode="NW", task="edit", additionalEqualities=MOTIF_EQUALITIES
    )["editDistance"]


def motif_window_hits(seq, motif, min_identity):
    """Map start position -> edit distance for each motif-length window of
    `seq` whose identity to `motif` is at least `min_identity`."""
    motif_len = len(motif)
    hits = {}
    for i in range(len(seq) - motif_len + 1):
        dist = motif_distance(motif, seq[i:i + motif_len])
        if (motif_len - dist) / motif_len >= min_identity:
            hits[i] = dist
    return hits


def span(cluster):
    return cluster[-1] - cluster[0]


def cluster_positions(positions, max_gap):
    """Group sorted positions into runs where neighbours are <= max_gap apart.
    Returns clusters ordered by span, largest first."""
    clusters = []
    for pos in positions:
        if clusters and pos - clusters[-1][-1] <= max_gap:
            clusters[-1].append(pos)
        else:
            clusters.append([pos])
    return sorted(clusters, key=span, reverse=True)


def trim_stray_edges(cluster, edge_gap, min_span):
    """Drop leading and trailing runs of hits (spaced <= edge_gap) spanning
    less than `min_span`, e.g. a lone motif copy inside the flank that the
    looser interior gap chained to the tract."""
    runs = [[cluster[0]]]
    for pos in cluster[1:]:
        if pos - runs[-1][-1] <= edge_gap:
            runs[-1].append(pos)
        else:
            runs.append([pos])
    if not any(span(run) >= min_span for run in runs):
        return cluster
    while span(runs[0]) < min_span:
        runs.pop(0)
    while span(runs[-1]) < min_span:
        runs.pop()
    return [pos for run in runs for pos in run]


def max_allowed_edits(motif_len, min_identity):
    return max(
        d for d in range(motif_len + 1) if (motif_len - d) / motif_len >= min_identity
    )


def default_boundary_shift(motif_len, min_identity):
    """How far to look for a better boundary.

    The first window to reach the identity threshold typically starts inside
    the flank by about half the edits the threshold allows, so the shift
    scales with motif length and --min_identity. It stays under a motif length
    because a longer shift just trades one real unit for the next, except that
    it never drops below MIN_BOUNDARY_SHIFT_BP.
    """
    allowed_edits = max_allowed_edits(motif_len, min_identity)
    return max(
        MIN_BOUNDARY_SHIFT_BP, min(math.ceil(allowed_edits / 2) + 1, motif_len - 1)
    )


def refine_boundary(hits, pos, max_shift):
    """Return the window start within `max_shift` of `pos` that matches the
    motif best, staying at `pos` unless another window is strictly better."""
    best_pos = pos
    for candidate in range(pos - max_shift, pos + max_shift + 1):
        if candidate in hits and hits[candidate] < hits[best_pos]:
            best_pos = candidate
    return best_pos


def locate_repeat(seq, motif, min_identity,
                  max_gap_motifs=DEFAULT_MAX_GAP_MOTIFS, both_strands=False,
                  boundary_shift=None, edge_gap=None,
                  min_edge_units=DEFAULT_MIN_EDGE_UNITS):
    """Locate the repeat tract in `seq`.

    `boundary_shift` is how far the edges may be nudged to a better-matching
    window (None: derived from the motif length and `min_identity`).
    `edge_gap` is the largest gap, in bp, allowed between hits at the ends of
    the tract (None: the default maximum unit length). Leading or trailing runs
    of hits contiguous at that spacing that cover fewer than `min_edge_units`
    consecutive units are treated as flank (e.g. a lone motif copy, or short
    runs of the motif alternating with other sequence) and are trimmed off; the
    interior may still bridge gaps up to `max_gap_motifs`.

    Returns a RepeatLocation, or None if no window matches the motif. With
    `both_strands`, the reverse-complemented motif is also searched and, if it
    gives the larger cluster, `seq` in the result is reverse-complemented so
    that the repeat reads in the motif's orientation.
    """
    motif_len = len(motif)
    max_gap = max_gap_motifs * motif_len
    reverse_motif = reverse_complement(motif)
    scans = [(False, motif)]
    if both_strands and not strand_is_indistinguishable(motif):
        scans.append((True, reverse_motif))

    # Reverse-strand hits are in forward-strand coordinates here; they are
    # mirrored below only if that strand wins.
    candidates = []  # (reverse, hits, cluster), largest cluster first
    for reverse, strand_motif in scans:
        hits = motif_window_hits(seq, strand_motif, min_identity)
        for cluster in cluster_positions(list(hits), max_gap):
            candidates.append((reverse, hits, cluster))
    candidates.sort(key=lambda c: span(c[2]), reverse=True)
    if not candidates:
        return None

    reverse, hits, main_cluster = candidates[0]
    main_lo, main_hi = main_cluster[0], main_cluster[-1] + motif_len

    # Low identity thresholds can make both strands hit the same tract, which
    # is not a competing repeat, so opposite-strand clusters count only if
    # they lie elsewhere.
    def competes(candidate):
        other_reverse, _, cluster = candidate
        return other_reverse == reverse or (
            cluster[-1] + motif_len <= main_lo or cluster[0] >= main_hi
        )

    runner_up = next((c[2] for c in candidates[1:] if competes(c)), None)
    is_ambiguous = runner_up is not None and (
        span(main_cluster) <= AMBIGUITY_RATIO * span(runner_up)
    )

    if reverse:
        seq = reverse_complement(seq)
        mirror = len(seq) - motif_len
        hits = {mirror - i: dist for i, dist in hits.items()}
        main_cluster = [mirror - i for i in reversed(main_cluster)]

    if edge_gap is None:
        edge_gap = math.ceil(MAX_UNIT_FACTOR * motif_len)
    main_cluster = trim_stray_edges(
        main_cluster, edge_gap, min_span=(min_edge_units - 1) * motif_len
    )
    start = main_cluster[0]
    end = main_cluster[-1] + motif_len

    # An imperfect first/last unit may hide a better boundary a few bp away.
    max_shift = (
        default_boundary_shift(motif_len, min_identity)
        if boundary_shift is None else boundary_shift
    )
    if max_shift > 0:
        if seq[start:start + motif_len] != motif:
            start = refine_boundary(hits, start, max_shift)
        if seq[end - motif_len:end] != motif:
            end = refine_boundary(hits, end - motif_len, max_shift) + motif_len

    return RepeatLocation(
        seq, start, end, is_ambiguous, reverse
    )


def consensus_anchor(flanks, max_edits, max_candidates=20):
    """Pick the flank shared by the most sequences, counting flanks within
    `max_edits` of it as shared. Only the `max_candidates` most common exact
    flanks are considered, which bounds the number of comparisons."""
    counts = Counter(flanks)
    candidates = counts.most_common(max_candidates)
    if max_edits == 0:
        return candidates[0][0]

    def support(candidate):
        return sum(
            n for other, n in counts.items()
            if other == candidate
            or (candidate and other and edit_distance(candidate, other) <= max_edits)
        )

    return max(candidates, key=lambda c: (support(c[0]), c[1]))[0]


def find_anchor(region, anchor, max_edits):
    """Find `anchor` in `region` with at most `max_edits` edits.

    Returns the (start, end) spans, end exclusive, of the best match, or []
    if there is none or the best match is not unique.
    """
    if not anchor or not region:
        return []
    result = edlib.align(anchor, region, mode="HW", task="locations", k=max_edits)
    if result["editDistance"] == -1:
        return []
    spans = sorted(((s, e + 1) for s, e in result["locations"]), key=lambda x: x[1])
    # Alignments of one occurrence differ in where they end by at most
    # max_edits; ends further apart are separate occurrences.
    for (_, prev_end), (_, end) in zip(spans, spans[1:]):
        if end - prev_end > max_edits:
            return []
    return spans


def flank_diverges(seq, start, end, left_anchor, right_anchor, max_edits):
    """True if either flank of the final repeat boundaries `start`, `end` is
    more than `max_edits` edits from its consensus anchor. A side whose flank
    is shorter than its anchor also counts as divergent: it may be truncated or
    come from a different locus.
    """
    if start < len(left_anchor) or len(seq) - end < len(right_anchor):
        return True
    return (
        edit_distance(left_anchor, seq[start - len(left_anchor):start]) > max_edits
        or edit_distance(right_anchor, seq[end:end + len(right_anchor)]) > max_edits
    )


def resembles_repeat(text, motif, max_edits):
    """True if `text` is within `max_edits` of a stretch of the motif repeated,
    i.e. it is probably repeat sequence rather than flank."""
    tiling = motif * (len(text) // len(motif) + 2)
    return edlib.align(
        text, tiling, mode="HW", task="distance", additionalEqualities=MOTIF_EQUALITIES
    )["editDistance"] <= max_edits


def snap_to_anchors(seq, start, end, left_anchor, right_anchor, max_edits, margin, motif):
    """Move the repeat boundaries to the flank sequences shared across
    sequences, using each anchor only if it has a single best match that does
    not look like repeat sequence.

    Anchors are searched only outside the detected repeat, apart from `margin`
    bp of overlap: stray motif-like hits in the flank can pull the detected
    edge into it by about one cluster gap. A match that is itself within
    `max_edits` of the repeated motif is ignored, since an anchor that
    resembles the repeat can match inside the tract.
    """
    left_region = seq[:min(len(seq), start + margin)]
    left_spans = [
        (s, e) for s, e in find_anchor(left_region, left_anchor, max_edits)
        if not resembles_repeat(left_region[s:e], motif, max_edits)
    ]
    right_offset = max(0, end - margin)
    right_region = seq[right_offset:]
    right_spans = [
        (s, e) for s, e in find_anchor(right_region, right_anchor, max_edits)
        if not resembles_repeat(right_region[s:e], motif, max_edits)
    ]
    new_start, new_end = start, end
    if left_spans:
        new_start = min((e for _, e in left_spans), key=lambda e: abs(e - start))
    if right_spans:
        new_end = right_offset + min(
            (s for s, _ in right_spans), key=lambda s: abs(right_offset + s - end)
        )
    return new_start, new_end


def split_into_units(seq, motif, min_len, max_len,
                     length_penalty=DEFAULT_LENGTH_PENALTY,
                     first_base_penalty=DEFAULT_FIRST_BASE_PENALTY,
                     last_base_penalty=DEFAULT_LAST_BASE_PENALTY):
    """Split `seq` into consecutive units of min_len..max_len bases with the
    lowest total cost against `motif`.

    Returns a list of (start, end, edit_distance) per unit, or [] if no split
    exists.
    """
    n = len(seq)
    best_cost = [math.inf] * (n + 1)
    prev_end = [None] * (n + 1)
    unit_dist = [None] * (n + 1)
    best_cost[0] = 0

    for i in range(n - min_len + 1):
        if best_cost[i] == math.inf:
            continue
        for j in range(i + min_len, min(i + max_len, n) + 1):
            unit = seq[i:j]
            dist = motif_distance(motif, unit)
            cost = dist + length_penalty * abs(len(unit) - len(motif))
            if motif[0] != "N" and unit[0] != motif[0]:
                cost += first_base_penalty
            if motif[-1] != "N" and unit[-1] != motif[-1]:
                cost += last_base_penalty
            if best_cost[i] + cost < best_cost[j]:
                best_cost[j] = best_cost[i] + cost
                prev_end[j] = i
                unit_dist[j] = dist

    units = []
    j = n
    while j > 0:
        i = prev_end[j]
        if i is None:
            return []
        units.append((i, j, unit_dist[j]))
        j = i
    units.reverse()
    return units


def add_arguments(parser):
    """Add the decomposition options (everything except the input FASTA, the
    motif and the output path) to `parser`."""
    parser.add_argument(
        "-f", "--flank_bp", type=int, default=10,
        help="Max flanking bp to include in the output (default: 10)",
    )
    parser.add_argument(
        "--anchor_bp", type=int,
        help="Length of the flanks used to anchor repeat boundaries across "
        "sequences (default: same as --flank_bp)",
    )
    parser.add_argument(
        "--anchor_max_edits", type=int, default=DEFAULT_ANCHOR_MAX_EDITS,
        help="Edits allowed when matching the anchor flanks, so a SNP or indel "
        f"in a flank does not prevent anchoring (default: {DEFAULT_ANCHOR_MAX_EDITS})",
    )
    parser.add_argument(
        "--max_flank_edits", type=int, default=DEFAULT_MAX_FLANK_EDITS,
        help="Drop sequences whose flank next to the repeat differs from the "
        "consensus anchor flank by more than this many edits "
        f"(default: {DEFAULT_MAX_FLANK_EDITS})",
    )
    parser.add_argument(
        "--min_len", type=int,
        help="Min repeat unit length (default: 0.75 * motif length, rounded down)",
    )
    parser.add_argument(
        "--max_len", type=int,
        help="Max repeat unit length (default: 1.25 * motif length, rounded up)",
    )
    parser.add_argument(
        "-m", "--min_identity", type=float, default=0.8,
        help="Min identity to the motif for the initial sliding-window "
        "matches (default: 0.8)",
    )
    parser.add_argument(
        "--boundary_shift", type=int,
        help="Max bp the repeat's first/last edge may move to a better-matching "
        "window; 0 disables (default: derived from motif length and "
        f"--min_identity, at least {MIN_BOUNDARY_SHIFT_BP})",
    )
    parser.add_argument(
        "--max_gap_motifs", type=float, default=DEFAULT_MAX_GAP_MOTIFS,
        help="Motif hits closer than this many motif lengths are joined into "
        f"one repeat; raise it to bridge interruptions (default: {DEFAULT_MAX_GAP_MOTIFS})",
    )
    parser.add_argument(
        "--edge_gap", type=int,
        help="Stricter gap, in bp, for the ends of the repeat: a lone motif "
        "copy in the flank further than this from the tract is trimmed off "
        "(default: --max_len)",
    )
    parser.add_argument(
        "--min_edge_units", type=int, default=DEFAULT_MIN_EDGE_UNITS,
        help="The ends of the repeat must be a run of at least this many "
        "consecutive motif copies; shorter runs of the motif at either end, "
        "such as motif copies alternating with other sequence next to the "
        f"repeat, are trimmed off (default: {DEFAULT_MIN_EDGE_UNITS})",
    )
    parser.add_argument(
        "--keep_ambiguous", action="store_true",
        help="Decompose sequences where a second repeat-like region is nearly "
        "as large as the chosen one, using the largest (default: skip them)",
    )
    parser.add_argument(
        "--both_strands", action="store_true",
        help="Also search for the reverse-complemented motif; sequences with "
        "the repeat on the minus strand are reverse-complemented in the output",
    )
    parser.add_argument(
        "--length_penalty", type=float, default=DEFAULT_LENGTH_PENALTY,
        help="DP cost per bp a unit differs in length from the motif "
        f"(default: {DEFAULT_LENGTH_PENALTY})",
    )
    parser.add_argument(
        "--first_base_penalty", type=float, default=DEFAULT_FIRST_BASE_PENALTY,
        help="DP cost when a unit does not start with the motif's first base "
        f"(default: {DEFAULT_FIRST_BASE_PENALTY})",
    )
    parser.add_argument(
        "--last_base_penalty", type=float, default=DEFAULT_LAST_BASE_PENALTY,
        help="DP cost when a unit does not end with the motif's last base "
        f"(default: {DEFAULT_LAST_BASE_PENALTY})",
    )
    parser.add_argument(
        "--report", type=Path,
        help="Also write a TSV with each unit's coordinates and edit distance "
        "to the motif",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true",
        help="Report each skipped, ambiguous or divergent sequence "
        "(default: only print summary counts)",
    )


def finalize_args(parser, args):
    """Fill in derived defaults and validate the options added by
    `add_arguments`; `args` must also have `fasta`, `motif` and `out_fasta`."""
    args.motif = args.motif.upper()
    motif_len = len(args.motif)
    if args.min_len is None:
        args.min_len = max(1, math.floor(motif_len * MIN_UNIT_FACTOR))
    if args.max_len is None:
        args.max_len = math.ceil(motif_len * MAX_UNIT_FACTOR)
    if args.anchor_bp is None:
        args.anchor_bp = args.flank_bp
    if not 0 < args.min_identity <= 1:
        parser.error("--min_identity must be in (0, 1]")
    if not 1 <= args.min_len <= args.max_len:
        parser.error("--min_len must be >= 1 and <= --max_len")
    if args.flank_bp < 0:
        parser.error("--flank_bp must be >= 0")
    if args.anchor_bp < 1:
        parser.error("--anchor_bp must be >= 1")
    if not 0 <= args.anchor_max_edits < args.anchor_bp:
        parser.error("--anchor_max_edits must be >= 0 and < --anchor_bp")
    if args.max_flank_edits < 0:
        parser.error("--max_flank_edits must be >= 0")
    if args.boundary_shift is not None and args.boundary_shift < 0:
        parser.error("--boundary_shift must be >= 0")
    if args.max_gap_motifs <= 0:
        parser.error("--max_gap_motifs must be > 0")
    if args.min_edge_units < 1:
        parser.error("--min_edge_units must be >= 1")
    if args.edge_gap is not None and args.edge_gap < 1:
        parser.error("--edge_gap must be >= 1")
    if min(args.length_penalty, args.first_base_penalty, args.last_base_penalty) < 0:
        parser.error("penalties must be >= 0")
    if args.out_fasta is None:
        args.out_fasta = args.fasta.with_name(args.fasta.stem + "_decomp.fa")

    if args.both_strands and strand_is_indistinguishable(args.motif):
        print(
            f"Warning: the reverse complement of {args.motif} is a rotation of "
            "itself, so the strand cannot be determined; --both_strands has no effect",
            file=sys.stderr,
        )


def decompose(args):
    motif = args.motif
    flank = args.flank_bp

    # Pass 1: locate the repeat in each sequence and collect its flanks, so the
    # most common flanks can be used as anchors in pass 2.
    located = []  # (id, RepeatLocation)
    left_anchors = []
    right_anchors = []
    n_ambiguous = 0
    n_no_repeat = 0
    for record in SeqIO.parse(args.fasta, "fasta"):
        loc = locate_repeat(
            str(record.seq).upper(), motif, args.min_identity,
            args.max_gap_motifs, args.both_strands, args.boundary_shift,
            args.edge_gap if args.edge_gap is not None else args.max_len,
            args.min_edge_units,
        )
        if loc is None:
            if args.verbose:
                print(f"Repeat not found for {record.id} - skipping")
            n_no_repeat += 1
            continue
        if loc.is_ambiguous:
            n_ambiguous += 1
            if not args.keep_ambiguous:
                if args.verbose:
                    print(f"Ambiguous repeat for {record.id} - skipping")
                continue
            if args.verbose:
                print(f"Ambiguous cluster for {record.id}")
        if loc.start >= args.anchor_bp:
            left_anchors.append(loc.seq[loc.start - args.anchor_bp:loc.start])
        if len(loc.seq) - loc.end >= args.anchor_bp:
            right_anchors.append(loc.seq[loc.end:loc.end + args.anchor_bp])
        located.append((record.id, loc))

    ambiguous_note = "" if args.keep_ambiguous else " (skipped)"
    print(f"{n_ambiguous} ambiguous sequences{ambiguous_note}")
    print(f"{n_no_repeat} sequences with no repeat")
    if not located:
        sys.exit("Error: no sequence with a usable repeat")

    if not left_anchors or not right_anchors:
        sys.exit("Error: no sequence has --anchor_bp of flank on both sides")
    common_left = consensus_anchor(left_anchors, args.anchor_max_edits)
    common_right = consensus_anchor(right_anchors, args.anchor_max_edits)

    # Pass 2: refine boundaries with the common flanks, decompose, and write.
    n_unsegmented = 0
    n_divergent = 0
    margin = math.ceil((args.max_gap_motifs + 1) * len(args.motif))
    report_context = open(args.report, "w") if args.report else nullcontext()
    with open(args.out_fasta, "w") as out, report_context as report:
        if report:
            report.write(
                "sequence_id\tstrand\tunit_index\tstart\tend\tunit\tedit_distance\n"
            )
        for record_id, loc in located:
            seq = loc.seq
            start, end = snap_to_anchors(
                seq, loc.start, loc.end, common_left, common_right,
                args.anchor_max_edits, margin, motif,
            )
            if flank_diverges(
                seq, start, end, common_left, common_right, args.max_flank_edits
            ):
                if args.verbose:
                    print(f"Flank diverges from the consensus for {record_id} - skipping")
                n_divergent += 1
                continue
            segments = split_into_units(
                seq[start:end], motif, args.min_len, args.max_len,
                args.length_penalty, args.first_base_penalty, args.last_base_penalty,
            )
            if not segments:
                if args.verbose:
                    print(f"No segmentation found for {record_id} - skipping")
                n_unsegmented += 1
                continue
            units = [seq[start + s:start + e] for s, e, _ in segments]
            assert "".join(units) == seq[start:end]

            strand_note = " reverse_complemented" if loc.reverse else ""
            out.write(f">{record_id}{strand_note}\n")
            out.write(seq[max(0, start - flank):start] + "\n")
            for unit in units:
                out.write(unit + "\n")
            out.write(seq[end:end + flank] + "\n")

            if report:
                strand = "-" if loc.reverse else "+"
                for index, ((s, e, dist), unit) in enumerate(zip(segments, units), 1):
                    report.write(
                        f"{record_id}\t{strand}\t{index}\t{start + s}\t{start + e}"
                        f"\t{unit}\t{dist}\n"
                    )
    print(f"{n_divergent} sequences with a divergent flank, skipped")
    print(f"{n_unsegmented} unsegmented sequences, skipped")
    print(f"Wrote decomposed repeats to {args.out_fasta}")
    if args.report:
        print(f"Wrote per-unit report to {args.report}")

