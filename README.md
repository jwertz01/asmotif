# asmotif
Customizable tandem repeat decomposition and plotting tool for long-read assembly sequences

## Introduction
`asmotif` decomposes a set of tandem repeat (TR) sequences into individual repeat units
using a dynamic-programming segmentation minimizing the combined edit
distance to a known motif. The intended use case is to characterize and
view the allelic distribution at a locus over a population of samples.

Requires two inputs, a FASTA containing one TR sequence per sample plus a small amount of flanking sequence on both sides
(recommended ~30 to 150 bp), and the TR motif sequence. The FASTA should be for a single locus. Outputs an HTML file visualizing the trimmed and decomposed repeat sequences,
with each unique repeat tract shown with colored circles representing each repeat unit and interruption.
A fasta with the decomposed TR sequence per sample (with one repeat unit per line) is also output.

There can be multiple ways of defining repeat boundaries and motif/ interruption patterns, and several parameters are available to
adjust how the repeat is trimmed and segmented (see below).

## Install
Installation via pip:
```bash
git clone https://github.com/jwertz01/asmotif.git; cd asmotif
pip install .
```
This creates the asmotif binary in the bin directory of your python path.

## Quick start

This command runs the pipeline on an example fasta containing 12 sequences with a CAG repeat:
```bash
mkdir -p out; asmotif run examples/example_repeats.fa CAG -o out/example_repeats
```
Writes `out/example_repeats_decomp.fa`, containing the decomposed repeats, and
`out/example_repeats.html`, containing the output plot.

## Commands

`asmotif run` consists of two commands, `decomp` and `plot`,
which can also be run individually.
All  `decomp` and `plot` parameters are also available to `run`.

Example commands:
```bash
asmotif decomp repeats.fa CAG -o repeats_decomp.fa
asmotif plot repeats_decomp.fa -o repeats.html
```

### `asmotif decomp`
This step decomposes each sequence in the input fasta into individual repeat units. To summarize the algorithm:
1. A sliding window is applied over the sequence to identify all substrings of motif length with a given minimum edit distance-based identity to the motif. 
2. The motif-like k-mers are clustered and the largest cluster is considered the repeat sequence. The cluster is retained if its size exceeds that of the second largest by a given minimum percentage.
3. Initial flanking sequences are defined by cluster boundaries. The repeat is trimmed to the most common flanking sequence on each side if present once (within edit distance of 1) in the sequence, or the cluster boundary otherwise.
4. The repeat is segmented into units using a dynamic programming algorithm that minimizes aggregate edit distance to the motif. Additional costs are applied for length differences and differences in start and end base. Unit lengths within a given distance from the motif length are considered.

The `decomp` output is a fasta with one line per repeat unit, plus flanking sequence lines
at the beginning and end.
Example output:
```
>sample1_hap1
GCTTCCTTCA
CAG
CAG
CAA
CAG
CCGCCACCGC
```

Sequences with no repeat, an ambiguous repeat, a divergent flank or no valid
segmentation are skipped. The number skipped for each reason is printed as a summary, and `-v` lists each sequence.

Parameters/ options:
- `fasta` Input FASTA with repeats plus flanking sequence
- `motif` Main repeat unit, e.g. `CAG` (case-insensitive). `N` matches any base, e.g. `GCN` for polyalanine
- `-o`, `--out_fasta` [`<input stem>_decomp.fa`] Output FASTA
- `-f`, `--flank_bp` [10] Max flanking bp kept on each side in the output
- `--anchor_bp` [same as `--flank_bp`] Length of the flanks used to anchor repeat boundaries across sequences
- `--anchor_max_edits` [1] Edits allowed when matching the anchor flanks, so a SNP or indel in a flank does not prevent anchoring (0 = exact)
- `--max_flank_edits` [3] Sequences whose final flank on either side (the `--anchor_bp` bases next to the repeat) is missing or differs from the consensus anchor flank by more edits than this are dropped as divergent.
- `--min_len` [`floor(0.75 * len(motif))` (at least 1)] Min repeat unit length
- `--max_len` [`ceil(1.25 * len(motif))`] Max repeat unit length
- `-m`, `--min_identity` [0.8] Min identity to the motif for the initial sliding-window matches
- `--boundary_shift` [`max(3, min(ceil(allowed_edits / 2) + 1, len(motif) - 1))`, where `allowed_edits` is the number of edits `-m` permits in a motif-length window (`floor((1 - m) * len(motif))`)] This works out to 3 for motifs up to about 20 bp at the default `-m` Max bp the repeat's first/last edge may move to a better-matching window; 0 disables
- `--edge_gap` [`--max_len`] Stricter gap, in bp, for the ends of the repeat (see below)
- `--min_edge_units` [3] The ends of the repeat must be a run of at least this many consecutive motif copies. Shorter runs of the motif at either end, such as motif copies alternating with other sequence next to the repeat, are trimmed off
- `--max_gap_motifs` [3] Motif hits closer than this many motif lengths are joined into one repeat. Raise it to bridge interruptions inside a repeat
- `--keep_ambiguous` [off] Decompose sequences where a second repeat-like region is nearly as large as the chosen one, instead of skipping them (see below)
- `--both_strands` [off] Also search for the reverse-complemented motif (see below)
- `--length_penalty` [1] DP cost per bp a unit differs in length from the motif
- `--first_base_penalty` [2] DP cost when a unit does not start with the motif's first base
- `--last_base_penalty` [1] DP cost when a unit does not end with the motif's last base
- `--report PATH` [off] Also write a TSV with every unit's coordinates and edit distance to the motif
- `-v`, `--verbose` [off] Report each skipped, ambiguous or divergent sequence, not just the summary counts


### `asmotif plot`

```bash
asmotif plot repeats_decomp.fa -o repeats.html
```

Plots the output of `asmotif decomp` or another decomposed repeat FASTA in the same format
as a self-contained HTML table with one row per
distinct allele, with its number of repeat units, the number of haplotypes that
carry it and example haplotype names. Each colored circle corresponds to a repeat unit. A legend
mapping the colors to units is shown at the bottom.


Parameters/ options:
- `fasta` Decomposed FASTA from `asmotif decomp`
- `-o`, `--output` [`<input stem without _decomp>.html`] Output HTML file
- `-s`, `--sort_by` [`samples`] Sort alleles by the number of haplotypes they occur in (`samples`) or by their number of repeat units (`repeats`)
- `--min_haps` [0] Only plot alleles that occur in at least this many haplotypes
- `--min_repeats` [0] Only plot alleles with at least this many repeat units
- `--max_units_per_line` [100] Break alleles with more repeat units than this over several lines
- `--hide_samples` [off] Do not list example haplotype names in the table
- `--len_per_sample PATH` [off] Also write a TSV with the number of repeat units of every haplotype (columns `haplotype` and `repeat_units`)

### `asmotif run`

```bash
asmotif run repeats.fa CAG -o out/repeats
```

Runs `asmotif decomp` and then `asmotif plot` on its output in one step, writing the decomposed FASTA and the HTML plot.
The output is identical to running the two commands separately.

Params/ options:
- `fasta` Input FASTA with repeats plus flanking sequence
- `motif` Main repeat unit, e.g. `CAG` (case-insensitive). `N` matches any base, e.g. `GCN` for polyalanine
- `-o`, `--out_prefix` the input path without its extension Output prefix: writes `<prefix>_decomp.fa` and `<prefix>.html`
- All `decomp` and `plot` options (see above), except `decomp`'s `-o`/`--out_fasta` and `plot`'s `-o`/`--output`, which `--out_prefix` replaces

## Limitations
Not recommended for motif lengths above ~50 bp.

Does not currently support multiple motifs as input. In this case, a consensus motif can be provided with a wide sequence and/ or length divergence (`--min_identity`, `--min_len`, `--max_len`).