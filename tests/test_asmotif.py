from pathlib import Path

import pytest

from asmotif import plot
from asmotif.cli import main

EXAMPLE = Path(__file__).parent.parent / "examples" / "example_repeats.fa"

DECOMPOSED = """\
>s1_hap1_groupA
AAAA
CAG
CAG
CAA
TTTT
>s1_hap2_groupB
AAAA
CAG
CAG
CAA
TTTT
>s2_hap1_groupA reverse_complemented
AAAA
CAG
TTTT
>s3_hap1_groupA

CAG
CAG

"""


@pytest.fixture
def decomposed(tmp_path):
    path = tmp_path / "x_decomp.fa"
    path.write_text(DECOMPOSED)
    return path


def test_read_groups_identical_alleles(decomposed):
    alleles = plot.read_decomposed(decomposed)
    key = plot.Allele(("CAG", "CAG", "CAA"), "AAAA", "TTTT")
    assert alleles[key] == ["s1_hap1_groupA", "s1_hap2_groupB"]
    # The note after the ID is not part of the name; empty flanks are kept.
    assert alleles[plot.Allele(("CAG",), "AAAA", "TTTT")] == ["s2_hap1_groupA"]
    assert alleles[plot.Allele(("CAG", "CAG"), "", "")] == ["s3_hap1_groupA"]


def test_read_rejects_record_without_flanks(tmp_path):
    path = tmp_path / "bad.fa"
    path.write_text(">s1\nCAG\n")
    with pytest.raises(ValueError, match="asmotif decomp"):
        plot.read_decomposed(path)


def test_plot_html_is_one_complete_page(decomposed):
    page, units_per_hap = plot.plot_html(
        decomposed)
    assert page.count("</html>") == 1 and page.count("</body>") == 1
    assert units_per_hap == {
        "s1_hap1_groupA": 3, "s1_hap2_groupB": 3, "s2_hap1_groupA": 1, "s3_hap1_groupA": 2,
    }


def test_filters_and_sorting(decomposed):
    _, units = plot.plot_html(decomposed, min_haps=2)
    assert set(units) == {"s1_hap1_groupA", "s1_hap2_groupB"}
    _, units = plot.plot_html(decomposed, min_repeats=3)
    assert set(units) == {"s1_hap1_groupA", "s1_hap2_groupB"}
    page, _ = plot.plot_html(decomposed, sort_by="repeats")
    assert page.index("<td>1</td>") < page.index("<td>3</td>")


def test_long_alleles_wrap(decomposed):
    page, _ = plot.plot_html(decomposed, max_units_per_line=1)
    assert page.count("<br/>") == 2 + 1  # 3-unit allele twice, 2-unit allele once


def test_run_end_to_end(tmp_path):
    prefix = tmp_path / "out"
    lens = tmp_path / "lens.tsv"
    main(["run", str(EXAMPLE), "CAG", "-o", str(prefix), "--len_per_sample", str(lens)])
    decomp = (tmp_path / "out_decomp.fa").read_text().split(">")[1:]
    assert len(decomp) == 12
    assert (tmp_path / "out.html").read_text().count("<tr><td") == 5
    rows = [line.split("\t") for line in lens.read_text().splitlines()]
    assert rows[0] == ["haplotype", "repeat_units"]
    assert rows[1][1] == "32"


def test_separate_commands_match_run(tmp_path):
    main(["run", str(EXAMPLE), "CAG", "-o", str(tmp_path / "a")])
    main(["decomp", str(EXAMPLE), "CAG", "-o", str(tmp_path / "b_decomp.fa")])
    main(["plot", str(tmp_path / "b_decomp.fa")])
    assert (tmp_path / "a.html").read_text() == (tmp_path / "b.html").read_text()


def test_any_haplotype_name_format(tmp_path):
    names = ["id_002.hap1", "id-2", "A#1#chr4", "plain"]
    fasta = tmp_path / "odd_decomp.fa"
    fasta.write_text("".join(f">{n}\nAA\nCAG\nTT\n" for n in names))
    page, units = plot.plot_html(fasta)
    assert set(units) == set(names)
    assert page.count("<tr><td") == 1


ANCHOR = "AGCTCGCCGC"
RIGHT = "TTGACCATGA"


def _decomp_ids(tmp_path, left_flanks, n_common=20):
    """Decompose GCC repeats with `n_common` copies of ANCHOR as the left flank
    plus one sequence per entry of `left_flanks`; return the IDs kept."""
    lines = [f">common{i}\nTACGGATTCA{ANCHOR}{'GCC' * 14}{RIGHT}ACGTTACCAG\n" for i in range(n_common)]
    lines += [
        f">{name}\nTACGGATTCA{flank}{'GCC' * 14}{RIGHT}ACGTTACCAG\n"
        for name, flank in left_flanks.items()
    ]
    fasta, out = tmp_path / "in.fa", tmp_path / "out.fa"
    fasta.write_text("".join(lines))
    main(["decomp", str(fasta), "GCC", "-o", str(out)])
    return {line[1:].strip() for line in out.read_text().splitlines() if line.startswith(">")}


def test_flank_is_compared_directly_to_the_anchor(tmp_path):
    kept = _decomp_ids(tmp_path, {
        "three_edits": "TGATGGCCGC",
        "four_edits": "TGATGGGCGC",
        "unrelated": "CGCCAGAGCG",  # 6 edits
    })
    assert "three_edits" in kept  # at the default --max_flank_edits of 3
    assert "four_edits" not in kept
    assert "unrelated" not in kept


def test_stray_motif_hit_in_flank_does_not_move_boundary_into_repeat(tmp_path):
    kept = _decomp_ids(tmp_path, {"stray": "AGTTCG" + "GCCA"})
    assert "stray" not in kept
    out = (tmp_path / "out.fa").read_text().split(">")[1:]
    for record in out:
        lines = record.splitlines()
        assert lines[1] == ANCHOR and all(u == "GCC" for u in lines[2:-1])


def test_min_edge_units_trims_motif_copies_alternating_with_other_sequence(tmp_path):
    # GCC pairs alternating with other triplets on both sides of a pure tract
    # (one GCT interruption inside it) must not be taken as part of the repeat.
    left = "TGACGAT" + "GCCGCCGCAGCCGCCGCT"
    right = "GCAGCCGCCGCTGCCGCCGCG" + "TAGGATCCTTGAGAATCCGTAGCTA"
    records = {
        f"s{i}": (left + "GCC" * n1 + "GCT" + "GCC" * n2 + right, n1 + n2 + 1)
        for i, (n1, n2) in enumerate([(8, 6), (14, 12), (10, 9), (11, 7)] * 3)
    }
    fasta, out = tmp_path / "in.fa", tmp_path / "out.fa"
    fasta.write_text("".join(f">{k}\n{s}\n" for k, (s, _) in records.items()))
    main(["decomp", str(fasta), "GCC", "-o", str(out), "--max_gap_motifs", "3"])
    kept = {}
    for record in out.read_text().split(">")[1:]:
        name, *lines = record.splitlines()
        kept[name] = lines
    assert set(kept) == set(records)
    for name, lines in kept.items():
        assert len(lines) - 2 == records[name][1]
        assert lines[0] == left[-10:] and lines[-1] == right[:10]
