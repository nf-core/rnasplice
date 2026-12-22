"""
Tests for bin/filter_star_junctions.py.

Most tests import the functions and call them directly. The checks on the option values
are in the code body of the script, so a few tests also run the whole script as a
separate program.

Run with: pytest bin/test_filter_star_junctions.py
"""

import argparse
import subprocess
import sys
from pathlib import Path

import pytest
from filter_star_junctions import add_junctions, parse_comma_list, parse_motifs, write_junctions

SCRIPT = Path(__file__).parent / "filter_star_junctions.py"

DEFAULT_CHROMS = {"chrM", "MT"}
DEFAULT_MOTIFS = {"1", "2", "3", "4", "5", "6"}

# SJ.out.tab columns: chromosome, intron start, intron end, strand, motif, annotated,
# unique reads, multi-mapping reads, maximum overhang
SAMPLE_A_ROWS = [
    ["chr10", 100, 200, 1, 1, 0, 5, 1, 30],  # also in sample B
    ["chr2", 100, 200, 1, 1, 0, 1, 0, 20],  # also in sample B, 1 unique read
    ["chr2", 300, 400, 2, 2, 1, 9, 0, 20],  # annotated
    ["chrM", 1, 50, 1, 1, 0, 9, 0, 20],  # excluded chromosome by default
    ["chr2", 500, 600, 0, 0, 0, 9, 0, 20],  # non-canonical motif
    ["chr2", 700, 800, 1, 1, 0, 0, 7, 20],  # multi-mapping reads only
]

SAMPLE_B_ROWS = [
    ["chr10", 100, 200, 1, 1, 0, 4, 2, 40],
    ["chr2", 100, 200, 1, 1, 0, 1, 0, 25],
]

CHR10_KEY = ("chr10", 100, 200, "1", "1")
CHR2_KEY = ("chr2", 100, 200, "1", "1")

# Output rows have two more columns: the number of samples with the junction, and the
# number of those with enough unique reads to support it
CHR10_MERGED = "chr10\t100\t200\t1\t1\t0\t9\t3\t40\t2\t2"
CHR2_MERGED = "chr2\t100\t200\t1\t1\t0\t2\t0\t25\t2\t2"


def write_sj_file(path, rows):
    """Write rows to a tab-separated junction file, and return the path."""
    with path.open("w") as handle:
        for row in rows:
            handle.write("\t".join(str(value) for value in row) + "\n")
    return path


def make_samples(tmp_path):
    """Write the two test samples, and return their paths."""
    sample_a = write_sj_file(tmp_path / "a.SJ.out.tab", SAMPLE_A_ROWS)
    sample_b = write_sj_file(tmp_path / "b.SJ.out.tab", SAMPLE_B_ROWS)
    return sample_a, sample_b


def make_junction(unique_reads, supporting_samples):
    """Return one entry of the junctions dictionary, as add_junctions makes it."""
    return {
        "unique_reads": unique_reads,
        "multimapping_reads": 0,
        "max_overhang": 20,
        "detected_samples": 2,
        "supporting_samples": supporting_samples,
    }


def run_script(junction_files, output, extra_args=None):
    """Run the whole script as a separate program, and return the finished process."""
    command = [sys.executable, str(SCRIPT), "--junctions"]
    for junction_file in junction_files:
        command.append(str(junction_file))
    command += ["--output", str(output)]
    if extra_args:
        command += extra_args
    return subprocess.run(command, capture_output=True, text=True)


# parse_comma_list


def test_parse_comma_list_splits_values():
    assert parse_comma_list("chrM,MT") == {"chrM", "MT"}


def test_parse_comma_list_removes_spaces_and_empty_values():
    assert parse_comma_list(" chrM , ,MT, ") == {"chrM", "MT"}


def test_parse_comma_list_empty_text():
    assert parse_comma_list("") == set()


# parse_motifs


def test_parse_motifs_accepts_valid_codes():
    assert parse_motifs("0,1,6") == {"0", "1", "6"}


def test_parse_motifs_rejects_unknown_code():
    with pytest.raises(argparse.ArgumentTypeError, match="'9' is not a motif code"):
        parse_motifs("1,9")


def test_parse_motifs_rejects_empty_text():
    with pytest.raises(argparse.ArgumentTypeError, match="at least one motif code"):
        parse_motifs("")


# add_junctions


def test_add_junctions_keeps_only_passing_rows(tmp_path):
    sample_a = write_sj_file(tmp_path / "a.SJ.out.tab", SAMPLE_A_ROWS)
    junctions = {}

    add_junctions(sample_a, junctions, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=1)

    # The annotated, chrM and non-canonical rows are dropped. The multi-mapping-only
    # row is kept here, because the read limit is applied later, in write_junctions
    assert set(junctions) == {CHR10_KEY, CHR2_KEY, ("chr2", 700, 800, "1", "1")}


def test_add_junctions_combines_samples(tmp_path):
    sample_a, sample_b = make_samples(tmp_path)
    junctions = {}

    add_junctions(sample_a, junctions, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=1)
    add_junctions(sample_b, junctions, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=1)

    assert junctions[CHR10_KEY] == {
        "unique_reads": 9,
        "multimapping_reads": 3,
        "max_overhang": 40,
        "detected_samples": 2,
        "supporting_samples": 2,
    }


def test_add_junctions_counts_supporting_samples_one_by_one(tmp_path):
    # chr2:100-200 has 2 unique reads in total, but only 1 in each sample
    sample_a, sample_b = make_samples(tmp_path)
    junctions = {}

    add_junctions(sample_a, junctions, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=2)
    add_junctions(sample_b, junctions, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=2)

    assert junctions[CHR2_KEY]["unique_reads"] == 2
    assert junctions[CHR2_KEY]["supporting_samples"] == 0


def test_add_junctions_with_relaxed_filters(tmp_path):
    sample_a = write_sj_file(tmp_path / "a.SJ.out.tab", SAMPLE_A_ROWS)
    junctions = {}

    add_junctions(sample_a, junctions, set(), {"0", "1"}, min_unique_reads=1)

    assert ("chrM", 1, 50, "1", "1") in junctions
    assert ("chr2", 500, 600, "0", "0") in junctions
    assert ("chr2", 300, 400, "2", "2") not in junctions


def test_add_junctions_rejects_wrong_column_count(tmp_path):
    bad = write_sj_file(tmp_path / "bad.tab", [["bad", "line"]])

    with pytest.raises(ValueError, match="line 1: expected 9 columns, found 2"):
        add_junctions(bad, {}, DEFAULT_CHROMS, DEFAULT_MOTIFS, min_unique_reads=1)


# write_junctions


def test_write_junctions_drops_junctions_with_too_few_samples(tmp_path):
    junctions = {
        CHR10_KEY: make_junction(unique_reads=9, supporting_samples=2),
        CHR2_KEY: make_junction(unique_reads=2, supporting_samples=1),
    }
    output = tmp_path / "all.SJ.out.tab"

    written = write_junctions(output, junctions, min_samples=2)

    assert written == 1
    assert output.read_text().splitlines() == ["chr10\t100\t200\t1\t1\t0\t9\t0\t20\t2\t2"]


def test_write_junctions_writes_detected_and_supporting_samples(tmp_path):
    # Found in 2 samples, but only 1 of them has enough unique reads to support it
    junctions = {CHR10_KEY: make_junction(unique_reads=9, supporting_samples=1)}
    output = tmp_path / "all.SJ.out.tab"

    write_junctions(output, junctions, min_samples=1)

    columns = output.read_text().splitlines()[0].split("\t")
    assert len(columns) == 11
    assert columns[9:] == ["2", "1"]


def test_write_junctions_sorts_positions_as_numbers(tmp_path):
    # As text, "1000" sorts before "300". As numbers, 300 comes first
    junctions = {
        ("chr2", 1000, 2000, "1", "1"): make_junction(unique_reads=5, supporting_samples=1),
        ("chr2", 300, 400, "1", "1"): make_junction(unique_reads=5, supporting_samples=1),
    }
    output = tmp_path / "all.SJ.out.tab"

    write_junctions(output, junctions, min_samples=1)

    starts = [line.split("\t")[1] for line in output.read_text().splitlines()]
    assert starts == ["300", "1000"]


def test_write_junctions_with_no_junctions(tmp_path):
    output = tmp_path / "all.SJ.out.tab"

    written = write_junctions(output, {}, min_samples=1)

    assert written == 0
    assert output.is_file()          # file is written
    assert output.read_text() == ""  # but empty


# The whole script, run as a separate program


def test_script_with_defaults(tmp_path):
    sample_a, sample_b = make_samples(tmp_path)
    output = tmp_path / "all.SJ.out.tab"

    result = run_script([sample_a, sample_b], output)

    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == [CHR10_MERGED, CHR2_MERGED]


def test_script_input_order_does_not_change_output(tmp_path):
    sample_a, sample_b = make_samples(tmp_path)
    output_ab = tmp_path / "ab.tab"
    output_ba = tmp_path / "ba.tab"

    run_script([sample_a, sample_b], output_ab)
    run_script([sample_b, sample_a], output_ba)

    assert output_ab.read_text() == output_ba.read_text()


@pytest.mark.parametrize(
    "extra_args, message",
    [
        (["--min-samples", "3"], "only 2 junction files"),
        (["--min-samples", "0"], "min-samples must be a positive integer"),
        (["--min-unique-reads", "0"], "min-unique-reads must be a positive integer"),
        (["--min-samples", "abc"], "invalid int value: 'abc'"),
        (["--allowed-motifs", "9"], "'9' is not a motif code"),
    ],
)
def test_script_rejects_bad_option_values(tmp_path, extra_args, message):
    sample_a, sample_b = make_samples(tmp_path)
    output = tmp_path / "all.SJ.out.tab"

    result = run_script([sample_a, sample_b], output, extra_args)

    assert result.returncode != 0
    assert message in result.stderr
    assert not output.exists()
