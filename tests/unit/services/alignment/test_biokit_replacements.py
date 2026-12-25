"""Behavior that BioKIT users rely on when they move to the PhyKIT commands."""

import json
import random
import subprocess
import sys

import pytest

from phykit.phykit import Phykit
from phykit.services.alignment._site_classes import (
    CONSTANT,
    INFORMATIVE,
    NO_DATA,
    VARIABLE,
)


SITE_COMMANDS = {
    "variable_sites": {VARIABLE, INFORMATIVE},
    "parsimony_informative_sites": {INFORMATIVE},
}


@pytest.fixture
def run(monkeypatch, capsys):
    def _run(*args):
        monkeypatch.setattr(sys, "argv", ["phykit", *map(str, args)])
        Phykit()
        return capsys.readouterr().out

    return _run


def _write(path, sequences):
    path.write_text("".join(f">t{i}\n{s}\n" for i, s in enumerate(sequences)))
    return path


@pytest.mark.parametrize("length", [40, 1000])
@pytest.mark.parametrize("command", SITE_COMMANDS)
def test_n_is_missing_in_dna_with_ambiguity_codes(run, tmp_path, command, length):
    rng = random.Random(4)
    rows = ["".join(rng.choices("ACGTRN", [9, 9, 9, 9, 1, 3], k=length)) for _ in range(12)]
    with_n = _write(tmp_path / "n.fa", rows)
    with_gap = _write(tmp_path / "gap.fa", [row.replace("N", "?") for row in rows])

    assert run(command, with_n) == run(command, with_gap)


@pytest.mark.parametrize("symbols", ["ACGTRN-", "ACDEFGHIKLNX-", "ACGTΩ-"])
@pytest.mark.parametrize("length", [30, 700])
@pytest.mark.parametrize("command", SITE_COMMANDS)
def test_site_classes_agree_with_the_summary(run, tmp_path, command, length, symbols):
    rng = random.Random(8)
    common = [rng.choice(symbols) for _ in range(length)]
    rows = [
        "".join(c if rng.random() < 0.9 else rng.choice(symbols).lower() for c in common)
        for _ in range(12)
    ]
    path = _write(tmp_path / "a.fa", rows)

    lines = [line.split("\t") for line in run(command, path, "-v").splitlines()]

    assert [int(site) for site, _ in lines] == list(range(length))
    counted = sum(label in SITE_COMMANDS[command] for _, label in lines)
    assert counted == int(run(command, path).split("\t")[0])
    payload = json.loads(run(command, path, "-v", "--json"))
    assert [row["classification"] for row in payload["sites"]] == [x for _, x in lines]


def test_site_class_labels(run, tmp_path):
    path = _write(tmp_path / "a.fa", ["AAAN", "AAA-", "ACC?", "ATCN"])

    assert run("variable_sites", path, "-v").split("\n") == [
        f"0\t{CONSTANT}", f"1\t{VARIABLE}", f"2\t{INFORMATIVE}", f"3\t{NO_DATA}", "",
    ]


@pytest.mark.parametrize("command", SITE_COMMANDS)
def test_sequence_type_controls_n(run, tmp_path, command):
    path = _write(tmp_path / "a.fa", ["AN", "AN", "AA", "AA"])

    assert run(command, path) == "0\t2\t0.0\n"
    assert run(command, path, "--sequence-type", "dna") == "0\t2\t0.0\n"
    assert run(command, path, "--sequence-type", "protein") == "1\t2\t50.0\n"


def test_gc_content_accepts_unaligned_and_ambiguous_sequences(run, tmp_path):
    path = tmp_path / "genome.fa"
    path.write_text(">s1 first\nACGTACGTRYNN\n>s2\nggc\n")

    assert run("gc_content", path) == "0.6364\n"
    assert run("gc_content", path, "-v") == "s1\t0.5\ns2\t1.0\n"


def test_custom_recoding_table_uses_the_working_directory(run, tmp_path, monkeypatch):
    path = _write(tmp_path / "a.fa", ["ACGT"])
    (tmp_path / "code.txt").write_text("X\tA\nX\tC\nY\tG\nY\tT\n")
    monkeypatch.chdir(tmp_path)

    assert run("alignment_recoding", path, "-c", "code.txt") == ">t0\nXXYY\n"
    assert run("alignment_recoding", path, "-c", "RY-nucleotide") == ">t0\nRYRY\n"


def test_rename_uses_the_output_name_and_skips_comments(run, tmp_path):
    path = _write(tmp_path / "a.fa", ["ACGT", "AC"])
    idmap = tmp_path / "ids.txt"
    idmap.write_text("# old new\n\nt0\tnew\n")
    output = tmp_path / "out.fa"

    run("rename_fasta_entries", path, "-i", idmap, "-o", output)

    assert output.read_text() == ">new\nACGT\n>t1\nAC\n"


def test_rename_does_not_overwrite_its_input(run, tmp_path):
    path = _write(tmp_path / "a.fa", ["ACGT"])
    idmap = tmp_path / "ids.txt"
    idmap.write_text("t0\tnew\n")

    with pytest.raises(SystemExit) as error:
        run("rename_fasta_entries", path, "-i", idmap, "-o", path)

    assert error.value.code == 2
    assert path.read_text() == ">t0\nACGT\n"


@pytest.mark.parametrize(
    "arguments, expected",
    [
        (["alignment_length", "-"], "4\n"),
        (["variable_sites", "-"], "2\t4\t50.0\n"),
        (["parsimony_informative_sites", "-"], "0\t4\t0.0\n"),
        (["gc_content", "-"], "0.375\n"),
        (["alignment_recoding", "-", "-c", "RY-nucleotide"], ">a\nRYRY\n>b\nRYRR\n"),
        (["rename_fasta_entries", "-", "-i", "ids.txt"], ""),
    ],
)
def test_standard_input(tmp_path, arguments, expected):
    (tmp_path / "ids.txt").write_text("a\tnew\n")

    done = subprocess.run(
        [sys.executable, "-m", "phykit", *arguments],
        input=">a\nACGT\n>b\nACAA\n",
        capture_output=True,
        text=True,
        check=True,
        cwd=tmp_path,
    )

    assert done.stdout == expected
    if arguments[0] == "rename_fasta_entries":
        assert (tmp_path / "renamed.fa").read_text() == ">new\nACGT\n>b\nACAA\n"
