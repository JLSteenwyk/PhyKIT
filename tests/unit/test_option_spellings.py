import re
from pathlib import Path

import pytest

import phykit.phykit as phykit_module
from phykit.phykit import Phykit, _normalize_option_spellings

ROOT = Path(__file__).resolve().parents[2]
SAMPLE = ROOT / "tests" / "sample_files" / "simple.fa"


def test_option_names_use_hyphens():
    source = Path(phykit_module.__file__).read_text()
    options = set(re.findall(r'"(--[a-z0-9][a-z0-9_-]*)"', source))
    underscored = sorted(option for option in options if "_" in option)
    assert underscored == []


@pytest.mark.parametrize(
    "argv, expected",
    [
        (["-d", "traits.tsv"], ["-d", "traits.tsv"]),
        (["--trait_data", "traits.tsv"], ["--trait-data", "traits.tsv"]),
        (["--max_gap=0.5"], ["--max-gap=0.5"]),
        (["--alignment_list", "list.txt"], ["--alignment-list", "list.txt"]),
        (["--clipkit_log_file", "log"], ["--clipkit-log-file", "log"]),
        (["--min-occupancy", "0.5"], ["--min-occupancy", "0.5"]),
        (["--", "--trait_data"], ["--", "--trait_data"]),
    ],
)
def test_underscore_spellings_are_normalized(argv, expected):
    assert _normalize_option_spellings(argv) == expected


def test_underscore_and_hyphen_spellings_give_the_same_result(capsys):
    Phykit.mask_alignment([str(SAMPLE), "--max-gap", "0.2", "--min-occupancy", "0.5"])
    hyphenated = capsys.readouterr().out
    Phykit.mask_alignment([str(SAMPLE), "--max_gap", "0.2", "--min_occupancy=0.5"])
    underscored = capsys.readouterr().out
    assert hyphenated
    assert underscored == hyphenated


def test_help_shows_only_hyphenated_names(capsys):
    with pytest.raises(SystemExit):
        Phykit.mask_alignment(["-h"])
    help_text = capsys.readouterr().out
    assert "--max-gap" in help_text
    assert "--max_gap" not in help_text
