import json
import random
import subprocess
import sys

import pytest

import phykit.phykit as cli


def run_cli(capsys, monkeypatch, *arguments):
    monkeypatch.setattr(sys, "argv", ["phykit", *map(str, arguments)])
    cli.main()
    return json.loads(capsys.readouterr().out)


@pytest.fixture
def loci(tmp_path):
    """Simulated loci with uneven taxa, gaps, support values and data types."""
    rng = random.Random(3)
    alignments, trees = [], []
    for index, (alphabet, length) in enumerate(
        [("ACGT", 90), ("ACDEFGHIKLMNPQRSTVWY", 60), ("ACGT", 1500)]
    ):
        taxa = [f"taxon{number}" for number in range(6 + index)]
        ancestor = [rng.choice(alphabet) for _ in range(length)]
        records = []
        for taxon in taxa:
            sequence = [
                rng.choice(alphabet) if rng.random() < 0.3 else state
                for state in ancestor
            ]
            start = rng.randrange(length - 10)
            sequence[start:start + 10] = "-" * 10
            records.append(f">{taxon}\n{''.join(sequence)}\n")
        newick = taxa[0] + ":0.1"
        for taxon in taxa[1:]:
            newick = (
                f"({newick},{taxon}:{rng.uniform(0.01, 0.5):.4f})"
                f"{rng.randint(50, 100)}:{rng.uniform(0.01, 0.2):.4f}"
            )
        alignment = tmp_path / f"locus{index}.fa"
        alignment.write_text("".join(records))
        tree = tmp_path / f"locus{index}.fa.treefile"
        tree.write_text(newick + ";\n")
        alignments.append(alignment)
        trees.append(tree)
    for name, paths in (("alignments", alignments), ("trees", trees)):
        (tmp_path / f"{name}.txt").write_text("".join(f"{p}\n" for p in paths))
    return tmp_path


@pytest.mark.integration
class TestLocusMetricsIntegration:
    @pytest.mark.parametrize("gap_options", [[], ["--exclude-gaps"]])
    def test_values_match_the_single_file_commands(
        self, capsys, monkeypatch, loci, gap_options
    ):
        def run(*arguments):
            return run_cli(capsys, monkeypatch, *arguments, "--json")

        rows = run(
            "locus_metrics", "-a", loci / "alignments.txt",
            "-t", loci / "trees.txt", *gap_options,
        )["loci"]
        for row in rows:
            alignment, tree = row["alignment"], row["tree"]
            both = ("-t", tree, "-a", alignment)
            expected = {
                **run("alignment_length_no_gaps", alignment),
                **run("parsimony_informative_sites", alignment),
                **run("variable_sites", alignment),
                **run("rcv", alignment),
                **run("evolutionary_rate", tree),
                **run("treeness", tree),
                **run("dvmc", tree),
                **run("treeness_over_rcv", *both),
            }
            expected.pop("percent_no_gaps")
            if row["data_type"] == "nucleotide":
                expected["gc_content"] = run("gc_content", alignment)["gc_content"]
            for column, command, statistic in (
                ("pairwise_identity", ("pairwise_identity", alignment, *gap_options), "mean"),
                ("lb_score_sd", ("lb_score", tree), "standard_deviation"),
                ("mean_support", ("bipartition_support_stats", tree), "mean"),
            ):
                expected[column] = round(run(*command)["summary"][statistic], 4)
            saturation = run("saturation", *both, *gap_options)["summary"]
            expected["saturation_slope"] = saturation["slope"]
            expected["saturation_distance_from_one"] = saturation["one_minus_slope_abs"]

            assert {name: row[name] for name in expected} == expected

    def test_kept_alignments_can_be_concatenated(self, capsys, monkeypatch, loci):
        prefix = loci / "chosen"
        payload = run_cli(
            capsys, monkeypatch, "score_loci", "-a", loci / "alignments.txt",
            "-t", loci / "trees.txt", "--min", "occupancy", "0.85",
            "--max", "dvmc", "p100", "-o", prefix, "--json",
        )
        assert payload["loci_kept"] == 2
        run_cli(
            capsys, monkeypatch, "create_concatenation_matrix",
            "-a", f"{prefix}.kept_alignments.txt", "-p", loci / "matrix", "--json",
        )
        matrix = (loci / "matrix.fa").read_text()
        assert matrix.count(">") == 8

    def test_command_line_error_exits_with_status_2(self, loci):
        result = subprocess.run(
            [
                sys.executable, "-m", "phykit", "locus_metrics",
                "-a", str(loci / "alignments.txt"), "--max", "treeness", "0.5",
            ],
            capture_output=True, text=True, check=False,
        )
        assert result.returncode == 2
        assert "treeness needs -t/--tree-list." in result.stdout
