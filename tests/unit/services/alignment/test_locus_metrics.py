import json
from argparse import Namespace

import numpy as np
import pytest

from phykit.errors import PhykitUserError
import phykit.services.alignment.locus_metrics as module
from phykit.services.alignment.locus_metrics import LocusMetrics


ALIGNMENTS = {
    "gene1": {"a": "ACGTACGTAC", "b": "ACGTACGTTT", "c": "ACGAACG-TT", "d": "ACGAACGNAC"},
    "gene2": {"a": "AAAACCCC", "b": "AAAACCCG", "c": "AATTCCGG"},
    "gene10": {"a": "MKLVMKLV", "b": "MKLIMKLI", "c": "MRLIMRLI", "e": "MRLVMRLV"},
}
TREES = {
    "gene1": "((a:0.1,b:0.2)90:0.05,c:0.3,d:0.1);",
    "gene2": "((a:0.1,b:0.2):0.1,c:0.3);",
    "gene10": "((a:0.2,b:0.2)80:0.3,(c:0.1,e:0.4)100:0.2);",
}


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records.items()))


def write_list(path, lines):
    path.write_text("".join(f"{line}\n" for line in lines))
    return str(path)


@pytest.fixture
def dataset(tmp_path):
    alignments, trees = [], []
    for name in ALIGNMENTS:
        alignment = tmp_path / f"{name}.fa"
        write_fasta(alignment, ALIGNMENTS[name])
        tree = tmp_path / f"{name}.fa.treefile"
        tree.write_text(TREES[name] + "\n")
        alignments.append(str(alignment))
        trees.append(str(tree))
    return Namespace(
        path=tmp_path,
        alignments=alignments,
        trees=trees,
        alignment_list=write_list(tmp_path / "alignments.txt", alignments),
        tree_list=write_list(tmp_path / "trees.txt", trees),
    )


def make_args(**overrides):
    values = dict(
        alignment_list=None, tree_list=None, metrics=None, min=None, max=None,
        exclude_gaps=False, output_prefix=None, json=True,
    )
    values.update(overrides)
    return Namespace(**values)


def run_json(capsys, **overrides):
    LocusMetrics(make_args(**overrides)).run()
    return json.loads(capsys.readouterr().out)


def run_both(capsys, dataset, **overrides):
    return run_json(
        capsys,
        alignment_list=dataset.alignment_list,
        tree_list=dataset.tree_list,
        **overrides,
    )


def error_text(**overrides):
    with pytest.raises(PhykitUserError) as error:
        LocusMetrics(make_args(**overrides)).run()
    assert error.value.code == 2
    return "\n".join(error.value.messages)


class TestValues:
    def test_hand_checked_values(self, capsys, dataset):
        payload = run_both(capsys, dataset)
        gene1, gene2, gene10 = payload["loci"]

        assert payload["total_loci"] == 3
        assert payload["total_taxa"] == 5
        assert gene1["number_of_taxa"] == 4
        assert gene1["occupancy"] == 0.8
        assert gene1["alignment_length"] == 10
        assert gene1["alignment_length_no_gaps"] == 9
        # Columns 4 (T,T,A,A), 9 (A,T,T,A) and 10 (C,T,T,C).
        assert gene1["parsimony_informative_sites"] == 3
        assert gene1["percent_parsimony_informative_sites"] == 30.0
        assert gene1["treeness"] == round(0.05 / 0.75, 4)
        assert gene1["evolutionary_rate"] == round(0.75 / 4, 4)
        assert gene1["dvmc"] == round(float(np.std([0.15, 0.25, 0.3, 0.1], ddof=1)), 4)
        assert gene1["mean_support"] == 90.0
        assert gene2["occupancy"] == 0.6
        assert gene2["mean_support"] is None
        assert gene10["data_type"] == "protein"
        assert gene10["gc_content"] is None
        assert gene10["mean_support"] == 90.0

    def test_occupancy_ignores_sequences_without_data(self, capsys, tmp_path):
        first, second = tmp_path / "x.fa", tmp_path / "y.fa"
        write_fasta(first, {"a": "ACGT", "b": "AC-T", "c": "----"})
        write_fasta(second, {"a": "ACGT", "b": "ACGA", "c": "ACGG", "d": "NNNN"})
        loci = run_json(
            capsys,
            alignment_list=write_list(tmp_path / "list.txt", [first, second]),
        )["loci"]

        # Taxon d never has data, so three taxa make up the dataset.
        assert [row["number_of_taxa"] for row in loci] == [2, 3]
        assert [row["occupancy"] for row in loci] == [0.6667, 1.0]

    def test_tree_without_branch_lengths_leaves_length_metrics_undefined(
        self, capsys, dataset
    ):
        tree = dataset.path / "gene2.fa.treefile"
        tree.write_text("((a,b)75,c);\n")
        row = run_both(capsys, dataset)["loci"][1]

        for metric in (
            "evolutionary_rate", "treeness", "dvmc", "lb_score_sd",
            "treeness_over_rcv", "saturation_slope", "saturation_distance_from_one",
        ):
            assert row[metric] is None
        assert row["mean_support"] == 75.0
        assert row["rcv"] is not None

    def test_identical_sequences_leave_treeness_over_rcv_undefined(
        self, capsys, dataset
    ):
        write_fasta(dataset.path / "gene2.fa", dict.fromkeys("abc", "ACGTACGT"))
        row = run_both(capsys, dataset)["loci"][1]
        assert row["rcv"] == 0.0
        assert row["treeness_over_rcv"] is None
        assert row["treeness"] == round(0.1 / 0.7, 4)

    def test_two_taxon_locus_has_no_pairwise_summaries(self, capsys, tmp_path):
        alignment, tree = tmp_path / "x.fa", tmp_path / "x.tre"
        write_fasta(alignment, {"a": "ACGT", "b": "ACGA"})
        tree.write_text("(a:0.1,b:0.3);\n")
        row = run_json(
            capsys,
            alignment_list=write_list(tmp_path / "a.txt", [alignment]),
            tree_list=write_list(tmp_path / "t.txt", [tree]),
        )["loci"][0]
        for metric in ("pairwise_identity", "dvmc", "lb_score_sd", "saturation_slope"):
            assert row[metric] is None
        assert row["variable_sites"] == 1

    def test_clock_like_tree_has_zero_dvmc(self, capsys, tmp_path):
        tree = tmp_path / "clock.tre"
        tree.write_text("((a:0.1,b:0.1):0.2,(c:0.15,d:0.15):0.15);\n")
        row = run_json(
            capsys, tree_list=write_list(tmp_path / "t.txt", [tree])
        )["loci"][0]
        assert row["dvmc"] == 0.0

    def test_worker_processes_give_the_same_result(
        self, capsys, dataset, monkeypatch
    ):
        serial = run_both(capsys, dataset)
        monkeypatch.setattr(module, "_PARALLEL_MIN_LOCI", 1)
        monkeypatch.setattr(module, "limit_workers", lambda count: 2)
        assert run_both(capsys, dataset) == serial


class TestColumns:
    def test_inputs_determine_the_default_columns(self, capsys, dataset):
        alignment_row = run_json(
            capsys, alignment_list=dataset.alignment_list
        )["loci"][0]
        tree_row = run_json(capsys, tree_list=dataset.tree_list)["loci"][0]

        assert "rcv" in alignment_row and "treeness" not in alignment_row
        assert "treeness" in tree_row and "rcv" not in tree_row
        assert "data_type" not in tree_row
        assert tree_row["occupancy"] == 0.8

    def test_requested_metrics_accept_aliases_and_include_filtered_ones(
        self, capsys, dataset
    ):
        row = run_both(
            capsys, dataset, metrics="toverr, PIS", max=[["rcv", "1"]]
        )["loci"][0]
        assert list(row) == [
            "alignment", "tree", "data_type", "parsimony_informative_sites",
            "rcv", "treeness_over_rcv", "kept", "failed_filters",
        ]
        assert row["treeness_over_rcv"] is not None

    def test_aliases_are_unique(self):
        names = [
            name for metric in module.METRICS for name in (metric.name, *metric.aliases)
        ]
        assert len(names) == len(set(names))


class TestCutoffs:
    def test_bounds_are_inclusive_and_all_must_pass(self, capsys, dataset):
        payload = run_both(
            capsys, dataset, min=[["taxa", "4"]], max=[["al", "8"]]
        )
        assert [row["failed_filters"] for row in payload["loci"]] == [
            ["alignment_length"], ["number_of_taxa"], [],
        ]
        assert [row["kept"] for row in payload["loci"]] == [False, False, True]
        assert payload["loci_kept"] == 1

    def test_undefined_value_fails_its_filter(self, capsys, dataset):
        payload = run_both(capsys, dataset, max=[["gc", "1"]])
        assert payload["loci"][2]["gc_content"] is None
        assert payload["loci"][2]["failed_filters"] == ["gc_content"]

    @pytest.mark.parametrize("percentile", ["p0", "p25", "P62.5", "p100"])
    def test_percentiles_match_numpy(self, capsys, dataset, percentile):
        payload = run_both(capsys, dataset, max=[["evo_rate", percentile]])
        rates = [row["evolutionary_rate"] for row in payload["loci"]]
        expected = np.percentile(rates, float(percentile[1:]))
        assert payload["filters"][0]["cutoff"] == pytest.approx(expected)
        assert payload["filters"][0]["requested"] == percentile
        assert [row["kept"] for row in payload["loci"]] == [
            rate <= expected for rate in rates
        ]

    def test_percentile_ignores_undefined_values(self, capsys, dataset):
        payload = run_both(capsys, dataset, min=[["support", "p100"]])
        assert payload["filters"][0]["cutoff"] == 90.0
        assert payload["filters"][0]["loci_failing"] == 1

    def test_percentile_without_any_values_is_an_error(self, dataset):
        message = error_text(
            alignment_list=write_list(
                dataset.path / "protein.txt", [dataset.alignments[2]]
            ),
            max=[["gc", "p50"]],
        )
        assert "No locus has a value for gc_content" in message

    @pytest.mark.parametrize(
        "request_, expected",
        [
            (["nope", "1"], "Unknown metric 'nope'"),
            (["pis", "many"], "expected a number or a percentile"),
            (["pis", "nan"], "expected a number or a percentile"),
            (["pis", "p101"], "p0 to p100"),
            (["occupancy", "70"], "fraction from 0 to 1"),
            (["dvmc", "0.8"], "dvmc needs -t/--tree-list"),
        ],
    )
    def test_invalid_requests(self, dataset, request_, expected):
        assert expected in error_text(
            alignment_list=dataset.alignment_list, min=[request_]
        )


class TestInputs:
    def test_at_least_one_list_is_required(self):
        assert "Provide -a/--alignment-list" in error_text()

    def test_lists_of_different_lengths_are_rejected(self, dataset):
        shorter = write_list(dataset.path / "short.txt", dataset.trees[:2])
        message = error_text(
            alignment_list=dataset.alignment_list, tree_list=shorter
        )
        assert "3 files" in message and "has 2" in message

    def test_lists_in_different_orders_are_rejected(self, dataset):
        reordered = write_list(
            dataset.path / "sorted.txt",
            [dataset.trees[0], dataset.trees[2], dataset.trees[1]],
        )
        message = error_text(
            alignment_list=dataset.alignment_list, tree_list=reordered
        )
        assert "different orders" in message
        assert "locus 2" in message and "locus 1:" not in message

    @pytest.mark.parametrize(
        "alignments, trees",
        [
            # gene1 is a prefix of gene10 but not of its dot-separated name.
            (["gene10.fa", "gene1.fa"], ["gene10.nwk", "gene1.nwk"]),
            (["g1.fa", "g1.v2.fa"], ["g1.fa.contree", "g1.v2.fa.contree"]),
            (["g1.fa", "g2.fa"], ["RAxML_bestTree.g1", "RAxML_bestTree.g2"]),
            # Shared or unrelated names cannot show that the order is wrong.
            (["g1/aln.fa", "g2/aln.fa"], ["g1/aln.fa.nwk", "g2/aln.fa.nwk"]),
            (["g1.fa", "g2.fa"], ["tree_b.nwk", "tree_a.nwk"]),
        ],
    )
    def test_correctly_paired_names_are_accepted(self, alignments, trees):
        module._check_pairs_by_name(alignments, trees)

    def test_reordered_raxml_names_are_rejected(self):
        with pytest.raises(PhykitUserError):
            module._check_pairs_by_name(
                ["g1.fa", "g2.fa"], ["RAxML_bestTree.g2", "RAxML_bestTree.g1"]
            )

    def test_missing_files_are_listed_together(self, dataset):
        listing = write_list(
            dataset.path / "missing.txt", ["no_1.fa", dataset.alignments[0], "no_2.fa"]
        )
        message = error_text(alignment_list=listing)
        assert "2 listed file(s)" in message
        assert "no_1.fa" in message and "no_2.fa" in message

    def test_comments_and_blank_lines_are_skipped(self, capsys, dataset):
        listing = write_list(
            dataset.path / "commented.txt", ["# loci", "", dataset.alignments[0]]
        )
        assert run_json(capsys, alignment_list=listing)["total_loci"] == 1

    def test_empty_list_is_an_error(self, dataset):
        listing = write_list(dataset.path / "empty.txt", [""])
        assert "No files are listed" in error_text(alignment_list=listing)

    def test_every_unreadable_locus_is_reported_and_nothing_is_written(self, dataset):
        write_fasta(dataset.path / "gene1.fa", {"a": "ACGT", "b": "AC"})
        (dataset.path / "gene2.fa").write_text(">a\nACGT\n>a\nACGA\n")
        (dataset.path / "gene10.fa.treefile").write_text("((a:1,b:1):1,(c:1,z:1):1);\n")
        message = error_text(
            alignment_list=dataset.alignment_list,
            tree_list=dataset.tree_list,
            output_prefix=str(dataset.path / "out"),
        )
        assert "3 of 3 loci could not be read" in message
        assert "taxon 'a' occurs more than once" in message
        assert "1 of 4 tree tips are not in the alignment (for example, 'z')" in message
        assert not (dataset.path / "out.tsv").exists()

    @pytest.mark.parametrize(
        "text, expected",
        [
            (">a\n----\n>b\nNNNN\n", "only of gaps or ambiguous"),
            (">a\n>b\n", "no sites"),
        ],
    )
    def test_alignments_without_data_are_reported(self, tmp_path, text, expected):
        alignment = tmp_path / "x.fa"
        alignment.write_text(text)
        listing = write_list(tmp_path / "list.txt", [alignment])
        assert expected in error_text(alignment_list=listing)

    def test_unexpected_failures_name_the_locus(self, dataset, monkeypatch):
        def fail(*args):
            raise RuntimeError("boom")

        monkeypatch.setattr(module, "_score_alignment", fail)
        with pytest.raises(RuntimeError) as error:
            LocusMetrics(make_args(alignment_list=dataset.alignment_list)).run()
        assert dataset.alignments[0] in error.value.__notes__[0]


class TestOutput:
    def test_files_keep_paths_as_listed(self, capsys, dataset, monkeypatch):
        monkeypatch.chdir(dataset.path)
        alignments = write_list(dataset.path / "a.txt", ["./gene1.fa", "gene2.fa"])
        trees = write_list(
            dataset.path / "t.txt", ["gene1.fa.treefile", "./gene2.fa.treefile"]
        )
        LocusMetrics(
            make_args(
                alignment_list=alignments, tree_list=trees, json=False,
                min=[["taxa", "4"]], output_prefix="results/loci",
            )
        ).run()
        output = capsys.readouterr().out

        results = dataset.path / "results"
        assert (results / "loci.kept_alignments.txt").read_text() == "./gene1.fa\n"
        assert (results / "loci.kept_trees.txt").read_text() == "gene1.fa.treefile\n"
        rows = [
            line.split("\t")
            for line in (results / "loci.tsv").read_text().splitlines()
        ]
        assert {len(row) for row in rows} == {len(rows[0])}
        assert [row[-2:] for row in rows] == [
            ["kept", "failed_filters"], ["yes", "none"], ["no", "number_of_taxa"],
        ]
        assert "Loci kept: 1" in output
        assert "number_of_taxa >= 4: 1" in output

    def test_output_cannot_replace_an_input_list(self, dataset):
        listing = write_list(
            dataset.path / "loci.kept_alignments.txt", dataset.alignments
        )
        before = open(listing).read()
        message = error_text(
            alignment_list=listing, min=[["taxa", "4"]],
            output_prefix=str(dataset.path / "loci"),
        )
        assert "would be overwritten" in message
        assert open(listing).read() == before

    def test_without_filters_only_the_table_is_written(self, capsys, dataset):
        prefix = dataset.path / "plain"
        payload = run_both(capsys, dataset, output_prefix=str(prefix))
        assert payload["outputs"] == {"table": f"{prefix}.tsv"}
        assert "filters" not in payload and "kept" not in payload["loci"][0]
        assert sorted(p.name for p in dataset.path.glob("plain*")) == ["plain.tsv"]

    def test_table_goes_to_stdout_and_warnings_to_stderr(self, capsys, dataset):
        LocusMetrics(
            make_args(
                alignment_list=dataset.alignment_list,
                tree_list=dataset.tree_list, json=False,
            )
        ).run()
        captured = capsys.readouterr()
        lines = captured.out.splitlines()
        assert lines[0].startswith("alignment\ttree\tdata_type\tnumber_of_taxa")
        assert len(lines) == 4
        assert "NA" in lines[3].split("\t")
        assert "1 of 3 trees have three or more branches at the root" in captured.err
        assert "1 of 3 alignments were read as protein" in captured.err

    def test_warnings_appear_only_when_relevant(self, capsys, dataset):
        payload = run_both(capsys, dataset, metrics="treeness")
        assert len(payload["warnings"]) == 1
        rooted = write_list(dataset.path / "rooted.txt", dataset.trees[1:])
        assert run_json(capsys, tree_list=rooted)["warnings"] == []
