import json
import builtins
import os
import pickle as stdlib_pickle
import subprocess
import sys
import tempfile

import pytest
import numpy as np
from argparse import Namespace
from Bio import Phylo
from Bio.Phylo.BaseTree import TreeMixin
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from phykit.services.tree.tree_space import TreeSpace
import phykit.services.tree.tree_space as tree_space_module
from phykit.services.tree.base import Tree
from phykit.errors import PhykitUserError


def test_module_import_does_not_import_numpy_or_biophylo():
    code = """
import sys
import phykit.services.tree.tree_space as module
assert hasattr(module.np, "__getattr__")
assert hasattr(module.Phylo, "read")
assert callable(module.print_json)
assert "json" not in sys.modules
assert "pickle" not in sys.modules
assert "typing" not in sys.modules
assert "numpy" not in sys.modules
assert "Bio.Phylo" not in sys.modules
assert "phykit.helpers.json_output" not in sys.modules
assert "phykit.helpers.plot_config" not in sys.modules
"""
    subprocess.run([sys.executable, "-c", code], check=True)


def test_lazy_numpy_caches_resolved_attributes():
    lazy_np = tree_space_module._LazyNumpy()

    array_attr = lazy_np.array

    assert lazy_np.__dict__["array"] is array_attr
    assert lazy_np.array is array_attr
    assert lazy_np._module is not None


def test_lazy_phylo_caches_resolved_read(monkeypatch):
    calls = []

    def cached_read(*args, **kwargs):
        calls.append((args, kwargs))
        return "cached"

    def uncached_read(*_args, **_kwargs):
        return "uncached"

    lazy = tree_space_module._LazyPhylo()

    monkeypatch.setattr(Phylo, "read", cached_read)
    assert lazy.read("tree", "newick") == "cached"
    monkeypatch.setattr(Phylo, "read", uncached_read)

    assert lazy.read("tree2", "newick") == "cached"
    assert lazy.__dict__["read"] is cached_read
    assert calls == [
        (("tree", "newick"), {}),
        (("tree2", "newick"), {}),
    ]


def test_lazy_pickle_caches_resolved_copy_helpers(monkeypatch):
    calls = []

    def cached_dumps(*args, **kwargs):
        calls.append(("dumps", args, kwargs))
        return args[0]

    def cached_loads(*args, **kwargs):
        calls.append(("loads", args, kwargs))
        return args[0]

    def uncached_dumps(*_args, **_kwargs):
        return "uncached-dumps"

    def uncached_loads(*_args, **_kwargs):
        return "uncached-loads"

    lazy_pickle = tree_space_module._LazyPickle()
    monkeypatch.setattr(stdlib_pickle, "dumps", cached_dumps)
    monkeypatch.setattr(stdlib_pickle, "loads", cached_loads)

    protocol = lazy_pickle.HIGHEST_PROTOCOL
    assert lazy_pickle.loads(lazy_pickle.dumps("tree", protocol=protocol)) == "tree"

    monkeypatch.setattr(stdlib_pickle, "dumps", uncached_dumps)
    monkeypatch.setattr(stdlib_pickle, "loads", uncached_loads)

    assert lazy_pickle.loads(lazy_pickle.dumps("tree2", protocol=protocol)) == "tree2"
    assert lazy_pickle.__dict__["dumps"] is cached_dumps
    assert lazy_pickle.__dict__["loads"] is cached_loads
    assert lazy_pickle.__dict__["HIGHEST_PROTOCOL"] == stdlib_pickle.HIGHEST_PROTOCOL
    assert calls == [
        ("dumps", ("tree",), {"protocol": protocol}),
        ("loads", ("tree",), {}),
        ("dumps", ("tree2",), {"protocol": protocol}),
        ("loads", ("tree2",), {}),
    ]


def test_squareform_helper_caches_resolved_function(monkeypatch):
    monkeypatch.setattr(tree_space_module, "_SQUAREFORM", None)
    squareform = tree_space_module._get_squareform()
    original_import = builtins.__import__

    def fail_scipy_import(name, globals=None, locals=None, fromlist=(), level=0):
        if name == "scipy" or name.startswith("scipy."):
            raise AssertionError("cached squareform should not import scipy again")
        return original_import(name, globals, locals, fromlist, level)

    monkeypatch.setattr(builtins, "__import__", fail_scipy_import)

    assert tree_space_module._get_squareform() is squareform


def test_shared_gene_tree_taxa_does_not_slice_gene_trees():
    class NoSliceList(list):
        def __getitem__(self, key):
            if isinstance(key, slice):
                raise AssertionError("gene-tree shared taxa scan should not slice")
            return super().__getitem__(key)

    trees = NoSliceList(["t0", "t1", "t2"])
    tip_sets = {
        "t0": ("A", "B", "C", "D"),
        "t1": ("A", "B", "C"),
        "t2": ("B", "C", "E"),
    }

    assert tree_space_module._shared_gene_tree_taxa(
        trees,
        tip_sets.__getitem__,
    ) == {"B", "C"}


def test_shared_gene_tree_taxa_stops_when_empty():
    calls = []
    trees = ["t0", "t1", "t2"]
    tip_sets = {
        "t0": ("A", "B"),
        "t1": ("C", "D"),
    }

    def get_tips(tree):
        if tree == "t2":
            raise AssertionError("empty shared taxa should stop the scan")
        calls.append(tree)
        return tip_sets[tree]

    assert tree_space_module._shared_gene_tree_taxa(trees, get_tips) == set()
    assert calls == ["t0", "t1"]


class NoReversedList(list):
    def __reversed__(self):
        raise AssertionError(
            "binary copied-prune setup should push children directly"
        )


here = Path(__file__)
SAMPLE_FILES = here.parent.parent.parent.parent / "sample_files"
TREE_SIMPLE = str(SAMPLE_FILES / "tree_simple.tre")
GENE_TREES = str(SAMPLE_FILES / "gene_trees_simple.nwk")


def _base_args(**overrides):
    defaults = dict(
        trees=GENE_TREES,
        output=os.path.join(tempfile.mkdtemp(), "test_output.png"),
        metric="rf",
        method="mds",
        species_tree=None,
        k=None,
        seed=42,
        json=False,
        fig_width=None,
        fig_height=None,
        dpi=300,
        no_title=False,
        title=None,
        legend_position=None,
        ylabel_fontsize=None,
        xlabel_fontsize=None,
        title_fontsize=None,
        axis_fontsize=None,
        colors=None,
        ladderize=False,
        cladogram=False,
        circular=False,
        color_file=None,
    )
    defaults.update(overrides)
    return Namespace(**defaults)


@pytest.fixture
def default_args(tmp_path):
    return _base_args(output=str(tmp_path / "test_output.png"))


@pytest.fixture
def kf_args(tmp_path):
    return _base_args(output=str(tmp_path / "test_kf.png"), metric="kf")


@pytest.fixture
def species_tree_args(tmp_path):
    return _base_args(
        output=str(tmp_path / "test_sp.png"),
        species_tree=TREE_SIMPLE,
    )


class TestCanonicalSplit:
    def test_equal_size_returns_lexicographically_smaller_side(self):
        all_taxa = frozenset({"A", "B", "C", "D"})

        assert (
            TreeSpace._canonical_split(frozenset({"C", "D"}), all_taxa)
            == frozenset({"A", "B"})
        )
        assert (
            TreeSpace._canonical_split(frozenset({"A", "B"}), all_taxa)
            == frozenset({"A", "B"})
        )

    def test_empty_split_still_canonicalizes_to_empty_set(self):
        assert TreeSpace._canonical_split(frozenset(), frozenset()) == frozenset()


class TestTreeParsing:
    def test_loads_all_gene_trees(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        assert len(trees) == 10

    def test_parse_trees_skips_comments_and_blank_lines(self, tmp_path, default_args):
        tree_file = tmp_path / "trees.nwk"
        tree_file.write_text(
            "   # ignored\n\n  ((A,B),(C,D));  \n\t# also ignored\n((A,C),(B,D));\n"
        )
        svc = TreeSpace(default_args)

        trees = svc._parse_trees_from_source(str(tree_file))

        assert len(trees) == 2
        assert [TreeSpace._tips(tree) for tree in trees] == [
            {"A", "B", "C", "D"},
            {"A", "B", "C", "D"},
        ]

    def test_parse_tree_path_list_avoids_per_row_path_objects(
        self, tmp_path, default_args, mocker
    ):
        tree_a = tmp_path / "a.nwk"
        tree_b = tmp_path / "b.nwk"
        tree_a.write_text("((A,B),(C,D));\n")
        tree_b.write_text("((A,C),(B,D));\n")
        tree_list = tmp_path / "tree-list.txt"
        tree_list.write_text("a.nwk\nb.nwk\n")
        path_calls = 0
        original_path = tree_space_module.Path

        def counting_path(*args, **kwargs):
            nonlocal path_calls
            path_calls += 1
            return original_path(*args, **kwargs)

        mocker.patch.object(tree_space_module, "Path", side_effect=counting_path)
        svc = TreeSpace(default_args)

        trees = svc._parse_trees_from_source(str(tree_list))

        assert len(trees) == 2
        assert path_calls == 1

    def test_parse_tree_path_list_streams_before_consuming_all_rows(
        self, default_args, mocker
    ):
        read_calls = []

        class StreamingHandle:
            def __enter__(self):
                return self

            def __exit__(self, exc_type, exc, traceback):
                return False

            def __iter__(self):
                yield "a.nwk\n"
                if not read_calls:
                    raise AssertionError("path rows should parse before full cleanup")
                yield "b.nwk\n"

        class Source:
            parent = Path(".")

            def open(self):
                return StreamingHandle()

        mocker.patch.object(tree_space_module, "Path", return_value=Source())
        mocker.patch.object(tree_space_module, "_path_exists", return_value=True)

        def fake_read(source, _format):
            read_calls.append(source)
            return source

        mocker.patch.object(tree_space_module.Phylo, "read", side_effect=fake_read)
        svc = TreeSpace(default_args)

        assert svc._parse_trees_from_source("tree-list.txt") == ["a.nwk", "b.nwk"]

    def test_file_not_found(self, default_args):
        svc = TreeSpace(default_args)
        with pytest.raises(PhykitUserError):
            svc._parse_trees_from_source("no_such_file.nwk")

    def test_path_list_rejects_missing_tree(self, tmp_path, default_args):
        tree_list = tmp_path / "tree-list.txt"
        tree_list.write_text("missing-tree.nwk\n")
        svc = TreeSpace(default_args)

        with pytest.raises(PhykitUserError) as exc_info:
            svc._parse_trees_from_source(str(tree_list))

        assert exc_info.value.code == 2
        assert "missing-tree.nwk" in exc_info.value.messages[0]

    def test_empty_tree_source_is_rejected(self, tmp_path, default_args):
        tree_file = tmp_path / "empty.nwk"
        tree_file.write_text("\n# no trees\n")
        svc = TreeSpace(default_args)

        with pytest.raises(PhykitUserError) as exc_info:
            svc._parse_trees_from_source(str(tree_file))

        assert exc_info.value.code == 2
        assert exc_info.value.messages == ["No trees found in input."]

    def test_malformed_newick_is_reported_as_user_error(
        self, tmp_path, default_args, monkeypatch
    ):
        tree_file = tmp_path / "malformed.nwk"
        tree_file.write_text("((A,B),(C,D));\n")
        svc = TreeSpace(default_args)
        monkeypatch.setattr(
            tree_space_module.Phylo,
            "read",
            lambda *_args, **_kwargs: (_ for _ in ()).throw(ValueError("bad tree")),
        )

        with pytest.raises(PhykitUserError) as exc_info:
            svc._parse_trees_from_source(str(tree_file))

        assert exc_info.value.messages == ["Failed to parse Newick trees: bad tree"]

    def test_tip_lookup_falls_back_to_tree_api(self, default_args, monkeypatch):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("((A,B),(C,D));"), "newick")
        monkeypatch.setattr(Tree, "calculate_terminal_names_fast", lambda _tree: None)

        assert svc._tips(tree) == {"A", "B", "C", "D"}

    def test_prune_to_taxa_falls_back_to_individual_pruning(
        self, default_args, monkeypatch
    ):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("((A,B),(C,D));"), "newick")
        monkeypatch.setattr(Tree, "calculate_terminal_clades_fast", lambda _tree: None)
        monkeypatch.setattr(
            Tree,
            "_prune_terminal_objects_batch_standard_tree",
            lambda *_args: False,
        )

        pruned = svc._prune_to_taxa(tree, {"A", "C", "D"})

        assert {tip.name for tip in pruned.get_terminals()} == {"A", "C", "D"}

    def test_shared_taxa_requires_gene_trees(self, default_args):
        svc = TreeSpace(default_args)

        with pytest.raises(PhykitUserError) as exc_info:
            svc._get_shared_taxa([])

        assert exc_info.value.messages == ["No gene trees provided."]

    def test_shared_taxa_requires_at_least_four_taxa(self, default_args):
        svc = TreeSpace(default_args)
        trees = [
            Phylo.read(StringIO("((A,B),C);"), "newick"),
            Phylo.read(StringIO("((A,C),B);"), "newick"),
        ]

        with pytest.raises(PhykitUserError) as exc_info:
            svc._get_shared_taxa(trees)

        assert "Only 3 shared taxa found." in exc_info.value.messages

    def test_shared_taxa(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        assert len(shared) == 8

    def test_shared_taxa_uses_fast_terminal_names_for_parsed_trees(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        trees = [
            Phylo.read(StringIO("((A,B),(C,D));"), "newick"),
            Phylo.read(StringIO("((A,C),(B,D));"), "newick"),
        ]

        def fail_get_terminals(*args, **kwargs):
            raise AssertionError("parsed trees should use fast terminal names")

        for tree in trees:
            monkeypatch.setattr(tree, "get_terminals", fail_get_terminals)

        assert svc._get_shared_taxa(trees) == {"A", "B", "C", "D"}

    def test_prune_to_taxa_uses_standard_tree_batch_prune(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("(((A,B),(C,D)),((E,F),(G,H)));"), "newick")

        def fail_get_terminals(*args, **kwargs):
            raise AssertionError("parsed trees should use fast terminal clades")

        def fail_prune(*args, **kwargs):
            raise AssertionError("standard trees should use batch pruning")

        monkeypatch.setattr(tree, "get_terminals", fail_get_terminals)
        monkeypatch.setattr(tree, "prune", fail_prune)

        pruned = svc._prune_to_taxa(tree, {"A", "C", "E", "G"})

        assert set(Tree.calculate_terminal_names_fast(pruned)) == {
            "A",
            "C",
            "E",
            "G",
        }


class TestDistanceMatrix:
    def test_rf_distance_matrix_symmetric(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        np.testing.assert_array_almost_equal(dist, dist.T)

    def test_condensed_distance_vector_matches_upper_triangle_order(self):
        dist = np.array(
            [
                [0.0, 1.0, 2.0, 3.0],
                [1.0, 0.0, 4.0, 5.0],
                [2.0, 4.0, 0.0, 6.0],
                [3.0, 5.0, 6.0, 0.0],
            ],
            dtype=float,
        )

        condensed = tree_space_module._condensed_distance_vector(dist)

        np.testing.assert_array_equal(condensed, np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]))

    def test_rf_distance_matrix_diagonal_zero(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        np.testing.assert_array_almost_equal(np.diag(dist), 0.0)

    def test_rf_identical_trees_zero_distance(self, tmp_path, default_args):
        # Write two identical trees
        tree_file = tmp_path / "identical.nwk"
        tree_str = "((A,B),(C,D),(E,F));\n" * 5
        tree_file.write_text(tree_str)

        args = _base_args(
            trees=str(tree_file),
            output=str(tmp_path / "out.png"),
        )
        svc = TreeSpace(args)
        trees = svc._parse_trees_from_source(str(tree_file))
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        # All distances should be zero for identical trees
        np.testing.assert_array_almost_equal(dist, 0.0)

    def test_kf_distance_matrix(self, kf_args):
        svc = TreeSpace(kf_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "kf")
        # KF distance matrix should be symmetric
        np.testing.assert_array_almost_equal(dist, dist.T)
        # Diagonal should be zero
        np.testing.assert_array_almost_equal(np.diag(dist), 0.0)
        # KF distances should be non-negative
        assert np.all(dist >= 0)

    def test_vectorized_rf_distance_matrix_matches_pairwise_formula(self, default_args):
        svc = TreeSpace(default_args)
        split_sets = [
            {frozenset({"A", "B"}), frozenset({"C", "D"})},
            {frozenset({"A", "B"}), frozenset({"E", "F"})},
            {frozenset({"C", "D"})},
        ]

        dist = svc._build_rf_distance_matrix_from_splits(split_sets, n_taxa=6)

        expected = np.zeros((3, 3))
        for i in range(3):
            for j in range(i + 1, 3):
                expected[i, j] = svc._compute_rf_distance(
                    split_sets[i], split_sets[j], n_taxa=6
                )
                expected[j, i] = expected[i, j]
        np.testing.assert_array_equal(dist, expected)

    def test_vectorized_kf_distance_matrix_matches_pairwise_formula(self, kf_args):
        svc = TreeSpace(kf_args)
        split_lengths = [
            {frozenset({"A", "B"}): 1.0, frozenset({"C", "D"}): 2.0},
            {frozenset({"A", "B"}): 1.5, frozenset({"E", "F"}): 0.5},
            {frozenset({"C", "D"}): 2.25},
        ]

        dist = svc._build_kf_distance_matrix_from_splits(split_lengths)

        expected = np.zeros((3, 3))
        for i in range(3):
            for j in range(i + 1, 3):
                expected[i, j] = svc._compute_kf_distance(
                    split_lengths[i], split_lengths[j]
                )
                expected[j, i] = expected[i, j]
        np.testing.assert_allclose(dist, expected)

    def test_direct_postorder_preserves_left_to_right_order(self, default_args):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("((A:1,B:1):2,(C:1,D:1):3);"), "newick")

        observed = [
            clade.name if clade.name is not None else "internal"
            for clade in svc._postorder_clades_direct(tree)
        ]

        assert observed == [
            "A", "B", "internal", "C", "D", "internal", "internal",
        ]

    def test_direct_postorder_rejects_nonstandard_tree_objects(self):
        class MissingRoot:
            pass

        class MissingChildClades:
            root = type("Root", (), {"clades": [object()]})()

        assert TreeSpace._postorder_clades_direct(MissingRoot()) is None
        assert TreeSpace._postorder_clades_direct(MissingChildClades()) is None

    def test_split_extractors_fall_back_to_find_clades(
        self, monkeypatch, default_args, kf_args
    ):
        tree = Phylo.read(StringIO("((A:1,B:1):2,(C:1,D:1):3);"), "newick")
        all_taxa = frozenset({"A", "B", "C", "D"})
        monkeypatch.setattr(
            TreeSpace,
            "_postorder_clades_direct",
            lambda _self, _tree: None,
        )

        assert TreeSpace(default_args)._extract_splits(tree, all_taxa) == {
            frozenset({"A", "B"})
        }
        assert TreeSpace(kf_args)._extract_splits_with_lengths(tree, all_taxa) == {
            frozenset({"A", "B"}): 3.0
        }

    def test_split_extractors_ignore_nonshared_and_multifurcating_clades(
        self, default_args, kf_args
    ):
        tree = Phylo.read(
            StringIO("((A:1,B:1,C:1):2,(D:1,E:1):3,(F:1,G:1):4,H:1);"),
            "newick",
        )
        all_taxa = frozenset({"A", "B", "C", "D", "E", "F", "G"})

        splits = TreeSpace(default_args)._extract_splits(tree, all_taxa)
        split_lengths = TreeSpace(kf_args)._extract_splits_with_lengths(tree, all_taxa)

        assert frozenset({"A", "B", "C"}) not in splits
        assert frozenset({"A", "B", "C"}) not in split_lengths
        assert frozenset({"D", "E"}) in splits
        assert split_lengths[frozenset({"D", "E"})] == 3.0

    def test_distance_helpers_handle_minimal_and_empty_inputs(self, default_args):
        svc = TreeSpace(default_args)

        assert svc._compute_rf_distance(set(), set(), n_taxa=3) == 0.0
        np.testing.assert_array_equal(
            svc._build_rf_distance_matrix_from_splits([], n_taxa=4),
            np.zeros((0, 0)),
        )
        np.testing.assert_array_equal(
            svc._build_rf_distance_matrix_from_splits([set(), set()], n_taxa=4),
            np.zeros((2, 2)),
        )
        np.testing.assert_array_equal(
            svc._build_kf_distance_matrix_from_splits([]),
            np.zeros((0, 0)),
        )
        np.testing.assert_array_equal(
            svc._build_kf_distance_matrix_from_splits([{}, {}]),
            np.zeros((2, 2)),
        )

    def test_extract_splits_uses_direct_postorder_for_standard_tree(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("((A:1,B:1):2,(C:1,D:1):3);"), "newick")

        def fail_find_clades(*args, **kwargs):
            raise AssertionError("standard split extraction should use direct postorder")

        monkeypatch.setattr(TreeMixin, "find_clades", fail_find_clades)

        splits = svc._extract_splits(tree, frozenset({"A", "B", "C", "D"}))

        assert splits == {frozenset({"A", "B"})}

    def test_extract_splits_with_lengths_uses_direct_postorder_for_standard_tree(
        self, monkeypatch, kf_args
    ):
        svc = TreeSpace(kf_args)
        tree = Phylo.read(StringIO("((A:1,B:1):2,(C:1,D:1):3);"), "newick")

        def fail_find_clades(*args, **kwargs):
            raise AssertionError("standard split extraction should use direct postorder")

        monkeypatch.setattr(TreeMixin, "find_clades", fail_find_clades)

        splits = svc._extract_splits_with_lengths(
            tree,
            frozenset({"A", "B", "C", "D"}),
        )

        assert splits == {frozenset({"A", "B"}): 3.0}

    def test_extract_splits_handles_mixed_child_counts(self, default_args):
        svc = TreeSpace(default_args)
        tree = Phylo.read(
            StringIO("(((A:1):2,((B:3,C:4):5,D:6):7):8,E:9,F:10);"),
            "newick",
        )

        splits = svc._extract_splits(
            tree,
            frozenset({"A", "B", "C", "D", "E", "F"}),
        )

        assert splits == {
            frozenset({"B", "C"}),
            frozenset({"A", "E", "F"}),
            frozenset({"E", "F"}),
        }

    def test_extract_splits_with_lengths_handles_mixed_child_counts(self, kf_args):
        svc = TreeSpace(kf_args)
        tree = Phylo.read(
            StringIO("(((A:1):2,((B:3,C:4):5,D:6):7):8,E:9,F:10);"),
            "newick",
        )

        splits = svc._extract_splits_with_lengths(
            tree,
            frozenset({"A", "B", "C", "D", "E", "F"}),
        )

        assert splits == {
            frozenset({"B", "C"}): 5.0,
            frozenset({"A", "E", "F"}): 7.0,
            frozenset({"E", "F"}): 8.0,
        }

    def test_extract_splits_handles_trifurcating_root_child_pairs(
        self, monkeypatch, default_args, kf_args
    ):
        tree = Phylo.read(
            StringIO("((A:1,B:1):2,(C:1,D:1):3,(E:1,F:1):4);"),
            "newick",
        )
        all_taxa = frozenset({"A", "B", "C", "D", "E", "F"})

        def fail_find_clades(*args, **kwargs):
            raise AssertionError("standard split extraction should use direct postorder")

        monkeypatch.setattr(TreeMixin, "find_clades", fail_find_clades)

        svc = TreeSpace(default_args)
        kf_svc = TreeSpace(kf_args)
        expected_splits = {
            frozenset({"A", "B"}),
            frozenset({"C", "D"}),
            frozenset({"E", "F"}),
        }

        assert svc._extract_splits(tree, all_taxa) == expected_splits
        assert kf_svc._extract_splits_with_lengths(tree, all_taxa) == {
            frozenset({"A", "B"}): 2.0,
            frozenset({"C", "D"}): 3.0,
            frozenset({"E", "F"}): 4.0,
        }

    def test_build_distance_matrix_skips_copy_when_no_pruning_needed(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        trees = [
            Phylo.read(StringIO("((A,B),(C,D));"), "newick"),
            Phylo.read(StringIO("((A,C),(B,D));"), "newick"),
        ]

        def fail_copy(*args, **kwargs):
            raise AssertionError("tree copy should not be needed")

        monkeypatch.setattr("phykit.services.tree.tree_space.pickle.dumps", fail_copy)

        dist = svc._build_distance_matrix(trees, {"A", "B", "C", "D"}, "rf")

        assert dist.shape == (2, 2)
        np.testing.assert_array_equal(np.diag(dist), 0.0)

    def test_build_distance_matrix_skips_terminal_collection_when_no_pruning_needed(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        trees = [
            Phylo.read(StringIO("((A,B),(C,D));"), "newick"),
            Phylo.read(StringIO("((A,C),(B,D));"), "newick"),
        ]

        def fail_get_terminals(*args, **kwargs):
            raise AssertionError("no-prune setup should use fast terminal names")

        for tree in trees:
            monkeypatch.setattr(tree, "get_terminals", fail_get_terminals)

        dist = svc._build_distance_matrix(trees, {"A", "B", "C", "D"}, "rf")

        assert dist.shape == (2, 2)
        np.testing.assert_array_equal(np.diag(dist), 0.0)

    def test_build_distance_matrix_batch_prunes_copied_terminal_objects(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        trees = [
            Phylo.read(StringIO("((A,B),(C,D),(E,F));"), "newick"),
            Phylo.read(StringIO("((A,C),(B,D),(E,F));"), "newick"),
        ]

        def fail_get_terminals(*args, **kwargs):
            raise AssertionError("copied-prune setup should use direct traversal")

        def fail_prune(*args, **kwargs):
            raise AssertionError("copied-prune setup should use batch pruning")

        monkeypatch.setattr(TreeMixin, "get_terminals", fail_get_terminals)
        monkeypatch.setattr(TreeMixin, "prune", fail_prune)

        dist = svc._build_distance_matrix(trees, {"A", "B", "C", "D"}, "rf")

        assert dist.shape == (2, 2)
        np.testing.assert_array_equal(np.diag(dist), 0.0)
        assert set(Tree.calculate_terminal_names_fast(trees[0])) == {
            "A", "B", "C", "D", "E", "F"
        }

    def test_build_distance_matrix_kf_prune_setup_avoids_reversed_binary_children(
        self, kf_args
    ):
        svc = TreeSpace(kf_args)
        trees = [
            Phylo.read(StringIO("((A:1,E:1):1,(B:1,(C:1,D:1):1):1);"), "newick"),
            Phylo.read(StringIO("((A:1,E:1):1,(B:1,(C:1,D:1):1):1);"), "newick"),
        ]
        for tree in trees:
            for clade in tree.find_clades(order="preorder"):
                if len(clade.clades) == 2:
                    clade.clades = NoReversedList(clade.clades)

        dist = svc._build_distance_matrix(trees, {"A", "B", "C", "D"}, "kf")

        assert dist.shape == (2, 2)
        np.testing.assert_array_equal(np.diag(dist), 0.0)

    def test_rf_distance_matrix_extracts_shared_splits_without_copying(
        self, monkeypatch, default_args
    ):
        svc = TreeSpace(default_args)
        tree = Phylo.read(StringIO("((A:1,E:1):1,(B:1,(C:1,D:1):1):1);"), "newick")
        shared_taxa = {"A", "B", "C", "D"}
        pruned = Phylo.read(StringIO("((A:1,E:1):1,(B:1,(C:1,D:1):1):1);"), "newick")
        for tip in [tip.name for tip in pruned.get_terminals() if tip.name not in shared_taxa]:
            pruned.prune(tip)
        expected_splits = svc._extract_splits(pruned, frozenset(shared_taxa))

        def fail_copy(*_args, **_kwargs):
            raise AssertionError("RF split extraction should not copy-prune trees")

        monkeypatch.setattr("phykit.services.tree.tree_space.pickle.dumps", fail_copy)

        dist = svc._build_distance_matrix([tree, pruned], shared_taxa, "rf")

        observed_splits = svc._extract_splits(tree, frozenset(shared_taxa))
        assert observed_splits == expected_splits
        assert dist.shape == (2, 2)
        np.testing.assert_array_equal(np.diag(dist), 0.0)


class TestDimensionalityReduction:
    def test_mds_output_shape(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        coords = svc._reduce_dimensions(dist, "mds", 42)
        assert coords.shape == (10, 2)

    def test_mds_matches_random_start_smacof_without_warnings(
        self, default_args
    ):
        import inspect
        import warnings

        from sklearn.manifold import MDS, smacof

        rng = np.random.default_rng(0)
        upper = np.triu(rng.integers(1, 12, size=(12, 12)) * 2.0, 1)
        dist = upper + upper.T
        renamed = "metric_mds" in inspect.signature(MDS).parameters

        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            if renamed and inspect.signature(MDS).parameters["n_init"].default != 1:
                # scikit-learn 1.8 warns about its own changing n_init default.
                warnings.filterwarnings("ignore", message=".*n_init.*")
            coords = TreeSpace(default_args)._reduce_dimensions(dist, "mds", 42)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FutureWarning)
            n_init = MDS().n_init if renamed else 4
            expected, _ = smacof(
                dist,
                n_components=2,
                n_init=4 if n_init == "warn" else n_init,
                random_state=42,
                eps=MDS().eps,
                normalized_stress="auto",
            )
        np.testing.assert_allclose(coords, expected)

    def test_mds_options_for_old_and_new_scikit_learn(self):
        class OldMDS:
            def __init__(self, n_components=2, *, metric=True, n_init=4,
                         random_state=None, dissimilarity="euclidean"):
                pass

        class NewMDS:
            def __init__(self, n_components=2, *, metric_mds=True, n_init=1,
                         init="classical_mds", random_state=None,
                         metric="euclidean"):
                pass

        old = TreeSpace._mds_options(OldMDS)
        new = TreeSpace._mds_options(NewMDS)
        assert old == {"dissimilarity": "precomputed", "n_init": 4}
        assert new == {"metric": "precomputed", "init": "random"}
        OldMDS(**old)
        NewMDS(**new)

    def test_tsne_output_shape(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        coords = svc._reduce_dimensions(dist, "tsne", 42)
        assert coords.shape == (10, 2)

    def test_umap_reports_missing_optional_dependency(
        self, default_args, monkeypatch
    ):
        svc = TreeSpace(default_args)
        monkeypatch.setitem(sys.modules, "umap", None)

        with pytest.raises(PhykitUserError) as exc_info:
            svc._reduce_dimensions(np.zeros((4, 4)), "umap", 42)

        assert "umap-learn is required" in exc_info.value.messages[0]

    def test_umap_uses_precomputed_distances(self, default_args, monkeypatch):
        calls = {}

        class FakeUMAP:
            def __init__(self, **kwargs):
                calls["kwargs"] = kwargs

            def fit_transform(self, matrix):
                calls["matrix"] = matrix
                return np.ones((len(matrix), 2))

        fake_module = type("FakeUmapModule", (), {"UMAP": FakeUMAP})()
        monkeypatch.setitem(sys.modules, "umap", fake_module)
        matrix = np.zeros((4, 4))

        coords = TreeSpace(default_args)._reduce_dimensions(matrix, "umap", 7)

        np.testing.assert_array_equal(coords, np.ones((4, 2)))
        assert calls == {
            "kwargs": {
                "n_components": 2,
                "metric": "precomputed",
                "random_state": 7,
            },
            "matrix": matrix,
        }


class TestClustering:
    def test_clustering_labels_valid(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        labels, k = svc._spectral_cluster(dist, None, 42)
        assert len(labels) == 10
        assert all(0 <= label < k for label in labels)
        assert k >= 2

    def test_spectral_cluster_uses_condensed_distances(
        self, default_args, monkeypatch
    ):
        svc = TreeSpace(default_args)
        dist = np.array(
            [
                [0.0, 0.1, 0.2, 4.0],
                [0.1, 0.0, 0.3, 4.1],
                [0.2, 0.3, 0.0, 4.2],
                [4.0, 4.1, 4.2, 0.0],
            ]
        )
        original_condensed = tree_space_module._condensed_distance_vector
        calls = []

        def condensed_spy(matrix):
            calls.append(matrix.shape)
            return original_condensed(matrix)

        def fail_triu_indices(*_args, **_kwargs):
            raise AssertionError(
                "spectral clustering should avoid triangular index arrays"
            )

        monkeypatch.setattr(
            tree_space_module,
            "_condensed_distance_vector",
            condensed_spy,
        )
        monkeypatch.setattr(tree_space_module.np, "triu_indices", fail_triu_indices)

        labels, k = svc._spectral_cluster(dist, 2, 42)

        assert calls == [(4, 4)]
        assert len(labels) == 4
        assert k == 2

    def test_spectral_cluster_zero_median_uses_direct_nonzero_mean(
        self, default_args, monkeypatch
    ):
        svc = TreeSpace(default_args)
        dist = np.array(
            [
                [0.0, 0.0, 0.0, 4.0],
                [0.0, 0.0, 0.0, 4.0],
                [0.0, 0.0, 0.0, 4.0],
                [4.0, 4.0, 4.0, 0.0],
            ]
        )

        def fail_mean(*_args, **_kwargs):
            raise AssertionError("zero-median fallback should use ndarray.mean")

        monkeypatch.setattr(tree_space_module.np, "mean", fail_mean, raising=False)

        labels, k = svc._spectral_cluster(dist, 2, 42)

        assert len(labels) == 4
        assert k == 2

    def test_auto_k_detection(self, default_args):
        svc = TreeSpace(default_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        shared = svc._get_shared_taxa(trees)
        dist = svc._build_distance_matrix(trees, shared, "rf")
        labels, k = svc._spectral_cluster(dist, None, 42)
        # k should be a reasonable number
        assert 2 <= k <= len(trees) // 2

    def test_auto_k_handles_two_samples(self, default_args):
        affinity = np.eye(2)

        assert TreeSpace(default_args)._auto_detect_k(affinity) == 2

    def test_spectral_cluster_handles_all_zero_distances(self, default_args):
        labels, k = TreeSpace(default_args)._spectral_cluster(
            np.zeros((4, 4)),
            2,
            None,
        )

        assert len(labels) == 4
        assert k == 2

    def test_auto_detect_k_matches_dense_laplacian_reference(
        self, default_args, monkeypatch
    ):
        import phykit.services.tree.tree_space as ts

        svc = TreeSpace(default_args)
        rng = np.random.default_rng(20260623)
        points = rng.normal(size=(24, 4))
        distances = np.sqrt(
            np.sum((points[:, None, :] - points[None, :, :]) ** 2, axis=2)
        )
        affinity = np.exp(-(distances ** 2) / (2 * np.median(distances) ** 2))
        np.fill_diagonal(affinity, 1.0)

        d_inv_sqrt = 1.0 / np.sqrt(np.maximum(np.sum(affinity, axis=1), 1e-10))
        D_inv_sqrt = np.diag(d_inv_sqrt)
        dense_laplacian = np.eye(affinity.shape[0]) - (
            D_inv_sqrt @ affinity @ D_inv_sqrt
        )
        eigenvalues = np.sort(np.linalg.eigvalsh(dense_laplacian))
        max_k = min(10, affinity.shape[0] // 2)
        expected_eigengaps = np.diff(eigenvalues[: max_k + 1])
        expected_k = int(np.argmax(expected_eigengaps[1:max_k]) + 2)
        expected_k = max(2, min(expected_k, affinity.shape[0] // 2))

        original_diag = ts.np.diag

        def diag_without_vector_to_matrix(a, *args, **kwargs):
            arr = np.asarray(a)
            if arr.ndim == 1:
                raise AssertionError("auto-K should not allocate D_inv")
            return original_diag(a, *args, **kwargs)

        monkeypatch.setattr(ts.np, "diag", diag_without_vector_to_matrix)
        monkeypatch.setattr(
            ts.np,
            "sum",
            lambda *_args, **_kwargs: (_ for _ in ()).throw(
                AssertionError("auto-K should use ndarray row sums")
            ),
        )
        assert svc._auto_detect_k(affinity) == expected_k


class TestSpeciesTree:
    def test_species_tree_included(self, species_tree_args):
        svc = TreeSpace(species_tree_args)
        trees = svc._parse_trees_from_source(GENE_TREES)
        from Bio import Phylo
        sp_tree = Phylo.read(TREE_SIMPLE, "newick")
        shared = svc._get_shared_taxa(trees, sp_tree)
        all_trees = list(trees) + [sp_tree]
        dist = svc._build_distance_matrix(all_trees, shared, "rf")
        coords = svc._reduce_dimensions(dist, "mds", 42)
        # Should have 11 points (10 gene trees + 1 species tree)
        assert coords.shape == (11, 2)


class TestVisualization:
    def test_scatter_plot_marks_species_tree_and_skips_empty_cluster(
        self, tmp_path, default_args
    ):
        output = tmp_path / "tree-space-species.png"
        svc = TreeSpace(default_args)
        coords = np.array(
            [
                [0.0, 0.0],
                [1.0, 1.0],
                [0.5, 0.5],
            ]
        )
        labels = np.array([0, 0, 1])

        svc._plot(coords, labels, k=2, species_tree_idx=2, output_path=str(output))

        assert output.exists()
        assert output.stat().st_size > 0

    def test_heatmap_writes_clustered_distance_plot(self, tmp_path, default_args):
        output = tmp_path / "tree-space-heatmap.png"
        svc = TreeSpace(default_args)
        dist = np.array(
            [
                [0.0, 0.1, 0.8, 0.9],
                [0.1, 0.0, 0.7, 0.8],
                [0.8, 0.7, 0.0, 0.2],
                [0.9, 0.8, 0.2, 0.0],
            ]
        )

        svc._plot_heatmap(
            dist,
            ["tree_1", "tree_2", "tree_3", "tree_4"],
            str(output),
        )

        assert output.exists()
        assert output.stat().st_size > 0


class TestEndToEnd:
    @patch("builtins.print")
    def test_creates_png(self, mocked_print, tmp_path):
        output = tmp_path / "tree_space.png"
        args = _base_args(output=str(output), seed=42)
        svc = TreeSpace(args)
        svc.run()
        assert output.exists()
        assert output.stat().st_size > 0

    def test_write_distance_matrix_preserves_csv_format(self, tmp_path):
        output = tmp_path / "dist.csv"
        dist = np.array([
            [0.0, 1.2345678, 2.0],
            [1.2345678, 0.0, 3.5],
            [2.0, 3.5, 0.0],
        ])

        TreeSpace._write_distance_matrix(
            dist,
            ["tree_a", "tree_b", "tree_c"],
            str(output),
        )

        assert output.read_text() == (
            ",tree_a,tree_b,tree_c\n"
            "tree_a,0.000000,1.234568,2.000000\n"
            "tree_b,1.234568,0.000000,3.500000\n"
            "tree_c,2.000000,3.500000,0.000000\n"
        )

    def test_print_text_output_batches_cluster_rows(self, tmp_path, mocker):
        output = tmp_path / "tree_space.png"
        distance_matrix = tmp_path / "dist.csv"
        args = _base_args(
            output=str(output),
            distance_matrix=str(distance_matrix),
            metric="kf",
            method="pcoa",
        )
        svc = TreeSpace(args)
        printed = mocker.patch("builtins.print")

        svc._print_text_output(
            n_gene_trees=7,
            n_taxa=4,
            k=2,
            k_method="user-specified",
            clusters_info=[
                {"id": 1, "n_trees": 3},
                {"id": 2, "n_trees": 4},
            ],
            species_tree_cluster=2,
            plot_mode="heatmap",
        )

        printed.assert_called_once_with(
            "Tree Space Analysis\n"
            "Method: PCOA\n"
            "Metric: KF\n"
            "Gene trees: 7\n"
            "Shared taxa: 4\n"
            "Clusters: 2 (user-specified)\n"
            "  Cluster 1: 3 trees\n"
            "  Cluster 2: 4 trees\n"
            "Species tree: Cluster 2\n"
            "Plot mode: heatmap\n"
            f"Output: {output}\n"
            f"Distance matrix: {distance_matrix}"
        )

    @patch("builtins.print")
    def test_json_output(self, mocked_print, tmp_path):
        output = tmp_path / "tree_space.png"
        args = _base_args(output=str(output), seed=42, json=True)
        svc = TreeSpace(args)
        svc.run()

        # Find the JSON output call
        json_str = mocked_print.call_args.args[0]
        payload = json.loads(json_str)
        assert payload["method"] == "mds"
        assert payload["metric"] == "rf"
        assert payload["n_trees"] == 10
        assert payload["n_taxa"] == 8
        assert "n_clusters" in payload
        assert "clusters" in payload
        assert "coordinates" in payload
        assert len(payload["coordinates"]) == 10
        assert payload["output_file"] == str(output)

    def test_rejects_fewer_than_three_gene_trees(self, tmp_path):
        tree_file = tmp_path / "two-trees.nwk"
        tree_file.write_text("((A,B),(C,D));\n((A,C),(B,D));\n")
        svc = TreeSpace(
            _base_args(
                trees=str(tree_file),
                output=str(tmp_path / "unused.png"),
            )
        )

        with pytest.raises(PhykitUserError) as exc_info:
            svc.run()

        assert exc_info.value.messages == [
            "At least 3 gene trees are required for tree space analysis.",
            "Only 2 tree(s) found.",
        ]

    @patch("builtins.print")
    def test_heatmap_species_tree_distance_matrix_and_json_output(
        self, mocked_print, tmp_path
    ):
        output = tmp_path / "tree-space-heatmap.png"
        distance_matrix = tmp_path / "tree-distances.csv"
        svc = TreeSpace(
            _base_args(
                output=str(output),
                species_tree=TREE_SIMPLE,
                heatmap=True,
                distance_matrix=str(distance_matrix),
                json=True,
                k=2,
                seed=42,
            )
        )

        svc.run()

        payload = json.loads(mocked_print.call_args.args[0])
        assert payload["n_trees"] == 10
        assert payload["n_clusters"] == 2
        assert payload["species_tree_cluster"] in {1, 2}
        assert output.exists()
        csv_lines = distance_matrix.read_text().splitlines()
        assert csv_lines[0].endswith(",species_tree")
        assert len(csv_lines) == 12

    def test_json_coordinates_vectorizes_rounding(self, monkeypatch):
        def fail_round(*_args, **_kwargs):
            raise AssertionError("coordinate JSON rounding should be vectorized")

        monkeypatch.setattr("builtins.round", fail_round)

        coords = np.array(
            [
                [0.1234567, 1.7654321],
                [2.0, 3.3333333],
                [9.0, 9.0],
            ]
        )

        assert TreeSpace._json_coordinates(coords, 2) == [
            [0.123457, 1.765432],
            [2.0, 3.333333],
        ]
