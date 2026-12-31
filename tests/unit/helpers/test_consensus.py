"""Consensus trees compared with direct counts and, where valid, Biopython."""

from collections import Counter
from io import StringIO
import random

import pytest
from Bio import Phylo
from Bio.Phylo import Consensus as BioConsensus

from phykit.helpers.consensus import majority_consensus, strict_consensus


def read(newick):
    return Phylo.read(StringIO(newick), "newick")


def taxa(clade):
    return frozenset(tip.name for tip in clade.get_terminals())


def clades(tree):
    return {taxa(clade): clade for clade in tree.get_nonterminals()}


def shuffled(tree, rng):
    for clade in tree.get_nonterminals():
        rng.shuffle(clade.clades)
    return tree


def random_newicks(rng):
    """Trees that share most groups, with some polytomies."""
    names = [f"t{i}" for i in range(rng.randint(3, 10))]

    def join(nodes, stop):
        nodes = list(nodes)
        while len(nodes) > stop:
            size = min(len(nodes), rng.choice([2, 2, 3]))
            picked = [nodes.pop(rng.randrange(len(nodes))) for _ in range(size)]
            nodes.append(f"({','.join(picked)}):{rng.random():.4f}")
        return nodes

    lengths = [f"{name}:{rng.random():.4f}" for name in names]
    half = len(names) // 2
    return [
        "(" + ",".join(join(lengths[:half], 1) + join(lengths[half:], 2)) + ");"
        for _ in range(rng.randint(1, 7))
    ]


def test_clade_counts_do_not_depend_on_taxon_order():
    rng = random.Random(1)
    for _ in range(150):
        newicks = random_newicks(rng)
        trees = [read(newick) for newick in newicks]
        counts = Counter(taxa(c) for tree in trees for c in tree.get_nonterminals())
        lengths = Counter()
        for tree in trees:
            for clade in tree.get_nonterminals():
                lengths[taxa(clade)] += clade.branch_length or 0

        strict = clades(strict_consensus(trees))
        assert set(strict) == {c for c, n in counts.items() if n == len(trees)}

        majority = clades(majority_consensus([read(n) for n in newicks]))
        found = set(majority)
        assert all(counts[clade] * 2 >= len(trees) for clade in found)
        # A fully resolved unrooted tree is complete with one clade left out.
        missing = {c for c, n in counts.items() if n * 2 > len(trees)} - found
        everything = taxa(trees[0])
        assert not missing or len(found) == len(everything) - 2
        for clade, node in majority.items():
            if clade != everything:
                assert node.confidence == pytest.approx(100 * counts[clade] / len(trees))
                assert node.branch_length == pytest.approx(lengths[clade] / counts[clade])

        first = read(newicks[0])
        reordered = [first] + [shuffled(read(n), rng) for n in newicks[1:]]
        expected = majority_consensus([read(n) for n in newicks]).format("newick")
        assert majority_consensus(reordered).format("newick") == expected


@pytest.mark.parametrize("cutoff", [0, 0.5, 0.8])
def test_matches_biopython_when_trees_share_taxon_order(cutoff):
    newicks = [
        "((((A:1,B:2):3,C:1):2,D:1):1,(E:1,F:2):1,G:4);",
        "(((A:2,B:2):1,(C:1,D:1):2):2,(E:1,F:2):3,G:4);",
        "((A:2,(B:2,C:1):1,D:1):2,E:1,(F:2,G:4):5);",
        "(A:2,B:2,C:1,(D:1,(E:1,F:2):2):1,G:4);",
    ]

    def trees():
        return [read(newick) for newick in newicks]

    assert majority_consensus(trees(), cutoff).format("newick") == (
        BioConsensus.majority_consensus(trees(), cutoff).format("newick")
    )
    assert strict_consensus(trees()).format("newick") == (
        BioConsensus.strict_consensus(trees()).format("newick")
    )


@pytest.mark.parametrize("build", [strict_consensus, majority_consensus])
def test_different_taxa_are_rejected(build):
    with pytest.raises(ValueError, match="identical"):
        build([read("((A,B),(C,D));"), read("((A,B),(C,E));")])
