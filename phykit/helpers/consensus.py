"""Strict and majority-rule consensus of trees with the same taxa.

The rules follow Bio.Phylo.Consensus (Biopython), which gives the same results
when every tree lists its taxa in the same order. Biopython numbers the taxa of
each tree separately, so it confuses clades when the order differs. Here, every
tree uses the taxon positions of the first tree.

A clade is an integer with one bit per taxon. The first taxon is the highest bit.
"""

from __future__ import annotations


def _taxon_bits(names: list[str]) -> dict[str, int]:
    bits: dict[str, int] = {}
    top = len(names) - 1
    for position, name in enumerate(names):
        bits[name] = bits.get(name, 0) | (1 << (top - position))
    return bits


def _preorder(tree) -> list:
    clades = []
    stack = [tree.root]
    while stack:
        clade = stack.pop()
        clades.append(clade)
        stack.extend(reversed(clade.clades))
    return clades


def _count_clades(trees, bits: dict[str, int]) -> dict[int, tuple[int, float]]:
    """Map each clade to its number of occurrences and summed branch length."""
    counts: dict[int, tuple[int, float]] = {}
    for tree in trees:
        clades = _preorder(tree)
        masks = {}
        for clade in reversed(clades):
            if clade.clades:
                mask = 0
                for child in clade.clades:
                    mask |= masks[id(child)]
            else:
                mask = bits.get(clade.name)
                if mask is None:
                    raise ValueError("Taxa in the input trees should be identical")
            masks[id(clade)] = mask
        for clade in clades:
            if not clade.clades:
                continue
            mask = masks[id(clade)]
            count, total = counts.get(mask, (0, 0))
            counts[mask] = (count + 1, total + (clade.branch_length or 0))
    return counts


def _prepare(trees):
    trees = list(trees)
    terminals = [clade for clade in _preorder(trees[0]) if not clade.clades]
    bits = _taxon_bits([terminal.name for terminal in terminals])
    counts = _count_clades(trees, bits)
    everything = (1 << len(terminals)) - 1
    if everything not in counts:
        raise ValueError("Taxa in the input trees should be identical")

    top = len(terminals) - 1

    def members(mask: int) -> list:
        return [t for i, t in enumerate(terminals) if mask >> (top - i) & 1]

    return trees, terminals, counts, everything, members


def _without(clades: list, removed: list) -> list:
    removed_ids = {id(clade) for clade in removed}
    return [clade for clade in clades if id(clade) not in removed_ids]


def strict_consensus(trees):
    """Build a tree of the clades that occur in every tree."""
    from Bio.Phylo import BaseTree

    trees, terminals, counts, everything, members = _prepare(trees)
    shared = [mask for mask, (count, _) in counts.items() if count == len(trees)]
    shared.sort(key=int.bit_count, reverse=True)

    root = BaseTree.Clade(clades=list(terminals))
    # Keys are the taxa that are still attached directly to each clade.
    placed = {everything: root}
    for mask in shared:
        if mask == everything:
            continue
        taxa = members(mask)
        clade = BaseTree.Clade(clades=list(taxa))
        for unresolved, parent in placed.items():
            if mask & ~unresolved == 0:
                del placed[unresolved]
                parent.clades = _without(parent.clades, taxa)
                parent.clades.append(clade)
                placed[unresolved ^ mask] = parent
                break
        placed[mask] = clade
    return BaseTree.Tree(root=root)


def majority_consensus(trees, cutoff: float = 0.5):
    """Build a tree of the clades that occur in at least ``cutoff`` of the trees.

    Clades are added from most to least frequent. Clades that conflict with an
    earlier one are left out, which can only happen when ``cutoff`` is 0.5 or
    less. Branch lengths are means over the trees that contain the clade, and
    confidence values are percentages of trees.
    """
    from Bio.Phylo import BaseTree

    trees, terminals, counts, everything, members = _prepare(trees)
    ranked = sorted(
        counts, key=lambda mask: (counts[mask][0], mask.bit_count(), mask), reverse=True
    )
    ranked.remove(everything)

    root = BaseTree.Clade(clades=list(terminals))
    placed = {everything: root}
    for mask in ranked:
        count, total = counts[mask]
        confidence = 100.0 * count / len(trees)
        if confidence < cutoff * 100.0:
            break

        parent_mask = everything
        children = []
        for other in sorted(placed, key=int.bit_count, reverse=True):
            overlap = mask & other
            if overlap == mask:
                parent_mask = other
            elif overlap == other:
                if not any(child & other for child in children):
                    children.append(other)
            elif overlap:
                break
        else:
            taxa = members(mask)
            clade = BaseTree.Clade(
                branch_length=total / count, clades=list(taxa), confidence=confidence
            )
            parent = placed.pop(parent_mask)
            parent.clades = _without(parent.clades, taxa)
            parent.clades.append(clade)
            placed[parent_mask] = parent

            nested = 0
            for child_mask in children:
                nested |= child_mask
                child = placed[child_mask]
                parent.clades = _without(parent.clades, [child])
                clade.clades.append(child)
            if nested:
                clade.clades = _without(clade.clades, members(nested))
            placed[mask] = clade
            if len(placed) == len(terminals) - 1 or (
                len(placed) == len(terminals) - 2 and len(root.clades) == 3
            ):
                break
    return BaseTree.Tree(root=root)
