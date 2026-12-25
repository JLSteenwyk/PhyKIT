"""Per-site classifications shared by the alignment site commands."""

from __future__ import annotations

from collections import Counter

from ...helpers._lazy_numpy import LazyNumpy as _LazyNumpy


np = _LazyNumpy()
_BLOCK_SIZE = 128
NO_DATA = "Not_pis_vs_cs"
CONSTANT = "constant_site"
VARIABLE = "variable_site"
INFORMATIVE = "parsimony_informative_site_and_variable_site"


def _label(counts) -> str:
    if len(counts) > 1:
        recurrent = sum(count >= 2 for count in counts)
        return INFORMATIVE if recurrent >= 2 else VARIABLE
    return CONSTANT if counts else NO_DATA


def classify_sites(alignment, gap_chars) -> list[str]:
    """Return one label per site, ignoring case and gap characters."""
    sequences = [str(record.seq).upper() for record in alignment]
    length = alignment.get_alignment_length()
    try:
        data = "".join(sequences).encode("ascii")
    except UnicodeEncodeError:
        gaps = set(gap_chars)
        columns = (Counter(column) for column in zip(*sequences))
        return [
            _label([n for char, n in counts.items() if char not in gaps])
            for counts in columns
        ]

    matrix = np.frombuffer(data, dtype=np.uint8).reshape(len(sequences), length)
    gap_codes = [ord(char) for char in gap_chars]
    labels = []
    for start in range(0, length, _BLOCK_SIZE):
        block = matrix[:, start:start + _BLOCK_SIZE]
        width = block.shape[1]
        encoded = block + np.arange(width, dtype=np.int64) * 256
        counts = np.bincount(encoded.ravel(), minlength=width * 256)
        counts = counts.reshape(width, 256)
        counts[:, gap_codes] = 0
        observed = np.count_nonzero(counts, axis=1)
        recurrent = np.count_nonzero(counts >= 2, axis=1)
        block_labels = np.full(width, NO_DATA, dtype=object)
        block_labels[observed == 1] = CONSTANT
        block_labels[observed > 1] = VARIABLE
        block_labels[recurrent >= 2] = INFORMATIVE
        labels.extend(block_labels.tolist())
    return labels


def print_site_classes(labels: list[str]) -> None:
    try:
        if labels:
            print("\n".join(f"{site}\t{label}" for site, label in enumerate(labels)))
    except BrokenPipeError:
        pass


def site_class_rows(labels: list[str]) -> list[dict[str, object]]:
    return [
        {"site_index": site, "classification": label}
        for site, label in enumerate(labels)
    ]
