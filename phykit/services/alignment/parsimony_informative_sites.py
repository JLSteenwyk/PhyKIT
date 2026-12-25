from __future__ import annotations

from collections import Counter

from ._site_classes import classify_sites, print_site_classes, site_class_rows
from .base import Alignment
from ...helpers._lazy_numpy import LazyNumpy as _LazyNumpy


def print_json(*args, **kwargs):
    from ...helpers.json_output import print_json as _print_json

    return _print_json(*args, **kwargs)

np = _LazyNumpy()
_DNA_GAP_CODES = None
_PROTEIN_GAP_CODES = None
_DNA_GAP_BYTES = b"-?*XN"
_PROTEIN_GAP_BYTES = b"-?*X"
_DNA_GAP_CHARS = frozenset("-?*XN")
_PROTEIN_GAP_CHARS = frozenset("-?*X")
_DNA_STANDARD_CODES = (65, 67, 71, 84)  # A, C, G, T
_ASCII_PI_BLOCK_SIZE = 128
_PARSIMONY_INFORMATIVE_SCALAR_MAX_CELLS = 8192


def _get_gap_codes(is_protein: bool):
    global _DNA_GAP_CODES, _PROTEIN_GAP_CODES
    if is_protein:
        if _PROTEIN_GAP_CODES is None:
            _PROTEIN_GAP_CODES = np.frombuffer(b"-?*X", dtype=np.uint8)
        return _PROTEIN_GAP_CODES

    if _DNA_GAP_CODES is None:
        _DNA_GAP_CODES = np.frombuffer(b"-?*XN", dtype=np.uint8)
    return _DNA_GAP_CODES


def _count_ascii_parsimony_informative_sites(
    alignment_array,
    valid_mask=None,
    block_size: int = _ASCII_PI_BLOCK_SIZE,
) -> int:
    aln_len = alignment_array.shape[1]
    pi_sites = 0
    for start in range(0, aln_len, block_size):
        stop = min(aln_len, start + block_size)
        block = alignment_array[:, start:stop]
        column_offsets = np.arange(stop - start, dtype=np.uint32) * 256
        encoded = (block + column_offsets).ravel()
        if valid_mask is not None:
            valid_block = valid_mask[:, start:stop]
            encoded = encoded[valid_block.ravel()]
        counts = np.bincount(
            encoded,
            minlength=(stop - start) * 256,
        ).reshape(stop - start, 256)
        recurrent_symbol_counts = np.count_nonzero(counts >= 2, axis=1)
        pi_sites += int(np.count_nonzero(recurrent_symbol_counts >= 2))
    return pi_sites


def _count_clean_dna_parsimony_informative_sites(alignment_array) -> int | None:
    num_records = alignment_array.shape[0]
    if num_records <= 0xFFFF:
        count_dtype = np.uint16
    elif num_records <= 0xFFFFFFFF:
        count_dtype = np.uint32
    else:
        count_dtype = np.uint64

    recurrent = np.zeros(alignment_array.shape[1], dtype=np.uint8)
    standard_total = np.zeros(alignment_array.shape[1], dtype=count_dtype)
    for code in _DNA_STANDARD_CODES:
        counts = (alignment_array == code).sum(axis=0, dtype=count_dtype)
        standard_total += counts
        recurrent += counts >= 2

    if int(standard_total.sum()) != alignment_array.size:
        return None
    return int(np.count_nonzero(recurrent >= 2))


def _count_parsimony_informative_sites_scalar(
    sequences: list[str],
    aln_len: int,
    is_protein: bool,
) -> int | None:
    if (
        not sequences
        or (len(sequences) * aln_len) > _PARSIMONY_INFORMATIVE_SCALAR_MAX_CELLS
    ):
        return None
    if any(len(sequence) != aln_len for sequence in sequences):
        return None

    gap_chars = _PROTEIN_GAP_CHARS if is_protein else _DNA_GAP_CHARS
    pi_sites = 0
    for column_idx in range(aln_len):
        counts = {}
        recurrent_symbol_count = 0
        for sequence in sequences:
            char = sequence[column_idx]
            if char in gap_chars:
                continue
            count = counts.get(char, 0) + 1
            counts[char] = count
            if count == 2:
                recurrent_symbol_count += 1
                if recurrent_symbol_count >= 2:
                    pi_sites += 1
                    break
    return pi_sites


class ParsimonyInformative(Alignment):
    def __init__(self, args) -> None:
        parsed = self.process_args(args)
        super().__init__(
            alignment_file_path=parsed["alignment_file_path"],
            verbose=parsed["verbose"],
        )
        self.sequence_type = parsed["sequence_type"]
        self.json_output = parsed["json_output"]

    def run(self):
        alignment, _, is_protein = self.get_alignment_and_format()
        if self.sequence_type != "auto":
            is_protein = self.sequence_type == "protein"

        labels = None
        if self.verbose:
            labels = classify_sites(alignment, self.get_gap_chars(is_protein))
            if not self.json_output:
                print_site_classes(labels)
                return

        pi_sites, aln_len, pi_sites_per = self.calculate_parsimony_informative_sites(
            alignment, is_protein
        )

        if self.json_output:
            payload = dict(
                parsimony_informative_sites=pi_sites,
                alignment_length=aln_len,
                percent_parsimony_informative_sites=round(pi_sites_per, 4),
            )
            if labels is not None:
                payload["sites"] = site_class_rows(labels)
            print_json(payload)
            return

        print(f"{pi_sites}\t{aln_len}\t{round(pi_sites_per, 4)}")

    def process_args(self, args) -> dict[str, str]:
        return dict(
            alignment_file_path=self.input_path(args.alignment),
            verbose=getattr(args, "verbose", False),
            sequence_type=getattr(args, "sequence_type", "auto"),
            json_output=getattr(args, "json", False),
        )

    def get_number_of_occurrences_per_character(
        self,
        alignment: MultipleSeqAlignment,
        idx: int,
        is_protein: bool = False,
    ) -> Counter:
        gap_chars = {char.upper() for char in self.get_gap_chars(is_protein)}
        counts = {}
        for record in alignment:
            char = record.seq[idx].upper()
            if char not in gap_chars:
                counts[char] = counts.get(char, 0) + 1

        return Counter(counts)

    def is_parsimony_informative(
        self,
        num_occurrences: Counter,
    ) -> bool:
        """
        Check if a site is parsimony informative.
        That is, the site has two characters that appear at least twice.
        """
        informative_char_count = 0
        for count in num_occurrences.values():
            if count >= 2:
                informative_char_count += 1
                if informative_char_count >= 2:
                    return True
        return False

    def calculate_parsimony_informative_sites(
        self,
        alignment: MultipleSeqAlignment,
        is_protein: bool = False,
    ) -> tuple[int, int, float]:
        aln_len = alignment.get_alignment_length()
        num_records = len(alignment)
        if num_records <= 1:
            return 0, aln_len, 0.0

        sequences = []
        first_sequence = None
        all_identical = True
        for record in alignment:
            sequence = str(record.seq).upper()
            if first_sequence is None:
                first_sequence = sequence
            elif all_identical and sequence != first_sequence:
                all_identical = False
            sequences.append(sequence)

        if aln_len == 0:
            return 0, aln_len, 0.0
        if all_identical:
            return 0, aln_len, 0.0

        scalar_pi_sites = _count_parsimony_informative_sites_scalar(
            sequences,
            aln_len,
            is_protein,
        )
        if scalar_pi_sites is not None:
            return scalar_pi_sites, aln_len, (scalar_pi_sites / aln_len) * 100

        try:
            alignment_bytes = "".join(sequences).encode("ascii")
            alignment_array = np.frombuffer(
                alignment_bytes,
                dtype=np.uint8,
            ).reshape(len(sequences), aln_len)
            gap_bytes = _PROTEIN_GAP_BYTES if is_protein else _DNA_GAP_BYTES
            if not any(code in alignment_bytes for code in gap_bytes):
                if not is_protein:
                    pi_sites = _count_clean_dna_parsimony_informative_sites(
                        alignment_array,
                    )
                    if pi_sites is not None:
                        pi_sites_per = (pi_sites / aln_len) * 100
                        return pi_sites, aln_len, pi_sites_per
                valid_mask = None
            else:
                invalid_mask = np.zeros(alignment_array.shape, dtype=np.bool_)
                for gap_code in _get_gap_codes(is_protein):
                    invalid_mask |= alignment_array == gap_code
                valid_mask = ~invalid_mask if invalid_mask.any() else None
            pi_sites = _count_ascii_parsimony_informative_sites(
                alignment_array,
                valid_mask,
            )
            pi_sites_per = (pi_sites / aln_len) * 100
            return pi_sites, aln_len, pi_sites_per
        except UnicodeEncodeError:
            gap_chars = {char.upper() for char in self.get_gap_chars(is_protein)}
            alignment_array = np.array([list(seq) for seq in sequences], dtype="U1")
            gap_chars_array = np.array(list(gap_chars), dtype="U1")
            valid_mask = ~np.isin(alignment_array, gap_chars_array)
        if alignment_array.size == 0:
            return 0, aln_len, 0.0

        valid_chars = np.unique(alignment_array[valid_mask])
        chars_appearing_twice = np.zeros(aln_len, dtype=np.uint16)
        for char in valid_chars:
            chars_appearing_twice += np.sum(alignment_array == char, axis=0) >= 2

        pi_sites = int(np.count_nonzero(chars_appearing_twice >= 2))
        pi_sites_per = (pi_sites / aln_len) * 100

        return pi_sites, aln_len, pi_sites_per
