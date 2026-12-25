from __future__ import annotations

from ._site_classes import classify_sites, print_site_classes, site_class_rows
from .base import Alignment, _all_sequences_identical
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
_VARIABLE_SITES_SCALAR_MAX_CELLS = 8192


def _get_gap_codes(is_protein: bool):
    global _DNA_GAP_CODES, _PROTEIN_GAP_CODES
    if is_protein:
        if _PROTEIN_GAP_CODES is None:
            _PROTEIN_GAP_CODES = np.frombuffer(b"-?*X", dtype=np.uint8)
        return _PROTEIN_GAP_CODES

    if _DNA_GAP_CODES is None:
        _DNA_GAP_CODES = np.frombuffer(b"-?*XN", dtype=np.uint8)
    return _DNA_GAP_CODES


def _count_variable_sites_scalar(
    sequences: list[str],
    aln_len: int,
    is_protein: bool,
) -> int | None:
    if not sequences or (len(sequences) * aln_len) > _VARIABLE_SITES_SCALAR_MAX_CELLS:
        return None
    if any(len(sequence) != aln_len for sequence in sequences):
        return None

    gap_chars = _PROTEIN_GAP_CHARS if is_protein else _DNA_GAP_CHARS
    variable_sites = 0
    for column_idx in range(aln_len):
        first_valid = None
        for sequence in sequences:
            char = sequence[column_idx].upper()
            if char in gap_chars:
                continue
            if first_valid is None:
                first_valid = char
            elif char != first_valid:
                variable_sites += 1
                break
    return variable_sites


class VariableSites(Alignment):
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

        var_sites, aln_len, var_sites_per = \
            self.calculate_variable_sites(alignment, is_protein)

        if self.json_output:
            payload = dict(
                variable_sites=var_sites,
                alignment_length=aln_len,
                percent_variable_sites=round(var_sites_per, 4),
            )
            if labels is not None:
                payload["sites"] = site_class_rows(labels)
            print_json(payload)
            return

        try:
            print(f"{var_sites}\t{aln_len}\t{round(var_sites_per, 4)}")
        except BrokenPipeError:
            pass

    def process_args(self, args) -> dict[str, str]:
        return dict(
            alignment_file_path=self.input_path(args.alignment),
            verbose=getattr(args, "verbose", False),
            sequence_type=getattr(args, "sequence_type", "auto"),
            json_output=getattr(args, "json", False),
        )

    def calculate_variable_sites(
        self,
        alignment: MultipleSeqAlignment,
        is_protein: bool = False,
    ) -> tuple[int, int, float]:
        aln_len = alignment.get_alignment_length()
        num_records = len(alignment)
        if num_records <= 1:
            return 0, aln_len, 0.0

        if aln_len == 0:
            return 0, aln_len, 0.0

        raw_sequences = [str(record.seq) for record in alignment]
        first_raw_sequence = raw_sequences[0]
        first_sequence = first_raw_sequence.upper()
        all_identical = True
        for idx in range(1, num_records):
            sequence = raw_sequences[idx]
            if sequence != first_raw_sequence and sequence.upper() != first_sequence:
                all_identical = False
                break

        if all_identical:
            return 0, aln_len, 0.0

        scalar_var_sites = _count_variable_sites_scalar(
            raw_sequences,
            aln_len,
            is_protein,
        )
        if scalar_var_sites is not None:
            return scalar_var_sites, aln_len, (scalar_var_sites / aln_len) * 100

        sequences = [sequence.upper() for sequence in raw_sequences]

        try:
            alignment_bytes = "".join(sequences).encode("ascii")
            alignment_array = np.frombuffer(
                alignment_bytes,
                dtype=np.uint8,
            ).reshape(len(sequences), aln_len)
            gap_bytes = _PROTEIN_GAP_BYTES if is_protein else _DNA_GAP_BYTES
            if not any(code in alignment_bytes for code in gap_bytes):
                variable_columns = (
                    alignment_array.min(axis=0) != alignment_array.max(axis=0)
                )
            else:
                invalid_mask = np.zeros(alignment_array.shape, dtype=np.bool_)
                for gap_code in _get_gap_codes(is_protein):
                    invalid_mask |= alignment_array == gap_code
                valid_min = np.where(invalid_mask, 255, alignment_array).min(axis=0)
                valid_max = np.where(invalid_mask, 0, alignment_array).max(axis=0)
                variable_columns = (valid_min != 255) & (valid_min != valid_max)
            var_sites = int(np.count_nonzero(variable_columns))
            var_sites_per = (var_sites / aln_len) * 100
            return var_sites, aln_len, var_sites_per
        except UnicodeEncodeError:
            gap_chars = {char.upper() for char in self.get_gap_chars(is_protein)}
            alignment_array = np.array([list(seq) for seq in sequences], dtype="U1")
            gap_chars_array = np.array(list(gap_chars), dtype="U1")
            valid_mask = ~np.isin(alignment_array, gap_chars_array)
        if alignment_array.size == 0:
            return 0, aln_len, 0.0

        valid_chars = np.unique(alignment_array[valid_mask])
        valid_symbol_counts = np.zeros(aln_len, dtype=np.uint16)
        for char in valid_chars:
            valid_symbol_counts += np.any(alignment_array == char, axis=0)

        var_sites = int(np.count_nonzero(valid_symbol_counts > 1))
        var_sites_per = (var_sites / aln_len) * 100

        return var_sites, aln_len, var_sites_per
