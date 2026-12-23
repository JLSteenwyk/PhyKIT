"""
Score every locus in a dataset and report which loci pass chosen cutoffs.

Each value comes from the calculation behind the matching single-file command
(for example, ``phykit dvmc``), so a row in the table agrees with running
those commands one file at a time.
"""
from __future__ import annotations

import math
import os
import re
import sys
from types import SimpleNamespace
from typing import NamedTuple

from ...errors import PhykitUserError
from ...helpers.threads import apply_thread_limit, limit_workers


ALIGNMENT = "alignment"
TREE = "tree"

# Below this many loci, starting worker processes costs more than it saves.
_PARALLEL_MIN_LOCI = 64
_MAX_LISTED_PROBLEMS = 10
_OUTPUT_SUFFIXES = {
    "table": ".tsv",
    "kept_alignments": ".kept_alignments.txt",
    "kept_trees": ".kept_trees.txt",
}
_PERCENTILE = re.compile(r"p(\d+(?:\.\d+)?)", re.IGNORECASE)


class Metric(NamedTuple):
    name: str
    needs: frozenset
    aliases: tuple[str, ...] = ()


def _metric(name: str, needs: tuple[str, ...], *aliases: str) -> Metric:
    return Metric(name, frozenset(needs), aliases)


# In output-column order. Metrics that need nothing specific work with
# whichever of the two inputs was supplied.
METRICS = (
    _metric("number_of_taxa", (), "taxa"),
    _metric("occupancy", (), "occ"),
    _metric("alignment_length", (ALIGNMENT,), "aln_len", "al"),
    _metric(
        "alignment_length_no_gaps", (ALIGNMENT,), "aln_len_no_gaps", "alng"
    ),
    _metric("parsimony_informative_sites", (ALIGNMENT,), "pis"),
    _metric(
        "percent_parsimony_informative_sites", (ALIGNMENT,), "percent_pis"
    ),
    _metric("variable_sites", (ALIGNMENT,), "vs"),
    _metric("percent_variable_sites", (ALIGNMENT,), "percent_vs"),
    _metric("gc_content", (ALIGNMENT,), "gc"),
    _metric("rcv", (ALIGNMENT,), "relative_composition_variability"),
    _metric("pairwise_identity", (ALIGNMENT,), "pairwise_id", "pi"),
    _metric("evolutionary_rate", (TREE,), "evo_rate"),
    _metric("treeness", (TREE,), "tness"),
    _metric("dvmc", (TREE,), "degree_of_violation_of_a_molecular_clock"),
    _metric("lb_score_sd", (TREE,), "long_branch_score_sd"),
    _metric("mean_support", (TREE,), "support"),
    _metric("treeness_over_rcv", (ALIGNMENT, TREE), "toverr", "tor"),
    _metric("saturation_slope", (ALIGNMENT, TREE), "saturation", "sat"),
    _metric("saturation_distance_from_one", (ALIGNMENT, TREE)),
)
_METRIC_BY_NAME = {
    name: metric
    for metric in METRICS
    for name in (metric.name, *metric.aliases)
}


class Cutoff(NamedTuple):
    """One --min or --max request."""

    metric: str
    is_minimum: bool
    requested: str
    value: float | None
    percentile: float | None

    def passes(self, observed) -> bool:
        if observed is None:
            return False
        if self.is_minimum:
            return observed >= self.value
        return observed <= self.value

    def describe(self) -> str:
        text = f"{self.metric} {'>=' if self.is_minimum else '<='} {self.value:.10g}"
        return text if self.percentile is None else f"{text} ({self.requested})"


class LocusScore(NamedTuple):
    values: dict
    taxa: frozenset
    is_protein: bool | None
    has_unrooted_tree: bool
    problem: str | None


def print_json(*args, **kwargs):
    from ...helpers.json_output import print_json as _print_json

    return _print_json(*args, **kwargs)


def _resolve_metric(name: str) -> Metric:
    metric = _METRIC_BY_NAME.get(name.strip().lower())
    if metric is None:
        raise PhykitUserError(
            [
                f"Unknown metric '{name}'.",
                "Metrics: " + ", ".join(metric.name for metric in METRICS),
            ],
            code=2,
        )
    return metric


def _parse_cutoff(name: str, text: str, is_minimum: bool) -> Cutoff:
    metric = _resolve_metric(name)
    option = "--min" if is_minimum else "--max"

    percentile_match = _PERCENTILE.fullmatch(text.strip())
    if percentile_match:
        percentile = float(percentile_match.group(1))
        if percentile > 100:
            raise PhykitUserError(
                [f"{option} {name} {text}: percentiles range from p0 to p100."],
                code=2,
            )
        return Cutoff(metric.name, is_minimum, text.strip(), None, percentile)

    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value):
        raise PhykitUserError(
            [
                f"{option} {name} {text}: expected a number or a percentile "
                "such as p75."
            ],
            code=2,
        )
    if metric.name == "occupancy" and value > 1:
        raise PhykitUserError(
            [
                f"{option} {name} {text}: occupancy is a fraction from 0 to 1 "
                "(for example, 0.7 for 70% of taxa)."
            ],
            code=2,
        )
    return Cutoff(metric.name, is_minimum, text.strip(), value, None)


def _read_paths(list_path: str) -> list[str]:
    from ...helpers.files import read_single_column_file_to_list

    paths = [
        line
        for line in read_single_column_file_to_list(list_path)
        if line and not line.startswith("#")
    ]
    if not paths:
        raise PhykitUserError([f"No files are listed in {list_path}."], code=2)
    return paths


def _raise_problems(summary: str, problems: list[str]) -> None:
    messages = [summary, *(f"  {p}" for p in problems[:_MAX_LISTED_PROBLEMS])]
    hidden = len(problems) - _MAX_LISTED_PROBLEMS
    if hidden > 0:
        messages.append(f"  ... and {hidden} more")
    raise PhykitUserError(messages, code=2)


def _check_files_exist(paths: list[str]) -> None:
    missing = [path for path in paths if not os.path.isfile(path)]
    if missing:
        _raise_problems(
            f"{len(missing)} listed file(s) could not be found. Paths are "
            "read relative to the working directory.",
            missing,
        )


def _name_parts(file_name: str):
    """Yield leading then trailing dot-separated parts, longest first.

    Covers tree names built from an alignment name, such as
    ``gene1.fa.treefile`` and ``RAxML_bestTree.gene1``.
    """
    parts = file_name.split(".")
    for stop in range(len(parts), 0, -1):
        yield ".".join(parts[:stop])
    for start in range(1, len(parts)):
        yield ".".join(parts[start:])


def _check_pairs_by_name(alignments: list[str], trees: list[str]) -> None:
    """Reject lists whose file names show they are in different orders.

    Loci are paired by line, so differently sorted lists would otherwise give
    plausible but wrong values. Names that match no alignment are accepted.
    """
    index_by_name: dict[str, int | None] = {}
    for index, path in enumerate(alignments):
        base = os.path.basename(path)
        for name in {base, os.path.splitext(base)[0]}:
            # Names shared by several alignments identify none of them.
            index_by_name[name] = None if name in index_by_name else index

    mismatches = []
    for index, path in enumerate(trees):
        for name in _name_parts(os.path.basename(path)):
            if name not in index_by_name:
                continue
            matched = index_by_name[name]
            if matched is not None and matched != index:
                mismatches.append(
                    f"locus {index + 1}: {alignments[index]} is paired with {path}"
                )
            break
    if mismatches:
        _raise_problems(
            "The alignment and tree lists appear to be in different orders. "
            f"{len(mismatches)} tree(s) are named after another locus:",
            mismatches,
        )


def _rounded(value):
    """Round as the single-file commands do; undefined values become None."""
    if value is None:
        return None
    if isinstance(value, int):
        return value
    value = float(value)
    return round(value, 4) if math.isfinite(value) else None


def _load_alignment(path: str):
    from .base import Alignment

    alignment, _, is_protein = Alignment(
        alignment_file_path=path
    ).get_alignment_and_format()
    if alignment.get_alignment_length() == 0:
        raise PhykitUserError(["the alignment has no sites"])

    # Sequences made only of gaps or ambiguous characters are missing data.
    gap_characters = "".join(Alignment.get_gap_chars(is_protein))
    names = set()
    taxa_with_data = set()
    for record in alignment:
        if record.id in names:
            raise PhykitUserError([f"taxon '{record.id}' occurs more than once"])
        names.add(record.id)
        if str(record.seq).strip(gap_characters):
            taxa_with_data.add(record.id)
    if not taxa_with_data:
        raise PhykitUserError(
            ["every sequence is made only of gaps or ambiguous characters"]
        )
    return alignment, is_protein, names, frozenset(taxa_with_data)


def _load_tree(path: str, alignment_names: set[str] | None):
    from ..tree.base import Tree

    service = Tree(tree_file_path=path)
    tree = service.read_tree_file_unmodified()
    tips = service.get_tip_names_from_tree(tree)
    if alignment_names is not None:
        unmatched = sorted(set(tips) - alignment_names)
        if unmatched:
            raise PhykitUserError(
                [
                    f"{len(unmatched)} of {len(tips)} tree tips are not in the "
                    f"alignment (for example, '{unmatched[0]}')"
                ]
            )
    return tree, tips


def _score_alignment(path, alignment, is_protein, wanted, exclude_gaps) -> dict:
    from .alignment_length_no_gaps import AlignmentLengthNoGaps
    from .base import Alignment
    from .gc_content import GCContent
    from .pairwise_identity import PairwiseIdentity
    from .parsimony_informative_sites import ParsimonyInformative
    from .variable_sites import VariableSites

    args = SimpleNamespace(
        alignment=path, fasta=path, verbose=False, exclude_gaps=exclude_gaps
    )
    values = {"alignment_length": alignment.get_alignment_length()}
    if "alignment_length_no_gaps" in wanted:
        values["alignment_length_no_gaps"] = AlignmentLengthNoGaps(
            args
        ).calculate_alignment_length_no_gaps(alignment, is_protein)[0]
    if wanted & {
        "parsimony_informative_sites", "percent_parsimony_informative_sites"
    }:
        count, _, percent = ParsimonyInformative(
            args
        ).calculate_parsimony_informative_sites(alignment, is_protein)
        values["parsimony_informative_sites"] = count
        values["percent_parsimony_informative_sites"] = percent
    if wanted & {"variable_sites", "percent_variable_sites"}:
        count, _, percent = VariableSites(args).calculate_variable_sites(
            alignment, is_protein
        )
        values["variable_sites"] = count
        values["percent_variable_sites"] = percent
    if "gc_content" in wanted and not is_protein:
        values["gc_content"] = GCContent(args).calculate_gc_total_value(
            alignment, is_protein
        )
    if wanted & {"rcv", "treeness_over_rcv"}:
        values["rcv"] = Alignment(alignment_file_path=path).calculate_rcv()
    # Fewer than three sequences give too few pairs to summarize.
    if "pairwise_identity" in wanted and len(alignment) >= 3:
        values["pairwise_identity"] = PairwiseIdentity(
            args
        ).calculate_pairwise_identity_stats(alignment, exclude_gaps, is_protein)[
            "mean"
        ]
    return values


def _score_tree(path, tree, tips, wanted) -> dict:
    from ..tree.bipartition_support_stats import BipartitionSupportStats
    from ..tree.dvmc import DVMC
    from ..tree.lb_score import LBScore
    from ...helpers.stats_summary import calculate_summary_statistics_from_arr

    args = SimpleNamespace(tree=path, verbose=False, json=False, thresholds=None)
    values = {}
    if "mean_support" in wanted:
        support = [
            float(value)
            for value in BipartitionSupportStats(args).get_bipartition_support_values(
                tree
            )
        ]
        if support:
            values["mean_support"] = sum(support) / len(support)

    internal_length, total_length = (
        DVMC.calculate_internal_and_total_branch_length_fast(tree)
    )
    # The remaining metrics are undefined for a tree without branch lengths.
    if total_length == 0:
        return values

    values["evolutionary_rate"] = total_length / len(tips)
    values["treeness"] = internal_length / total_length
    if len(tips) >= 3:
        if "dvmc" in wanted:
            values["dvmc"] = DVMC(args).determine_dvmc(tree)
        if "lb_score_sd" in wanted:
            _, scores = LBScore(args).calculate_lb_score(tree)
            values["lb_score_sd"] = calculate_summary_statistics_from_arr(scores)[
                "standard_deviation"
            ]
    return values


def _score_saturation(
    alignment_path, tree_path, alignment, is_protein, tree, tips, exclude_gaps
) -> dict:
    from ..tree.saturation import Saturation, _StandardTipPairs

    service = Saturation(
        SimpleNamespace(
            tree=tree_path,
            alignment=alignment_path,
            exclude_gaps=exclude_gaps,
            verbose=False,
        )
    )
    distances = service.loop_through_combos_and_calculate_pds_and_pis(
        _StandardTipPairs(tips),
        alignment,
        tree,
        exclude_gaps,
        is_protein,
        standard_combo_order=True,
    )
    _, _, slope = service.fit_slope_through_origin(*distances)
    return {
        "saturation_slope": slope,
        "saturation_distance_from_one": abs(1 - slope),
    }


def score_locus(job) -> LocusScore:
    """Score one (alignment path, tree path, wanted metrics, exclude gaps) job."""
    alignment_path, tree_path, wanted, exclude_gaps = job
    alignment = is_protein = names = tree = None
    try:
        if alignment_path is not None:
            path = alignment_path
            alignment, is_protein, names, taxa = _load_alignment(path)
        if tree_path is not None:
            path = tree_path
            tree, tips = _load_tree(path, names)
            if alignment is None:
                taxa = frozenset(tips)
    except PhykitUserError as error:
        problem = " ".join(error.messages)
        return LocusScore({}, frozenset(), None, False, f"{path}: {problem}")
    except (OSError, UnicodeDecodeError) as error:
        return LocusScore({}, frozenset(), None, False, f"{path}: {error}")

    try:
        values = {"number_of_taxa": len(taxa)}
        if alignment is not None:
            values.update(
                _score_alignment(
                    alignment_path, alignment, is_protein, wanted, exclude_gaps
                )
            )
        if tree is not None:
            values.update(_score_tree(tree_path, tree, tips, wanted))
        if alignment is not None and tree is not None:
            if values.get("rcv") and values.get("treeness") is not None:
                values["treeness_over_rcv"] = values["treeness"] / values["rcv"]
            if (
                wanted & {"saturation_slope", "saturation_distance_from_one"}
                and "treeness" in values
                and len(tips) >= 3
            ):
                values.update(
                    _score_saturation(
                        alignment_path, tree_path, alignment, is_protein,
                        tree, tips, exclude_gaps,
                    )
                )
    except Exception as error:
        # Name the locus, or a failure in a long list cannot be traced.
        error.add_note(f"Raised while scoring {alignment_path or tree_path}")
        raise

    return LocusScore(
        {name: _rounded(values.get(name)) for name in wanted},
        taxa,
        is_protein,
        tree is not None and len(tree.root.clades) > 2,
        None,
    )


def _initialize_worker() -> None:
    # Loci are already spread across processes, so each one stays on one core.
    os.environ["PHYKIT_DISABLE_MP"] = "1"
    apply_thread_limit(1)


def _score_loci(jobs: list) -> list[LocusScore]:
    from tqdm import tqdm

    def with_progress(results):
        return list(
            tqdm(
                results,
                total=len(jobs),
                desc="Scoring loci",
                unit="locus",
                disable=not sys.stderr.isatty(),
            )
        )

    workers = limit_workers(min(os.cpu_count() or 1, len(jobs)))
    if len(jobs) < _PARALLEL_MIN_LOCI or workers == 1:
        return with_progress(map(score_locus, jobs))

    from concurrent.futures import ProcessPoolExecutor

    chunk_size = max(1, min(16, len(jobs) // (workers * 4)))
    with ProcessPoolExecutor(
        max_workers=workers, initializer=_initialize_worker
    ) as executor:
        return with_progress(
            executor.map(score_locus, jobs, chunksize=chunk_size)
        )


class LocusMetrics:
    """Tabulate per-locus metrics and apply optional cutoffs."""

    def __init__(self, args) -> None:
        parsed = self.process_args(args)
        self.alignment_list_path = parsed["alignment_list_path"]
        self.tree_list_path = parsed["tree_list_path"]
        self.cutoffs = parsed["cutoffs"]
        self.columns = parsed["columns"]
        self.exclude_gaps = parsed["exclude_gaps"]
        self.output_prefix = parsed["output_prefix"]
        self.json_output = parsed["json_output"]

    def process_args(self, args) -> dict:
        supplied = set()
        if args.alignment_list:
            supplied.add(ALIGNMENT)
        if args.tree_list:
            supplied.add(TREE)
        if not supplied:
            raise PhykitUserError(
                [
                    "Provide -a/--alignment-list, -t/--tree-list, or both.",
                ],
                code=2,
            )

        cutoffs = [
            _parse_cutoff(name, value, is_minimum)
            for requests, is_minimum in ((args.min, True), (args.max, False))
            for name, value in requests or ()
        ]
        requested = {cutoff.metric for cutoff in cutoffs}
        if args.metrics:
            requested.update(
                _resolve_metric(name).name
                for name in args.metrics.split(",")
                if name.strip()
            )
        for metric in METRICS:
            missing = metric.needs - supplied
            if metric.name in requested and missing:
                option = (
                    "-t/--tree-list" if TREE in missing else "-a/--alignment-list"
                )
                raise PhykitUserError(
                    [f"{metric.name} needs {option}."], code=2
                )

        columns = [
            metric.name
            for metric in METRICS
            if metric.needs <= supplied
            and (not args.metrics or metric.name in requested)
        ]
        return dict(
            alignment_list_path=args.alignment_list,
            tree_list_path=args.tree_list,
            cutoffs=cutoffs,
            columns=columns,
            exclude_gaps=getattr(args, "exclude_gaps", False),
            output_prefix=getattr(args, "output_prefix", None),
            json_output=getattr(args, "json", False),
        )

    def run(self) -> None:
        alignments, trees = self._read_inputs()
        if self.output_prefix:
            self._check_output_paths()
            os.makedirs(os.path.dirname(self.output_prefix) or ".", exist_ok=True)

        wanted = frozenset(self.columns)
        jobs = [
            (alignment, tree, wanted, self.exclude_gaps)
            for alignment, tree in zip(alignments, trees)
        ]
        scores = _score_loci(jobs)
        problems = [score.problem for score in scores if score.problem]
        if problems:
            _raise_problems(
                f"{len(problems)} of {len(scores)} loci could not be read, so no "
                "results were written. Fix these files or remove them from the "
                "list(s):",
                problems,
            )

        all_taxa = frozenset().union(*(score.taxa for score in scores))
        rows = self._build_rows(alignments, trees, scores, len(all_taxa))
        cutoffs = self._resolve_cutoffs(rows)
        self._apply_cutoffs(rows, cutoffs)

        warnings = self._warnings(scores)
        for warning in warnings:
            print(f"Warning: {warning}", file=sys.stderr)

        outputs = self._write_files(rows) if self.output_prefix else {}
        if self.json_output:
            self._print_json(rows, cutoffs, len(all_taxa), warnings, outputs)
        elif self.output_prefix:
            self._print_summary(rows, cutoffs, len(all_taxa), outputs)
        else:
            try:
                print("\n".join(self._table_lines(rows)))
            except BrokenPipeError:
                pass

    def _read_inputs(self) -> tuple[list, list]:
        alignments = trees = None
        if self.alignment_list_path:
            alignments = _read_paths(self.alignment_list_path)
        if self.tree_list_path:
            trees = _read_paths(self.tree_list_path)
        if alignments and trees:
            if len(alignments) != len(trees):
                raise PhykitUserError(
                    [
                        f"The alignment list has {len(alignments)} files and the "
                        f"tree list has {len(trees)}. Each alignment is paired "
                        "with the tree on the same line, so the lists must match."
                    ],
                    code=2,
                )
            _check_pairs_by_name(alignments, trees)
        _check_files_exist([*(alignments or ()), *(trees or ())])

        count = len(alignments or trees)
        return alignments or [None] * count, trees or [None] * count

    def _check_output_paths(self) -> None:
        inputs = {
            os.path.realpath(path)
            for path in (self.alignment_list_path, self.tree_list_path)
            if path
        }
        for suffix in _OUTPUT_SUFFIXES.values():
            path = f"{self.output_prefix}{suffix}"
            if os.path.realpath(path) in inputs:
                raise PhykitUserError(
                    [
                        f"{path} is an input list and would be overwritten. "
                        "Choose another -o/--output-prefix."
                    ],
                    code=2,
                )

    def _build_rows(self, alignments, trees, scores, total_taxa) -> list[dict]:
        rows = []
        for alignment, tree, score in zip(alignments, trees, scores):
            row = {}
            if alignment is not None:
                row["alignment"] = alignment
            if tree is not None:
                row["tree"] = tree
            if alignment is not None:
                row["data_type"] = "protein" if score.is_protein else "nucleotide"
            for column in self.columns:
                row[column] = score.values[column]
            if "occupancy" in row:
                row["occupancy"] = _rounded(len(score.taxa) / total_taxa)
            rows.append(row)
        return rows

    @staticmethod
    def _percentile(values: list[float], percentile: float) -> float:
        ordered = sorted(values)
        position = (len(ordered) - 1) * percentile / 100
        lower = math.floor(position)
        upper = math.ceil(position)
        return ordered[lower] + (ordered[upper] - ordered[lower]) * (position - lower)

    def _resolve_cutoffs(self, rows: list[dict]) -> list[Cutoff]:
        """Turn percentiles into values, using every locus that has the metric."""
        resolved = []
        for cutoff in self.cutoffs:
            if cutoff.percentile is not None:
                values = [
                    row[cutoff.metric]
                    for row in rows
                    if row[cutoff.metric] is not None
                ]
                if not values:
                    raise PhykitUserError(
                        [
                            f"No locus has a value for {cutoff.metric}, so "
                            f"{cutoff.requested} is undefined."
                        ],
                        code=2,
                    )
                cutoff = cutoff._replace(
                    value=self._percentile(values, cutoff.percentile)
                )
            resolved.append(cutoff)
        return resolved

    @staticmethod
    def _apply_cutoffs(rows: list[dict], cutoffs: list[Cutoff]) -> None:
        if not cutoffs:
            return
        for row in rows:
            failed = []
            for cutoff in cutoffs:
                if not cutoff.passes(row[cutoff.metric]):
                    if cutoff.metric not in failed:
                        failed.append(cutoff.metric)
            row["kept"] = not failed
            row["failed_filters"] = failed

    def _warnings(self, scores: list[LocusScore]) -> list[str]:
        warnings = []
        total = len(scores)
        unrooted = sum(score.has_unrooted_tree for score in scores)
        if unrooted and "dvmc" in self.columns:
            warnings.append(
                f"{unrooted} of {total} trees have three or more branches at the "
                "root, so they may be unrooted. DVMC depends on where a tree is "
                "rooted."
            )
        proteins = sum(score.is_protein is True for score in scores)
        if self.alignment_list_path and 0 < proteins < total:
            warnings.append(
                f"{proteins} of {total} alignments were read as protein and the "
                "rest as nucleotide. Nucleotide alignments with ambiguity codes "
                "such as R or Y are read as protein, which leaves gc_content "
                "empty and counts N as a character state."
            )
        return warnings

    @staticmethod
    def _format_cell(value) -> str:
        if value is None:
            return "NA"
        if isinstance(value, bool):
            return "yes" if value else "no"
        if isinstance(value, list):
            return ";".join(value) or "none"
        return str(value)

    def _table_lines(self, rows: list[dict]) -> list[str]:
        lines = ["\t".join(rows[0])]
        lines.extend("\t".join(map(self._format_cell, row.values())) for row in rows)
        return lines

    def _write_files(self, rows: list[dict]) -> dict[str, str]:
        contents = {"table": self._table_lines(rows)}
        if self.cutoffs:
            for column in ("alignment", "tree"):
                if column in rows[0]:
                    contents[f"kept_{column}s"] = [
                        row[column] for row in rows if row["kept"]
                    ]

        outputs = {}
        for name, lines in contents.items():
            outputs[name] = f"{self.output_prefix}{_OUTPUT_SUFFIXES[name]}"
            with open(outputs[name], "w") as handle:
                handle.writelines(f"{line}\n" for line in lines)
        return outputs

    @staticmethod
    def _count_failures(rows: list[dict], cutoff: Cutoff) -> int:
        return sum(not cutoff.passes(row[cutoff.metric]) for row in rows)

    def _print_summary(self, rows, cutoffs, total_taxa, outputs) -> None:
        lines = [f"Loci scored: {len(rows)}", f"Taxa across all loci: {total_taxa}"]
        if cutoffs:
            lines.append(f"Loci kept: {sum(row['kept'] for row in rows)}")
            lines.append("Loci failing each filter:")
            lines.extend(
                f"  {cutoff.describe()}: {self._count_failures(rows, cutoff)}"
                for cutoff in cutoffs
            )
        lines.append("Output files:")
        lines.extend(f"  {path}" for path in outputs.values())
        try:
            print("\n".join(lines))
        except BrokenPipeError:
            pass

    def _print_json(self, rows, cutoffs, total_taxa, warnings, outputs) -> None:
        payload = {
            "total_loci": len(rows),
            "total_taxa": total_taxa,
            "warnings": warnings,
            "outputs": outputs,
            "loci": rows,
        }
        if cutoffs:
            payload["loci_kept"] = sum(row["kept"] for row in rows)
            payload["filters"] = [
                {
                    "metric": cutoff.metric,
                    "bound": "min" if cutoff.is_minimum else "max",
                    "requested": cutoff.requested,
                    "cutoff": cutoff.value,
                    "loci_failing": self._count_failures(rows, cutoff),
                }
                for cutoff in cutoffs
            ]
        print_json(payload, sort_keys=False)
