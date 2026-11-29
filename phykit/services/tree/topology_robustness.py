"""Compare quartet evidence for matched loci."""

import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

from ...helpers.genomic_coordinates import read_coordinates
from ...helpers.json_output import print_json
from ...helpers.topology_landscape import CLASSES, fail


TOPOLOGIES = CLASSES[:3]
INPUT_FIELDS = ("gene_id", "representation", "sites", *TOPOLOGIES)
CONTRASTS = ("topology_2_vs_1", "topology_3_vs_1")
LOCUS_FIELDS = (
    "gene_id", "representation", "sites", *TOPOLOGIES, *CONTRASTS,
    "best_topology", "margin_per_site", "resolution",
)
PAIR_FIELDS = (
    "gene_id", "baseline", "representation", "reference", "chromosome",
    "start", "end", "baseline_sites", "comparison_sites",
    "baseline_resolution", "comparison_resolution", "status",
    *(f"change_{name}" for name in CONTRASTS),
)


def read_scores(path, threshold, score_type):
    is_likelihood = score_type == "log-likelihood"
    loci = defaultdict(dict)
    try:
        with open(path, encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t", strict=True)
            headers = reader.fieldnames or []
            if len(headers) != len(set(headers)) or not set(INPUT_FIELDS) <= set(headers):
                fail("Scores TSV requires unique headers including " + ", ".join(INPUT_FIELDS) + ".")
            for row in reader:
                if None in row or None in row.values():
                    fail(f"Scores TSV line {reader.line_num} has the wrong number of fields.")
                gene, representation = (row[key].strip() for key in INPUT_FIELDS[:2])
                if not gene or not representation or representation in loci[gene]:
                    fail(f"Scores TSV line {reader.line_num} has an empty or duplicate gene/representation key.")
                try:
                    sites = int(row["sites"])
                    values = [float(row[key]) for key in TOPOLOGIES] if sites else []
                    if sites < 0 or any(not math.isfinite(x) for x in values):
                        raise ValueError
                    if is_likelihood and any(x > 0 for x in values):
                        raise ValueError
                    if not is_likelihood and any(not 0 <= x <= 1 for x in values):
                        raise ValueError
                    if not sites and any(row[key].strip() for key in TOPOLOGIES):
                        raise ValueError
                except ValueError:
                    units = "finite nonpositive log likelihoods" if is_likelihood else "finite quartet support values in [0, 1]"
                    fail(f"Scores TSV line {reader.line_num} requires a nonnegative site count and "
                         f"{units}, blank when sites is zero.")
                result = dict.fromkeys(LOCUS_FIELDS)
                result.update(gene_id=gene, representation=representation, sites=sites,
                              resolution="no_data")
                if sites:
                    ranked = sorted(zip(values, TOPOLOGIES), reverse=True)
                    divisor = sites if is_likelihood else 1
                    margin = (ranked[0][0] - ranked[1][0]) / divisor
                    winner = ranked[0][1] if margin > 0 else None
                    result.update(zip(TOPOLOGIES, values))
                    result.update(zip(CONTRASTS, ((v - values[0]) / divisor for v in values[1:])))
                    result.update(best_topology=winner, margin_per_site=margin,
                                  resolution=winner if margin > threshold else "unresolved")
                loci[gene][representation] = result
    except (OSError, UnicodeError, csv.Error) as exc:
        fail(f"Cannot read scores TSV: {exc}")
    return loci


def compare(gene, baseline, representation, rows, coordinate):
    original = rows.get(baseline, {})
    alternative = rows.get(representation, {})
    before = original.get("resolution", "missing")
    after = alternative.get("resolution", "missing")
    pair = dict.fromkeys(PAIR_FIELDS)
    pair.update(gene_id=gene, baseline=baseline, representation=representation,
                baseline_sites=original.get("sites"), comparison_sites=alternative.get("sites"),
                baseline_resolution=before, comparison_resolution=after)
    pair.update({key: coordinate.get(key) for key in ("reference", "chromosome", "start", "end")})
    if "missing" in (before, after):
        pair["status"] = "missing"
    elif "no_data" in (before, after):
        pair["status"] = "no_data"
    else:
        if before == after:
            status = "both_unresolved" if before == "unresolved" else "retained"
        elif before == "unresolved":
            status = "gained_resolution"
        elif after == "unresolved":
            status = "lost_resolution"
        else:
            status = "switched"
        pair["status"] = status
        for name in CONTRASTS:
            change = alternative[name] - original[name]
            if not math.isfinite(change):
                fail(f"Likelihood contrast change exceeds numeric range for gene {gene}.")
            pair[f"change_{name}"] = change
    return pair


class TopologyRobustness:
    def __init__(self, args):
        self.args = args

    def run(self):
        args = self.args
        if not math.isfinite(args.min_margin) or args.min_margin < 0:
            fail("--min-margin must be finite and nonnegative.")
        loci = read_scores(args.scores, args.min_margin, args.score_type)
        representations = {name for rows in loci.values() for name in rows}
        if args.baseline not in representations or len(representations) < 2:
            fail("Scores must include the named baseline and at least one comparison representation.")

        coordinates = {}
        if args.coordinates:
            records, _ = read_coordinates([args.coordinates])
            coordinates = {record["gene_id"]: record for record in records}

        scores = []
        pairs = []
        counts = defaultdict(Counter)
        for gene, rows in sorted(loci.items()):
            scores.extend(rows[name] for name in sorted(rows))
            for representation in sorted(representations - {args.baseline}):
                if args.baseline not in rows and representation not in rows:
                    continue
                pair = compare(gene, args.baseline, representation, rows, coordinates.get(gene, {}))
                pairs.append(pair)
                counts[representation][pair["status"]] += 1

        # Preserve the likelihood TSV schema and label proportion margins correctly.
        score_fields = LOCUS_FIELDS
        if args.score_type == "quartet-support":
            score_fields = tuple("margin" if key == "margin_per_site" else key for key in LOCUS_FIELDS)
            for row in scores:
                row["margin"] = row.pop("margin_per_site")

        outputs = {name: f"{args.output_prefix}.{name}.tsv" for name in ("scores", "comparisons")}
        inputs = {Path(args.scores).resolve()}
        if args.coordinates:
            inputs.add(Path(args.coordinates[2]).resolve())
        destinations = [Path(path).resolve() for path in outputs.values()]
        if len(set(destinations)) != len(destinations) or inputs.intersection(destinations):
            fail("Output paths must be distinct and must not overwrite an input.")
        try:
            for name, rows, fields in (
                ("scores", scores, score_fields), ("comparisons", pairs, PAIR_FIELDS),
            ):
                with open(outputs[name], "w", encoding="utf-8", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                    writer.writerows(rows)
        except OSError as exc:
            fail(f"Cannot write topology robustness outputs: {exc}")

        if args.json:
            print_json(dict(command="topology_robustness", baseline=args.baseline,
                            score_type=args.score_type, min_margin=args.min_margin,
                            counts=dict(counts),
                            scores=scores, comparisons=pairs, outputs=outputs))
        else:
            for name, path in outputs.items():
                print(f"{name}\t{path}")
