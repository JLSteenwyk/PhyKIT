import json
import subprocess
import sys

import pytest


def run_cli(tmp_path, scores, *options):
    source = tmp_path / "input.tsv"
    source.write_text("gene_id\trepresentation\tsites\ttopology_1\ttopology_2\ttopology_3\n" + scores)
    return subprocess.run([
        sys.executable, "-m", "phykit", "topology_robustness",
        "--scores", str(source), "--baseline", "a", "-o", str(tmp_path / "report"),
        "--json", *options,
    ], capture_output=True, text=True, check=False)


def test_matched_topologies_and_missing_data(tmp_path):
    coordinates = tmp_path / "genes.bed"
    coordinates.write_text("chr1\t10\t30\tswitch\n")
    result = run_cli(
        tmp_path,
        "switch\ta\t100\t-200\t-210\t-220\n"
        "switch\tb\t50\t-110\t-100\t-120\n"
        "weak\ta\t100\t-200\t-210\t-220\n"
        "weak\tb\t100\t-200\t-201\t-220\n"
        "empty\ta\t0\t\t\t\n"
        "empty\tb\t100\t-200\t-210\t-220\n"
        "absent\tb\t100\t-200\t-210\t-220\n",
        "--coordinates", "ref", "bed", str(coordinates), "--min-margin", "0.01",
    )
    assert result.returncode == 0, result.stdout + result.stderr
    payload = json.loads(result.stdout)
    assert payload["counts"]["b"] == dict(missing=1, no_data=1, switched=1, lost_resolution=1)
    row = next(row for row in payload["comparisons"] if row["gene_id"] == "switch")
    assert row["change_topology_2_vs_1"] == pytest.approx(0.3)
    assert (row["chromosome"], row["start"], row["end"]) == ("chr1", 10, 30)
    assert (tmp_path / "report.comparisons.tsv").is_file()


def test_duplicate_scores_rejected_before_output(tmp_path):
    row = "locus\ta\t100\t-200\t-210\t-220\n"
    result = run_cli(tmp_path, row * 2)
    assert result.returncode == 2
    assert "duplicate" in result.stdout
    assert not (tmp_path / "report.scores.tsv").exists()


def test_quartet_support_is_not_rescaled_by_sites(tmp_path):
    result = run_cli(
        tmp_path,
        "locus\ta\t100\t0.60\t0.25\t0.15\n"
        "locus\tb\t80\t0.30\t0.55\t0.15\n",
        "--score-type", "quartet-support", "--min-margin", "0.05",
    )
    assert result.returncode == 0, result.stdout + result.stderr
    payload = json.loads(result.stdout)
    assert payload["score_type"] == "quartet-support"
    assert payload["scores"][0]["margin"] == pytest.approx(0.35)
    assert payload["comparisons"][0]["status"] == "switched"
    assert payload["comparisons"][0]["change_topology_2_vs_1"] == pytest.approx(0.60)


def test_quartet_support_rejects_percentages(tmp_path):
    result = run_cli(tmp_path, "locus\ta\t100\t60\t25\t15\n",
                     "--score-type", "quartet-support")
    assert result.returncode == 2
    assert "in [0, 1]" in result.stdout
