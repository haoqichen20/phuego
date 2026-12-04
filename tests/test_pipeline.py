# -*- coding: utf-8 -*-
"""End-to-end runs of `phuego main` on the synthetic support dataset."""

import filecmp
import os
import subprocess
import sys

import pytest
from click.testing import CliRunner

from phuego.CLI import cli


def run_main(support, seeds_file, result, *extra, env=None):
    args = ["main", "-sf", str(support), "-rf", str(result), "-i", str(seeds_file), "-fg", "K", *extra]
    result = CliRunner().invoke(cli, args, env=env, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    return result


def tree(path):
    return sorted(os.path.relpath(os.path.join(root, f), path)
                  for root, _, files in os.walk(path) for f in files)


def assert_identical_trees(a, b):
    assert tree(a) == tree(b)
    for f in tree(a):
        assert filecmp.cmp(a / f, b / f, shallow=False), f


@pytest.fixture(scope="module")
def optimal_run(support, seeds_file, tmp_path_factory):
    out = tmp_path_factory.mktemp("optimal") / "result"
    run_main(support, seeds_file, out, "-k", "optimal,0.7")
    return out


def test_fixed_cutoff_output_tree(support, seeds_file, tmp_path):
    out = tmp_path / "result"
    run_main(support, seeds_file, out, "-k", "0.85")
    files = tree(out)
    for direction in ("increased", "decreased"):
        assert f"{direction}/rwr_net.graphml" in files
        assert f"{direction}/seed_fisher/Kfisher.txt" in files
        assert f"{direction}/KDE_0.85/KDE_egos.txt" in files
    assert not (out / "optimization_results.txt").exists()


def test_optimal_cutoff(optimal_run):
    results = (optimal_run / "optimization_results.txt").read_text()
    assert "increased sub-network" in results and "decreased sub-network" in results
    for direction in ("increased", "decreased"):
        assert (optimal_run / direction / "KDE_optimal" / "KDE_egos.txt").exists()
        assert (optimal_run / direction / "KDE_0.7" / "KDE_egos.txt").exists()


def test_signature_enrichment_is_written(optimal_run):
    """The per-cutoff enrichment that phuego2 2.0.1 skipped is back."""
    for kde in ("optimal", "0.7"):
        assert (optimal_run / "increased" / f"KDE_{kde}" / "fisher" / "Kfisher.txt").exists()


def test_modules_are_built(optimal_run):
    networks = optimal_run / "increased" / "KDE_optimal" / "networks"
    assert (networks / "module_net.graphml").exists()
    assert (optimal_run / "increased" / "KDE_optimal" / "modules" / "module_0" / "module_egos.txt").exists()


def test_reproducible_across_hash_seeds(support, seeds_file, optimal_run, tmp_path):
    """Same input, different PYTHONHASHSEED: byte-identical results."""
    for seed in ("1", "2"):
        target = tmp_path / f"run_{seed}"
        subprocess.run([sys.executable, "-c", "from phuego.CLI import cli; cli()",
                        "main", "-sf", str(support), "-rf", str(target),
                        "-i", str(seeds_file), "-k", "optimal,0.7", "-fg", "K"],
                       check=True, capture_output=True, env={**os.environ, "PYTHONHASHSEED": seed})
    assert_identical_trees(tmp_path / "run_1", tmp_path / "run_2")
    assert_identical_trees(optimal_run, tmp_path / "run_1")


def test_layer_divisions(support, seeds_file, tmp_path):
    for division in ("sc", "one"):
        out = tmp_path / division
        result = run_main(support, seeds_file, out, "-k", "0.85", "-ld", division)
        header = (out / "rwr_scores.txt").read_text().splitlines()[0]
        if division == "sc":
            assert "increased_rc" in header and "increased_tf" in header
        else:
            assert "1 layer" in result.output


def test_legacy_syntax_still_works(support, seeds_file, tmp_path):
    out = tmp_path / "result"
    args = ["main", "-sf", str(support), "-rf", str(out), "-tpath", str(seeds_file),
            "-k", "[0.85]", "-fg", "['K']"]
    result = CliRunner().invoke(cli, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert "deprecated" in result.output
    assert (out / "increased" / "KDE_0.85" / "KDE_egos.txt").exists()


def test_missing_semsim_fails_early(support, seeds_file, tmp_path):
    result = CliRunner().invoke(cli, ["main", "-sf", str(support), "-rf", str(tmp_path / "r"),
                                      "-i", str(seeds_file), "-ss", "resnikbma"])
    assert result.exit_code != 0
    assert not (tmp_path / "r").exists()


@pytest.mark.parametrize("command", ["main", "test", "mock"])
def test_help_renders(command):
    result = CliRunner().invoke(cli, [command, "-h"])
    assert result.exit_code == 0, result.output
    assert "--test_path" not in result.output
