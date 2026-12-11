# -*- coding: utf-8 -*-
"""
Runs against a real support dataset (e.g. support_data_045). Skipped unless
PHUEGO_SUPPORT_DIR points to the unpacked folder:

    PHUEGO_SUPPORT_DIR=/path/to/support_data_045 pytest -m slow
"""

import os

import pytest
from click.testing import CliRunner

from phuego.CLI import cli

SUPPORT = os.environ.get("PHUEGO_SUPPORT_DIR")

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not SUPPORT, reason="set PHUEGO_SUPPORT_DIR to run against a real support dataset"),
]


def invoke(args):
    result = CliRunner().invoke(cli, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    return result


def test_phosphoproteomics_example(tmp_path):
    """The bundled EGF phosphoproteomics example with gic similarity and kinase layers."""
    out = tmp_path / "phos"
    invoke(["test", "-sf", SUPPORT, "-rf", str(out), "-k", "0.85", "-fg", "K"])
    assert (out / "increased" / "KDE_0.85" / "networks" / "module_net.graphml").exists()


def test_single_cell_style_run(tmp_path):
    """Receptor and TF seeds with resnikbma similarity and receptor/TF layers."""
    support = SUPPORT.rstrip("/") + "/"
    if not os.path.isdir(support + "resnikbma_sim"):
        pytest.skip("support folder has no resnikbma similarity")
    with open(support + "networks/resnikbma.txt") as f:
        in_network = {node for line in f for node in line.split("\t")[:2]}
    layers = {}
    with open(support + "receptor_tf.txt") as f:
        for line in f:
            name, *proteins = line.strip().split("\t")
            layers[name] = sorted(p for p in proteins if p in in_network
                                  and os.path.isfile(f"{support}resnikbma_sim/{p}.txt"))
    seeds = [(p, 1.0 + i % 5) for i, p in enumerate(layers["rc"][:15] + layers["tf"][:15])]
    seeds += [(p, -1.0 - i % 5) for i, p in enumerate(layers["rc"][15:25] + layers["tf"][15:25])]
    seeds_file = tmp_path / "seeds.txt"
    seeds_file.write_text("".join(f"{p}\t{v}\n" for p, v in seeds))

    out = tmp_path / "sc"
    invoke(["main", "-sf", support, "-rf", str(out), "-i", str(seeds_file),
            "-ss", "resnikbma", "-ld", "sc", "-k", "0.85", "-fg", "P,RT,K"])
    header = (out / "rwr_scores.txt").read_text().splitlines()[0]
    assert "increased_rc" in header and "increased_tf" in header
    assert (out / "increased" / "KDE_0.85").is_dir()
