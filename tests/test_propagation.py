# -*- coding: utf-8 -*-

import igraph as ig
import numpy as np
import pytest

from phuego.load_seeds import load_seeds
from phuego.network_rwr import layer_pageranks


@pytest.fixture
def network():
    graph = ig.Graph.Ring(8)
    graph.add_edges([(0, 4), (2, 6)])
    graph.vs["name"] = [f"N{i}" for i in range(8)]
    graph.es["weight"] = [1.0] * graph.ecount()
    return graph


def pagerank_by_name(graph, seeds, values, damping=0.85):
    reset = np.zeros(graph.vcount())
    for v in graph.vs.select(name_in=seeds):
        reset[v.index] = values[v["name"]]
    scores = graph.personalized_pagerank(reset=reset, directed=False, damping=damping,
                                         weights="weight", implementation="prpack")
    return dict(zip(graph.vs["name"], scores))


def test_no_removal_matches_plain_pagerank(network):
    seeds = [[], [], ["N0", "N1"], [], [], ["N5"]]
    seeds_pos = {"N0": 2.0, "N1": 1.0}
    seeds_neg = {"N5": 3.0}
    rwr = layer_pageranks(network, seeds, seeds_pos, seeds_neg, ["False"], ["False"], 0.85)
    expected_pos = pagerank_by_name(network, ["N0", "N1"], seeds_pos)
    expected_neg = pagerank_by_name(network, ["N5"], seeds_neg)
    names = network.vs["name"]
    assert rwr[2] == pytest.approx([expected_pos[n] for n in names])
    assert rwr[5] == pytest.approx([expected_neg[n] for n in names])
    assert not rwr[[0, 1, 3, 4]].any()


def test_removal_lists_apply_to_their_own_direction(network):
    """ini_pos only affects increased layers and ini_neg only decreased ones."""
    original_edges = network.get_edgelist()
    seeds = [[], [], ["N0"], [], [], ["N5"]]
    seeds_pos = {"N0": 1.0}
    seeds_neg = {"N5": 1.0}
    rwr = layer_pageranks(network, seeds, seeds_pos, seeds_neg, ["N3", "N7"], ["N1"], 0.85)
    names = network.vs["name"]

    without_pos = network.copy()
    without_pos.delete_vertices([3, 7])
    expected_pos = pagerank_by_name(without_pos, ["N0"], seeds_pos)
    assert rwr[2] == pytest.approx([expected_pos.get(n, 0.0) for n in names])

    without_neg = network.copy()
    without_neg.delete_vertices([1])
    expected_neg = pagerank_by_name(without_neg, ["N5"], seeds_neg)
    assert rwr[5] == pytest.approx([expected_neg.get(n, 0.0) for n in names])

    # The caller's network is left untouched.
    assert network.vcount() == 8 and network.get_edgelist() == original_edges


def test_load_seeds_reads_both_similarity_file_names(tmp_path):
    for name, suffix in (("A", ""), ("B", "_all")):
        (tmp_path / f"{name}{suffix}.txt").write_text(f"e1\te2\tsim\n{name}\tA\t0.5\n{name}\tB\t0.25\n")
    mean_std = tmp_path / "mean_std.txt"
    mean_std.write_text("protein\tgic\nA\t0.1|0.2\nB\t0.3|0.4\n")
    seeds = tmp_path / "seeds.txt"
    seeds.write_text("A\t1.5\nB\t-2\n")
    seeds_pos, seeds_neg, layers, *_, ssim = load_seeds(
        layer_path=None, sim_mean_std_path=str(mean_std),
        sim_all_folder_path=str(tmp_path) + "/", input_file=str(seeds), graph_nodes=["A", "B"])
    assert seeds_pos == {"A": 1.5} and seeds_neg == {"B": 2.0}
    assert layers == [[], [], ["A"], [], [], ["B"]]
    assert ssim == {"A": {"A": 0.5, "B": 0.25}, "B": {"A": 0.5, "B": 0.25}}


def test_load_seeds_stops_when_no_input_protein_is_in_the_network(tmp_path):
    mean_std = tmp_path / "mean_std.txt"
    mean_std.write_text("protein\tgic\nA\t0.1|0.2\n")
    seeds = tmp_path / "seeds.txt"
    seeds.write_text("Q9WTL4\t1.5\nP97447\t-2\n")
    with pytest.raises(SystemExit, match="None of the 2 non-zero input proteins"):
        load_seeds(layer_path=None, sim_mean_std_path=str(mean_std),
                   sim_all_folder_path=str(tmp_path) + "/", input_file=str(seeds),
                   graph_nodes=["A", "B"])


def test_empty_supernode_network_is_written_without_warning(network, tmp_path):
    """A single ego has no pair to link, so the supernode network is empty."""
    import warnings
    from phuego.ego2module import merge_egos

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        merge_egos(network=network, kde_cutoff=[0.85], res_folder=str(tmp_path) + "/",
                   uniprot_to_gene={}, supernodes={0.85: {"N0": ["N0", "N1"]}},
                   all_nodes={0.85: ["N0", "N1"]}, direction="increased",
                   geneset_path=None, fisher_geneset=[], fisher_threshold=0.05,
                   damping_module_detection=0.85)
    written = tmp_path / "increased_supernodes_net_0.85.txt"
    assert written.exists() and written.read_text() == ""
