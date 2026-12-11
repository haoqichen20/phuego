# -*- coding: utf-8 -*-
"""
A small synthetic support dataset with the same layout as the premade one,
so the whole pipeline can run in seconds.
"""

import os
import random

import igraph as ig
import numpy as np
import pytest

N_CLUSTERS = 4
CLUSTER_SIZE = 20
N_RANDOM = 1000


def node_name(i):
    return f"P{i:05d}"


def build_network(rng):
    """Four dense clusters joined by a few bridges, so propagation has structure."""
    n = N_CLUSTERS * CLUSTER_SIZE
    edges = set()
    for c in range(N_CLUSTERS):
        members = range(c * CLUSTER_SIZE, (c + 1) * CLUSTER_SIZE)
        for a in members:
            for b in members:
                if a < b and rng.random() < 0.3:
                    edges.add((a, b))
        # chain the cluster so it is connected
        for a in list(members)[:-1]:
            edges.add((a, a + 1))
    for c in range(N_CLUSTERS - 1):
        edges.add((c * CLUSTER_SIZE, (c + 1) * CLUSTER_SIZE + 1))
    graph = ig.Graph(n=n, edges=sorted(edges))
    graph.vs["name"] = [node_name(i) for i in range(n)]
    return graph


def similarity(a, b):
    """High within a cluster, low across clusters."""
    if a == b:
        return 1.0
    same = (a // CLUSTER_SIZE) == (b // CLUSTER_SIZE)
    base = 0.7 if same else 0.02
    return round(base + 0.01 * ((a * 7 + b * 13) % 10), 4)


def normalise(graph, weights):
    strength = np.zeros(graph.vcount())
    for (a, b), w in zip(graph.get_edgelist(), weights):
        strength[a] += w
        strength[b] += w
    return [w / np.sqrt(strength[a] * strength[b]) for (a, b), w in zip(graph.get_edgelist(), weights)]


def write_network(path, graph, weights):
    names = graph.vs["name"]
    with open(path, "w") as f:
        for (a, b), w in zip(graph.get_edgelist(), weights):
            f.write(f"{names[a]}\t{names[b]}\t{w}\n")


def make_support(root, semsim="gic", sim_suffix=""):
    rng = np.random.default_rng(1)
    graph = build_network(rng)
    names = graph.vs["name"]
    n = graph.vcount()
    os.makedirs(root / "networks" / f"{semsim}_random")
    os.makedirs(root / f"{semsim}_sim")

    def edge_sims(g):
        return [similarity(names.index(g.vs[a]["name"]), names.index(g.vs[b]["name"]))
                for a, b in g.get_edgelist()]

    raw = edge_sims(graph)
    write_network(root / "networks" / f"{semsim}_raw.txt", graph, raw)
    write_network(root / "networks" / f"{semsim}.txt", graph, normalise(graph, raw))
    degrees = graph.degree()
    for i in range(N_RANDOM):
        ig.set_random_number_generator(random.Random(i))
        while True:
            rand = ig.Graph.Degree_Sequence(degrees, method="vl")
            if rand.is_connected():
                break
        rand.vs["name"] = names
        write_network(root / "networks" / f"{semsim}_random" / f"{i}.txt", rand,
                      normalise(rand, edge_sims(rand)))
    ig.set_random_number_generator(random)

    with open(root / f"{semsim}_mean_std.txt", "w") as f:
        f.write(f"protein\t{semsim}\n")
        for a in range(n):
            vals = [similarity(a, b) for b in range(n) if b != a]
            f.write(f"{names[a]}\t{np.mean(vals)}|{np.std(vals)}\n")
    for a in range(n):
        with open(root / f"{semsim}_sim" / f"{names[a]}{sim_suffix}.txt", "w") as f:
            f.write(f"e1\te2\t{semsim}_sim\n")
            for b in range(n):
                f.write(f"{names[a]}\t{names[b]}\t{similarity(a, b)}\n")

    # Layers: the first node of each cluster is a "kinase"/"receptor", the second a "TF".
    firsts = [names[c * CLUSTER_SIZE] for c in range(N_CLUSTERS)]
    seconds = [names[c * CLUSTER_SIZE + 1] for c in range(N_CLUSTERS)]
    (root / "pfam_domains.txt").write_text("yk\t" + "\t".join(firsts) + "\nstk\t" + "\t".join(seconds) + "\n")
    (root / "receptor_tf.txt").write_text("rc\t" + "\t".join(firsts) + "\ntf\t" + "\t".join(seconds) + "\n")
    (root / "uniprot_to_gene.tab").write_text("".join(f"{x}\tGENE{x[1:]}\n" for x in names))

    # One pathway per cluster, for every gene set code.
    for background in ("intact", "proteome"):
        os.makedirs(root / background)
        for code in ("K", "P", "KDi"):
            with open(root / background / f"{code}.txt", "w") as f:
                for a in range(n):
                    f.write(f"{names[a]}\t{code}path{a // CLUSTER_SIZE}\n")
            with open(root / background / f"{code}_count.txt", "w") as f:
                for c in range(N_CLUSTERS):
                    f.write(f"{code}path{c}\t{CLUSTER_SIZE}\n")
            with open(root / background / f"{code}_descr.txt", "w") as f:
                for c in range(N_CLUSTERS):
                    f.write(f"{code}path{c}\tPathway {c}\n")
    return graph


@pytest.fixture(scope="session")
def support(tmp_path_factory):
    root = tmp_path_factory.mktemp("support")
    make_support(root)
    return root


@pytest.fixture(scope="session")
def seeds_file(tmp_path_factory):
    """Increased seeds in cluster 0, decreased seeds in cluster 2."""
    path = tmp_path_factory.mktemp("input") / "seeds.txt"
    lines = [f"{node_name(i)}\t{2.0 + i % 3}\n" for i in range(0, 10)]
    lines += [f"{node_name(i)}\t{-2.0 - i % 3}\n" for i in range(2 * CLUSTER_SIZE, 2 * CLUSTER_SIZE + 10)]
    path.write_text("".join(lines))
    return path
