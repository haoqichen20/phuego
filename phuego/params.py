# -*- coding: utf-8 -*-
"""
Validation and normalisation of user parameters, shared by phuego() and phuego_mock().
"""

import ast
import os
import sys
import warnings

import numpy as np


KDE_MIN = 0.5
KDE_MAX = 0.95
DAMPING_MIN = 0.5
DAMPING_MAX = 0.95
FISHER_GENESETS = ["P", "F", "C", "K", "R", "RT", "D", "B", "KDi", "KDr", "Dc"]
FISHER_BACKGROUNDS = ["proteome", "intact"]
LAYER_DIVISIONS = {
    "phos": "pfam_domains.txt",
    "sc": "receptor_tf.txt",
    "one": None,
    "custom": None,
}


def _deprecated(message):
    warnings.warn(message, FutureWarning, stacklevel=3)
    print("WARNING: " + message, file=sys.stderr)


def _legacy_literal(value, name, example):
    """Turn a v1-style Python literal (e.g. "[0.85]") into a comma-separated string."""
    if isinstance(value, str) and value.strip().startswith("["):
        try:
            value = ast.literal_eval(value.strip())
        except (ValueError, SyntaxError):
            sys.exit(f"Could not parse {name} '{value}'.")
        _deprecated(f"The list syntax for {name} is deprecated, use a comma-separated list instead (e.g. {example}).")
    if isinstance(value, (list, tuple, set)):
        value = ",".join(str(v) for v in value)
    elif not isinstance(value, str):
        value = str(value)
    return value


def translate_kde_field(field):
    """Translate one comma-separated field of kde_cutoff into a list of values."""
    if field == "optimal":
        return ["optimal"]
    bounds = field.split("-")
    try:
        values = [np.float64(b).round(2) for b in bounds]
    except ValueError:
        sys.exit("kde_cutoff must be 'optimal' and/or float numbers within "
                 f"[{KDE_MIN}-{KDE_MAX}], written as a list (comma-separated) "
                 "or as a range (min-max), rounded to two decimal places.")
    if any(v < KDE_MIN or v > KDE_MAX for v in values):
        sys.exit(f"kde_cutoff values must be within [{KDE_MIN}-{KDE_MAX}], got '{field}'.")
    if len(values) == 1:
        return values
    if len(values) != 2 or values[0] >= values[1]:
        sys.exit(f"Ranges for kde_cutoff must be two increasing values (min-max), got '{field}'.")
    return list(np.arange(values[0], values[1] + 0.005, 0.01).round(2))


def parse_kde_cutoff(kde_cutoff):
    """
    Return the KDE cutoffs as a list in a fixed order: 'optimal' first, then
    increasing floats. Accepts 'optimal,0.75,0.82-0.95', a float, a list, or
    the deprecated v1 literal "[0.85]".
    """
    kde_cutoff = _legacy_literal(kde_cutoff, "kde_cutoff", "-k 0.5,0.85")
    values = set()
    for field in kde_cutoff.replace(" ", "").split(","):
        if field:
            values.update(translate_kde_field(field))
    if not values:
        sys.exit("kde_cutoff is empty.")
    floats = sorted(float(v) for v in values if v != "optimal")
    return (["optimal"] if "optimal" in values else []) + floats


def parse_fisher_geneset(fisher_geneset):
    """Return gene set codes as a list, accepting 'K,P' or the deprecated "['K','P']"."""
    fisher_geneset = _legacy_literal(fisher_geneset, "fisher_geneset", "-fg K,P")
    genesets = [g for g in fisher_geneset.replace(" ", "").split(",") if g]
    for geneset in genesets:
        if geneset not in FISHER_GENESETS:
            sys.exit(f"fisher genesets should be chosen from {','.join(FISHER_GENESETS)}, got '{geneset}'.")
    return genesets


def check_damping(name, value):
    """Reject values PageRank cannot use; warn outside the recommended range."""
    if not isinstance(value, (int, float)) or not 0 < value < 1:
        sys.exit(f"{name} should be a number strictly between 0 and 1, got {value}.")
    if value < DAMPING_MIN or value > DAMPING_MAX:
        print(f"WARNING: {name}={value} is outside the recommended range "
              f"[{DAMPING_MIN}, {DAMPING_MAX}].", file=sys.stderr)


def check_rwr_threshold(rwr_threshold):
    if not isinstance(rwr_threshold, float) or rwr_threshold > 0.1 or rwr_threshold < 0.01:
        sys.exit("rwr_threshold should be a float number within range [0.01, 0.1]")


def resolve_layer_path(layer_division, support_data_folder, layer_definition_path=""):
    """
    Return the layer definition file for layer_division, or None for no layers.
    """
    if layer_division not in LAYER_DIVISIONS:
        sys.exit(f"layer_division should be one of {', '.join(LAYER_DIVISIONS)}, got '{layer_division}'.")
    if layer_division == "custom":
        if not layer_definition_path:
            sys.exit("layer_division 'custom' requires a layer definition file (-ldpath).")
        if not os.path.isfile(layer_definition_path):
            sys.exit(f"Layer definition file not found: {layer_definition_path}")
        return layer_definition_path
    if layer_division == "one":
        return None
    return support_data_folder + LAYER_DIVISIONS[layer_division]


def geneset_folder(support_data_folder, fisher_background):
    if fisher_background not in FISHER_BACKGROUNDS:
        sys.exit("Please provide a valid fisher background, either proteome or intact.")
    return support_data_folder + fisher_background + "/"


def available_semsims(support_data_folder):
    networks = support_data_folder + "networks/"
    if not os.path.isdir(networks):
        return []
    return sorted(f[:-len("_random")] for f in os.listdir(networks)
                  if f.endswith("_random") and os.path.isdir(networks + f))


def check_support_folder(support_data_folder, semsim, layer_path, geneset_path, fisher_geneset):
    """Fail early, listing every support file the run needs but cannot find."""
    required = [
        support_data_folder + "uniprot_to_gene.tab",
        support_data_folder + f"networks/{semsim}.txt",
        support_data_folder + f"networks/{semsim}_raw.txt",
        support_data_folder + f"networks/{semsim}_random/",
        support_data_folder + f"{semsim}_mean_std.txt",
        support_data_folder + f"{semsim}_sim/",
    ]
    if layer_path is not None:
        required.append(layer_path)
    for geneset in fisher_geneset:
        for suffix in ("", "_count", "_descr"):
            required.append(geneset_path + geneset + suffix + ".txt")
    missing = [p for p in required if not os.path.exists(p)]
    if missing:
        message = "The support folder is missing files needed for this run:\n  " + "\n  ".join(missing)
        found = available_semsims(support_data_folder)
        if found:
            message += f"\nSemantic similarity types available in this folder: {', '.join(found)}"
        sys.exit(message)
