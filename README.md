[![Read the Docs](https://img.shields.io/readthedocs/phuego)](https://phuego.readthedocs.io/en/latest/index.html)
[![PyPI - Version](https://img.shields.io/pypi/v/phuego)](https://pypi.org/project/phuego/)
[![PyPI - Python Version](https://img.shields.io/pypi/pyversions/phuego)](https://pypi.org/project/phuego/)
[![PyPI - Wheel](https://img.shields.io/pypi/wheel/phuego)](https://pypi.org/project/phuego/)

# phuEGO: a network-based method to reconstruct active signalling pathways

phuEGO is a network-based method to reconstruct active signalling pathways from phosphoproteomics datasets. It combines three-layer network propagation with ego network decomposition to provide small networks comprising active functional signalling modules. PhuEGO boosts the signal-to-noise ratio from global phosphoproteomics datasets, enriches the resulting networks for functional phosphosites and allows the improved comparison and integration across datasets.

Since version 2.0.0, phuEGO also analyses single-cell RNA-seq data (receptor and transcription factor activities as seeds, `-ld sc`, `-ss resnikbma`) and searches for the optimal KDE cutoff by default (`-k optimal`).

```bash
pip install phuego

# Phosphoproteomics
phuego main -sf path/to/support_data_045/ -rf results/ -i protein_list.txt

# Single-cell
phuego main -sf path/to/support_data_045/ -rf results/ -i seeds.txt -ss resnikbma -ld sc -fg P,RT,K
```

Refer to [documentation](https://phuego.readthedocs.io/en/latest/) for details on installation and execution.
The package is currently distributed with [PyPI](https://pypi.org/project/phuego/).

phuEGO needs a support dataset containing the processed reference network with semantic similarity:

- **support_data_045** (recommended): gic, resnikbma and consensus similarities, for phosphoproteomics and single-cell data, on [Zenodo](https://doi.org/10.5281/zenodo.24835194). See the [support data documentation](https://phuego.readthedocs.io/en/latest/support_data.html).
- **support_data_slim** (legacy, gic only): the dataset used in the publication, on [Zenodo](https://zenodo.org/records/10839901).

A [Nextflow pipeline](https://github.com/haoqichen20/phuego_support) is available to generate a customized support dataset.

## Citation

Please cite phuEGO if you use it in your analysis.

> **phuEGO: A Network-Based Method to Reconstruct Active Signaling Pathways From Phosphoproteomics Datasets** <br> _Girolamo Giudice, Haoqi Chen, Thodoris Koutsandreas, Evangelia Petsalaki_ <br>
> Molecular & Cellular Proteomics, 23(6), 100771, 2024 <br>
> doi: [10.1016/j.mcpro.2024.100771](https://doi.org/10.1016/j.mcpro.2024.100771) <br>

Citation metadata is also available in [CITATION.cff](CITATION.cff).

## Contributors

The algorithm and initial scripts of phuEGO were developed by Girolamo Giudice ([@girolamogiudice](https://github.com/girolamogiudice)) and Evangelia Petsalaki at [EMBL-EBI](https://www.ebi.ac.uk/).

The Python package and command line interface were developed by Haoqi Chen ([@haoqichen20](https://github.com/haoqichen20)) at [EMBL-EBI](https://www.ebi.ac.uk/).

The optimal KDE cutoff search and single-cell support were developed by Thodoris Koutsandreas at [EMBL-EBI](https://www.ebi.ac.uk/).

The version 2.0.0 update of the package is developed by João Cavalcante ([@jvfe](https://github.com/jvfe)).
