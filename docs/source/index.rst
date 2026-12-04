Welcome to phuEGO's documentation!
==================================

**phuEGO** is a network-based method to reconstruct active signalling
pathways from phosphoproteomics and single-cell RNA-seq datasets. It combines three-layer
network propagation with ego network decomposition to provide small
networks comprising active functional signalling modules. phuEGO boosts
the signal-to-noise ratio from global phosphoproteomics datasets,
enriches the resulting networks for functional phosphosites and allows
the improved comparison and integration across datasets.

The Python package offers a command line interface (CLI) that implement
the method. Please follow the :ref:`documentation` below **step-by-step** for
setting up and running your analysis.


.. _documentation:

Documentation
-------------

.. toctree::
   :maxdepth: 2

   installation
   support_data
   mock_test_run
   input_preparation
   usage_cli
   output


Changelog
---------

For a detailed history of changes, see the
`Changelog <https://github.com/haoqichen20/phuego/blob/master/CHANGELOG.md>`__.


.. _citation:

Citation
--------

Please cite phuEGO if you use it in your analysis.

   **phuEGO: A Network-Based Method to Reconstruct Active Signaling
   Pathways From Phosphoproteomics Datasets** *Girolamo Giudice, Haoqi
   Chen, Thodoris Koutsandreas, Evangelia Petsalaki* Molecular & Cellular
   Proteomics, 23(6), 100771, 2024. doi:
   `10.1016/j.mcpro.2024.100771 <https://doi.org/10.1016/j.mcpro.2024.100771>`__

.. code:: bibtex

   @article{giudice_phuego_2024,
       title = {{phuEGO}: {A} Network-Based Method to Reconstruct Active Signaling Pathways From Phosphoproteomics Datasets},
       author = {Giudice, Girolamo and Chen, Haoqi and Koutsandreas, Thodoris and Petsalaki, Evangelia},
       journal = {Molecular \& Cellular Proteomics},
       volume = {23},
       number = {6},
       pages = {100771},
       year = {2024},
       publisher = {Elsevier BV},
       issn = {1535-9476},
       doi = {10.1016/j.mcpro.2024.100771},
       url = {https://doi.org/10.1016/j.mcpro.2024.100771},
   }


Contributors
------------

The algorithm and initial scripts of phuEGO are developed by Girolamo
Giudice (`@girolamogiudice <https://github.com/girolamogiudice>`__) and
Evangelia Petsalaki at `EMBL-EBI <https://www.ebi.ac.uk/>`__.

The Python package and CLI application are developed by Haoqi Chen
(`@haoqichen20 <https://github.com/haoqichen20>`__) at
`EMBL-EBI <https://www.ebi.ac.uk/>`__.

The optimal KDE cutoff search and single-cell support are developed by
Thodoris Koutsandreas at `EMBL-EBI <https://www.ebi.ac.uk/>`__.

The version 2.0.0 update of the package is developed by João Cavalcante
(`@jvfe <https://github.com/jvfe>`__).