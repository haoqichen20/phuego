Output
======

Overview
~~~~~~~~

phuEGO outputs numerous files generated at each step of the algorithm,
organized into a folder structure. The diagram below shows the folder structure,
highlighting in red the key output of phuEGO.
If the user prefers to navigate the files without the deep folder structure, 
they can use the flag **--dont_convert2folder**.

In brief, a user input protein list (seeds) is divided into two
directions using the signs of the scores. In each direction, it is
expanded through network propagation into a very large list (rwr). Then
this list is narrowed down (depending on where the user sets the
KDE_cutoff) by extracting only the ego networks of seed nodes (ego), and
further filtered and clustered by keeping interlinked egos (modules).

.. image:: ./../images/output_structure.png


Final results: module networks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The module network files highlighted in red are the final output of phuEGO. 
They contain a network made up of all the modules. There are three files
in /direction/KDE_cutoff/networks/:

.. code-block::

   - module_net.graphml
   - module_net_edgelist.csv
   - module_net_nodes_attribute.csv

The first file is a network file that can be imported directly into Cytoscape or other 
network visualization/analysis software. Different formats can be provided through the 
**-nf** parameter, but the default .graphml format contains information for module annotation.
To aid downstream analysis, phuEGO also exports an annotated edge list and 
node list as .csv files.

Conceptually, the modules resemble a canonical signalling "pathway". Gene set over-representation analysis
is performed for the protein list of each module separately to annotate the module function (/direction/KDE_cutoff/modules/module_n/fisher/). 
By comparing this with the test result of the seeds (in /seed_fisher), the user can examine whether phuEGO indeed boosts the signal from the seeds. 
The gene set databases are
part of the support dataset. In total, 11 databases are included, and
one or more databases can be specified by providing their abbreviations to the
**-fg** parameter.

.. code-block::

   -P: enrichment against Gene Ontology biological process. Output file: Pfisher.txt
   -F: enrichment against Gene Ontology molecular function. Output file: Ffisher.txt
   -C: enrichment against Gene Ontology cellular component. Output file: Cfisher.txt
   -K: enrichment against KEGG. Output file: Kfisher.txt
   -R: enrichment against Reactome when only the leaves are considered as annotation. Output file: Rfisher.txt
   -RT: enrichment against Reactome when the whole hierarchy is considered. Output file: RTfisher.txt
   -D: enrichment against DisGeNET. Output file: Dfisher.txt
   -B: enrichment against Bioplanet. Output file: Bfisher.txt
   -KDi: enrichment against KEGG disease. Output file: KDifisher.txt
   -KDr: enrichment against KEGG drug. Output file: KDrfisher.txt
   -Dc: enrichment against DisGeNET (curated). Output file: Dcfisher.txt




Optimal KDE cutoff
~~~~~~~~~~~~~~~~~~

When **-k** contains ``optimal`` (the default), the results for the selected cutoff are stored in
``/direction/KDE_optimal/`` with the same structure as the fixed cutoffs (``/direction/KDE_0.85/``).
The cutoff selected for each direction is written to ``optimization_results.txt`` in the result folder.


Intermediate results
~~~~~~~~~~~~~~~~~~~~

Results of the seed network propagation are stored in the top level of the result folder. These
files can be reused by phuEGO to save time when the user provides the flag **-ru**.

.. code-block::

   - pvalues.txt
   - rwr_scores.txt
   - start_seeds.txt

The pvalues.txt file contains the p-values for each node of the network.
It has seven columns; the first column holds the UniProt IDs.

Columns 2, 3 and 4 hold the p-values for the increased
phosphorylation nodes: the second column when the increased phosphorylated
tyrosine kinases are used as seed nodes, the third column when all the other
increased phosphorylated kinases are used as seed nodes, and the fourth column
when the increased phosphorylated substrates are used as seed nodes.

Columns 5, 6 and 7 hold the p-values for the decreased
phosphorylation nodes: the fifth column when the decreased phosphorylated
tyrosine kinases are used as seed nodes, the sixth column when all the other
decreased phosphorylated kinases are used as seed nodes, and the seventh column
when the decreased phosphorylated substrates are used as seed nodes.

A value greater than 950 indicates p < 0.05, and a value
greater than 990 indicates p < 0.01.

The rwr_scores.txt file has the same format as pvalues.txt, except that
its values are RWR scores.
The start_seeds.txt file is essentially the user input.

Network files of the seed propagation and of the ego decomposition are exported at:

.. code-block::

   - decreased/rwr_net.graphml
   - increased/rwr_net.graphml
   - decreased/KDE_cutoff/networks/KDE.graphml
   - increased/KDE_cutoff/networks/KDE.graphml

At the ego level, a text file lists the proteins in the ego
network of each seed, one seed per row. The first column is the seed node and
the remaining columns are the neighbors associated with it.
By default, rows that contain only the seed are left out when the network is
generated; with **-ie**, they are included.

.. code-block::

   - decreased/KDE_cutoff/KDE_egos.txt
   - increased/KDE_cutoff/KDE_egos.txt

On the module level, for each module, a similar text file is generated,
containing only module-specific seeds and the associated nodes.

.. code-block::

   - decreased/KDE_cutoff/modules/module_N/module_egos.txt
   - increased/KDE_cutoff/modules/module_N/module_egos.txt