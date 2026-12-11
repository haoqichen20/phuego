Input preparation
=================

The main input of phuEGO is a tab-delimited text file with two columns and no header.
The first column contains the proteins' UniProt IDs and the second column contains
:ref:`aggregated <aggregation>` log2-fold change (LFC) or other scores for each protein.
The score dictates the probability by which the random walk process will restart
from the associated node, subject to influence by the scores of other nodes
within the same layer (read more about the
`personalized PageRank <https://python.igraph.org/en/stable/api/igraph.GraphBase.html#igraph.GraphBase.personalized_pagerank>`__ algorithm).
Users can :ref:`view the example input data <example_input>`.

.. _aggregation:

Aggregating phosphosites
~~~~~~~~~~~~~~~~~~~~~~~~

A phosphoproteomics experiment typically produces a list of phosphosites with 
LFC between test and control samples. To perform network propagation
using a protein-protein interaction network, the phosphosites need to be aggregated
into a protein list. In the main analysis of the :ref:`publication <citation>`, this is performed by
filtering phosphosites on `functional scores <https://www.nature.com/articles/s41587-019-0344-3>`__, 
and aggregating using maximal LFC. Users can follow the same practice, or adjust it where they deem appropriate.

Besides functional scores, predicted signs of regulation of the phosphosites on protein functions could also be used
during the aggregation step.