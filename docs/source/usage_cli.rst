Running phuEGO
==============

The main analysis of phuEGO is run through the command line interface (CLI). 
Paths for the supporting dataset, input data, and the desired result folder 
should be provided, along with other parameters. Check all parameters of the CLI with:

.. code-block:: bash

   phuego main -h

Most parameters have default values assigned. The parameters are divided into 
several groups for clarity, following the flow of the analysis. 
Below, we showcase the usage of the software with a few examples.

.. _CLI:

Analysis with default parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Analyzing an input file named protein_list.txt.

.. code-block:: bash

   phuego main\
    -sf "path/to/support_data_folder/"\
    -rf "path/to/desired_result_folder/"\
    -i "path/to/protein_list.txt"


.. _reuse:

Reusing seed propagation results, kde_cutoff and gene sets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

As seed propagation is the most time-consuming step, phuEGO saves
the intermediate results in three files
(start_seeds.txt, rwr_scores.txt, pvalues.txt).
The user can reuse them to skip the seed propagation step
by providing the flag **-ru**. This allows testing downstream steps with
different parameters conveniently.

The parameter **-k** is a threshold that dictates the signal contraction steps (ego_decomposition), 
and has the most influence on the results. A larger kde_cutoff results in smaller networks. By default
(**-k optimal**) phuEGO searches for the optimal cutoff of each sub-network: it decomposes the network
at every cutoff between 0 and 0.99, compares the resulting networks and picks a cutoff with non-negative
matrix factorisation. The selected values are written to ``optimization_results.txt`` and the results
to ``KDE_optimal`` folders. phuEGO also allows testing fixed cutoff values in the same execution, as a
comma-separated list and/or ranges within [0.5, 0.95], e.g. ``-k optimal,0.75,0.82-0.95``.
Note that the optimal search decomposes the network 100 times and is therefore slower.

phuEGO has built-in lists of gene sets for gene set over-representation analysis (Fisher's exact test) 
of the seed nodes, the nodes of the final network modules, and intermediate steps. Testing all these lists 
helps determine the effect of the signal expansion and contraction steps. For interpreting the results, the user 
would be most interested in the modules. The gene sets are chosen with the parameter **-fg**, 
as a comma-separated list chosen from P (GO biological process), F (GO molecular function), C (GO cellular
component), K (KEGG pathways), R (Reactome leaf terms), RT (Reactome), D (DisGeNET), B (Bioplanet),
KDi (KEGG disease), KDr (KEGG drug) and Dc (DisGeNET curated). See :doc:`output` for more details.

.. note::

   Before version 2.0.0, **-k** and **-fg** took Python lists (``-k "[0.5, 0.85]"``, ``-fg "['K','R']"``)
   and the input file was given with **-tpath**. These forms still work but are deprecated.

.. container::
   
   Analyzing the same input data while reusing the network propagation results,
   testing three KDE cutoff values, performing over-representation analysis
   against different gene sets and exporting the network in a different format.

   .. code-block:: bash
   
      phuego main\
       -sf "path/to/support_data_folder/"\
       -rf "path/to/desired_result_folder/"\
       -i "path/to/protein_list.txt"\
       -ru\
       -k "0.5,0.7,0.85"\
       -fg "K,R,B"\
       -nf "ncol"


.. _damping:

Damping factors
~~~~~~~~~~~~~~~

The damping factor dictates the behaviour of the random walk with restart, 
which is implemented by the 
`personalized_pagerank <https://python.igraph.org/en/stable/api/igraph.GraphBase.html#igraph.GraphBase.personalized_pagerank>`__
algorithm. Specifically, at every step of the random walk, the walk restarts with probability **1 - damping**.
Since the personalized_pagerank algorithm is used in three steps of phuEGO, there are three parameters for this. 
These parameters have limited influence on the final results. 
We suggest keeping all damping factors at the default value of 0.85, following the original PageRank implementation, 
or testing a couple of values for damping_seed only, which has the most influence of the three.
Values must be strictly between 0 and 1; phuEGO warns about values outside the recommended range [0.5, 0.95].
Analyses with different damping factor values need to be submitted as separate jobs.

.. container::

   .. code-block:: bash
   
      phuego main\
       -sf "path/to/support_data_folder/"\
       -rf "path/to/desired_result_folder/"\
       -i "path/to/protein_list.txt"\
       -ds 0.7\
       -k "0.5,0.7,0.85"

.. _user_defined_layers:

User defined layers
~~~~~~~~~~~~~~~~~~~

By default, phuEGO separates proteins into three layers: tyrosine kinases, 
serine/threonine kinases, and others (**-ld phos**), and performs random walk with restart 
(PageRank) within each layer. A node is significant if it is significant in any layer.
For single-cell data, **-ld sc** separates receptors, transcription factors and others, using
``receptor_tf.txt`` from the support dataset. Users can provide their own definition of layers,
or run the method with one or two layers where they see fit. 

The customized layer definition can be provided as a tab-delimited text file, with the first row as layer1,
the second row as layer2, and the layer names in the first column. UniProt IDs should be used. 
For a three-layer classification, define two layers; all other proteins are classified as the third layer. 
For a two-layer classification, define one layer only. To treat the input as a single layer, use **-ld one**.

Format of layer definition:

.. code-block::

   layer1_name uniprotID_1 uniprotID_2 uniprotID_3 
   layer2_name uniprotID_4 uniprotID_5 uniprotID_6

Example code:

.. code-block:: bash

   # Run with customized layers
   phuego main\
    -sf "path/to/support_data_folder/"\
    -rf "path/to/desired_result_folder/"\
    -i "path/to/protein_list.txt"\
    -ld "custom"\
    -ldpath "path/to/layer_definition.txt"

   # Run as one layer.
   phuego main\
    -sf "path/to/support_data_folder/"\
    -rf "path/to/desired_result_folder/"\
    -i "path/to/protein_list.txt"\
    -ld "one"


.. _single_cell:

Single-cell data
~~~~~~~~~~~~~~~~

phuEGO can also extract signalling modules from single-cell RNA-seq data. The input has the same
format as for phosphoproteomics (UniProt ID and a signed score per line), where the scores usually
come from inferred receptor and transcription factor activities. We recommend the resnikbma semantic
similarity (**-ss resnikbma**) of the premade support dataset and the receptor/transcription factor
layers (**-ld sc**), or a custom layer file if your seeds come with their own receptor/TF labels.
Seeds without a semantic similarity file in the support dataset must be removed from the input.

.. code-block:: bash

   phuego main\
    -sf "path/to/support_data_045/"\
    -rf "path/to/desired_result_folder/"\
    -i "path/to/seeds.txt"\
    -ss resnikbma\
    -ld sc\
    -k "optimal,0.7"\
    -fg "P,RT,K"


.. _remove_perturbed_node:

Removing perturbed nodes
~~~~~~~~~~~~~~~~~~~~~~~~

In a drug treatment or knockout experiment, one might want to remove the
knocked-out targets from the reference network before performing network
propagation, assuming that they are no longer present or functional. 
To do so, write a .csv file as below and provide it to phuEGO:

.. code-block::

   UniprotID_1,UniprotID_2,UniprotID_3
   UniprotID_1,UniprotID_2,UniprotID_3

Here, row 1 is the list of targets to be removed from the network
propagation of upregulated input proteins, and row 2 the list for downregulated ones.
Normally, one would expect these to be the same. Each list only affects
its own direction. The file is provided as follows:

.. code:: bash

   phuego main\
    -sf "path/to/support_data_folder/"\
    -rf "path/to/desired_result_folder/"\
    -i "path/to/protein_list.txt"\
    -ipath "path/to/targets_list.csv"



.. _batch_job:

Batch job submission
~~~~~~~~~~~~~~~~~~~~

Each phuEGO run works with one protein list and one set of damping factors. If
you have multiple protein lists (e.g., from a set of experiments) and/or
would like to test multiple damping factors, you can submit them as a batch of jobs. Below we
provide a .sh script for an LSF cluster as an example.

To do so, first create a test_datasets.txt file that stores the paths to
all your protein list files:

.. code-block::

   path/to/protein_list_1.txt
   path/to/protein_list_2.txt
   path/to/protein_list_3.txt

Then submit your jobs using the following .sh script. The output will be
organized into a two-layer folder structure under your specified
result_dir. Modify the argument values to suit your needs.

.. code-block:: bash

   #!/bin/bash

   # Path to the dataset file
   dataset_file="path/to/test_datasets.txt"

   # Read dataset names from the file into an array
   readarray -t datasets < "$dataset_file"

   # Result folder.
   result_dir="path/to/result_dir"

   # Run phuEGO.
   i=0
   for line in "${datasets[@]}"; do
       # Create numerical job name.
       job_name="job_$((i+1))"
       ((i++))

       # Extract the last level from the input.
       experiment=$(echo "$line" | rev | cut -d'/' -f1 | rev)
       
       # Create the experiment dir.
       exp_dir="$result_dir/$experiment"

       dampings=(0.5 0.7 0.85)
       for damping in "${dampings[@]}"; do
           # Create the damping dir.
           damping_dir="$exp_dir/$damping"
           mkdir -p $damping_dir

           # Use 4 cores to accelerate.
           bsub -n 4 -M 4096 -R "rusage[mem=4096]" -o log.txt -e err.txt -J "$job_name" \
           phuego main\
            -sf "path/to/support_data/"\
            -rf "$damping_dir"\
            -i "$line"\
            -ds $damping
       done
   done