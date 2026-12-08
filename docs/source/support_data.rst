Preparing supporting dataset
============================

After :doc:`installation <installation>`, a supporting dataset need to be prepared. This
contains the base and randomized networks populated with pre-calculated protein-protein
semantic similarity (semsim) for the network propagation, as well as various genesets for enrichment analysis.
For details, refer to the :ref:`publication <citation>`.

Pre-made datasets exist for human (ID 9606) and mouse (ID 10090). For human, the current dataset
(**support_data_045**) is the recommended one, for both phosphoproteomics and single-cell analyses.
The legacy **slim** dataset used in the original publication remains available on Zenodo. For mouse,
use **support_data_03**. **Alternatively**, the users can
:ref:`create <create>` customized reference networks (e.g., for other species or networks) using
a `Nextflow pipeline <https://github.com/haoqichen20/phuego_support>`__ provided separately.

.. list-table::
   :header-rows: 1

   * -
     - support_data_045 (human, recommended)
     - support_data_03 (mouse)
     - support_data_slim (human, legacy)
   * - Semantic similarity (**-ss**)
     - gic, resnikbma, consensus
     - gic, resnikbma, consensus
     - gic
   * - Reference network
     - IntAct, 15,179 proteins, 147,733 interactions
     - IntAct and OmniPath, 9,437 proteins, 34,018 interactions
     - IntAct, larger network used in the publication
   * - Layer definitions (**-ld**)
     - phos (pfam_domains.txt), sc (receptor_tf.txt)
     - phos (pfam_domains.txt), sc (receptor_tf.txt)
     - phos (pfam_domains.txt)
   * - Size
     - ~10 GB compressed, ~30 GB decompressed
     - ~3 GB compressed, ~9 GB decompressed
     - ~7 GB compressed, ~15 GB decompressed

.. note::

   The two human datasets use different reference networks, so results obtained with
   support_data_045 are not expected to match results obtained with the slim dataset
   (e.g. those of the original publication).

The input proteins must be UniProt accessions of the same species as the support data. The mouse
dataset provides the GO, KEGG and Reactome gene sets (**-fg** P, F, C, K, R and RT).


.. _download:

Downloading the pre-made dataset
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. container::

    **support_data_045 (human) and support_data_03 (mouse).** Deposited on
    `Zenodo <https://doi.org/10.5281/zenodo.24835194>`__. Download the archive of your species,
    for example with zenodo-get, and decompress it. The archive contains a top-layer folder.
    **Do not modify the folder structure.**

    .. code-block:: bash

        pip install zenodo-get
        cd path/to/desired/folder #change this

        # human
        zenodo_get 10.5281/zenodo.24835194 -g phuego_support_data_045.zip
        unzip phuego_support_data_045.zip

        # mouse
        zenodo_get 10.5281/zenodo.24835194 -g phuego_support_data_03.zip
        unzip phuego_support_data_03.zip

    The folder can be trimmed to save space: only the files of the semantic similarity
    type used (``networks/<semsim>*``, ``<semsim>_sim/``, ``<semsim>_mean_std.txt``) are needed.
    phuEGO checks the folder before running and lists any missing file.

.. container::

    **Legacy slim dataset.** Deposited on `Zenodo <https://zenodo.org/records/10839901>`__.
    We recommend using the zenodo-get packages for downloading.

    .. code-block:: bash

        pip install zenodo-get
        cd path/to/desired/folder #change this
        zenodo_get 10839901
        tar -xzf support_data_slim.tar.gz

    If tar is not available, the following Python code might be used:

    .. code-block:: python

        import tarfile

        target_folder = "path/to/desired/folder" #Change this.

        def decompress_tar_gz(file_path, output_dir):
            with tarfile.open(file_path, "r:gz") as tar:
                tar.extractall(path=output_dir)

        decompress_tar_gz("./support_data_slim.tar.gz", target_folder)


.. _layout:

Folder structure
~~~~~~~~~~~~~~~~

.. code-block::

   support_data/
   ├── networks/
   │   ├── <semsim>.txt            # reference network, normalised semantic similarity weights
   │   ├── <semsim>_raw.txt        # reference network, raw semantic similarity weights
   │   └── <semsim>_random/        # 1000 degree-preserving randomised networks (0.txt ... 999.txt)
   ├── <semsim>_sim/               # one file per protein: similarity to every other protein
   ├── <semsim>_mean_std.txt       # per-protein mean|std of the similarities
   ├── pfam_domains.txt            # layers for -ld phos (tyrosine and ser/thr kinases)
   ├── receptor_tf.txt             # layers for -ld sc (receptors and transcription factors)
   ├── uniprot_to_gene.tab         # UniProt ID to gene name
   ├── intact/                     # gene sets with the network as background (-fb intact)
   └── proteome/                   # gene sets with the proteome as background (-fb proteome)

Per-protein similarity files are named ``<UniProtID>.txt`` (support_data_045 and support_data_03) or
``<UniProtID>_all.txt`` (slim dataset); phuEGO reads both.


.. _provenance:

How the pre-made datasets were built
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

support_data_045 was built with the support data workflow described below. Its reference network
combines IntAct (MI score of at least 0.45) and OmniPath interactions, and its semantic
similarities are computed with `simona <https://bioconductor.org/packages/simona/>`__.
support_data_03 uses a mouse network from IntAct and OmniPath, with the similarities computed in the
same way. See the workflow's README for the details and for how to recreate both datasets.


.. _create:

Creating dataset with customized reference network (Beta)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The `Nextflow pipeline <https://github.com/haoqichen20/phuego_support>`__ builds support data in
the layout phuEGO reads. It can recreate support_data_045 and support_data_03, build a new dataset
from public data,
or use a network or GO annotation of your own, for human or other species. See its README for
usage.

For large networks such as the `IntAct <https://www.ebi.ac.uk/intact/home>`__ used in the publication,
the pipeline would require large memory and multiple cores to be executed. Thus, the pipeline should be
run on a server rather than personal computers.
