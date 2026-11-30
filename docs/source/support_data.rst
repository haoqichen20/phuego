Preparing supporting dataset
============================

After :doc:`installation <installation>`, a supporting dataset need to be prepared. This
contains the base and randomized networks populated with pre-calculated protein-protein
semantic similarity (semsim) for the network propagation, as well as various genesets for enrichment analysis.
For details, refer to the :ref:`publication <citation>`.

Two pre-made human (ID 9606) datasets exist. The current dataset (**support_data_045**) is the
recommended one, for both phosphoproteomics and single-cell analyses. The legacy **slim** dataset
used in the original publication remains available on Zenodo. **Alternatively**, the users can
:ref:`create <create>` customized reference networks (e.g., for other species or networks) using
a `Nextflow pipeline <https://github.com/haoqichen20/phuego_support>`__ provided separately.

.. list-table::
   :header-rows: 1

   * -
     - support_data_045 (recommended)
     - support_data_slim (legacy)
   * - Semantic similarity (**-ss**)
     - gic, resnikbma, consensus
     - gic
   * - Reference network
     - IntAct, 15,179 proteins, 147,733 interactions
     - IntAct, larger network used in the publication
   * - Layer definitions (**-ld**)
     - phos (pfam_domains.txt), sc (receptor_tf.txt)
     - phos (pfam_domains.txt)
   * - Size
     - ~30 GB (zip, not compressed)
     - ~7 GB compressed, ~15 GB decompressed

.. note::

   The two datasets use different reference networks, so results obtained with
   support_data_045 are not expected to match results obtained with the slim dataset
   (e.g. those of the original publication).


.. _download:

Downloading the pre-made dataset
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. container::

    **support_data_045.** Download ``phuego_support_data_045.zip``
    (TODO: add the download link once the dataset is deposited) and decompress it.
    The archive contains a top-layer folder. **Do not modify the folder structure.**

    .. code-block:: bash

        cd path/to/desired/folder #change this
        unzip phuego_support_data_045.zip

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

Per-protein similarity files are named ``<UniProtID>.txt`` (support_data_045) or
``<UniProtID>_all.txt`` (slim dataset); phuEGO reads both.


.. _provenance:

How support_data_045 was built
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The gene sets, layer definitions and ID mapping are the same files as the predefined data of the
`Nextflow pipeline <https://github.com/haoqichen20/phuego_support>`__ (``dataset/predefined_support_data``).
The networks and similarities follow the pipeline's layout and steps (randomised networks,
all-versus-all semantic similarity with the SML toolkit, Laplacian normalisation), with the following
differences from the published pipeline:

- the reference network is a filtered IntAct release (the "045" suffix likely refers to an
  interaction confidence cutoff of 0.45), not the ``dataset/intact.txt`` of the pipeline repository;
- the resnikbma and consensus similarities are not defined in the pipeline's SML configuration,
  which only contains gic;
- the ``<semsim>_mean_std.txt`` files use the ``mean|std`` format read by phuEGO, while the pipeline
  writes ``semsim_mean_std.txt`` as three tab-separated columns.

TODO: complete with the exact IntAct release and filter, the SML configuration of the resnikbma
and consensus similarities, and the conversion of the mean/std files.


.. _create:

Creating dataset with customized reference network (Beta)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The `Nextflow pipeline <https://github.com/haoqichen20/phuego_support>`__ for creating customized
support data is currently being tested.
User that wishes to use this pipeline can contact the authors for further information.

A user-defined network will be required as input. This can be of human or other model species.
The pipeline will then calculate the semantic similarity
for all protein pairs, create randomized network and populate the semantic similarity.
The user can also use different types of semantic similarity metric where they see suitable.
See :ref:`provenance` for the differences between the pipeline output and the format phuEGO reads.

For large networks such as the `IntAct <https://www.ebi.ac.uk/intact/home>`__ used in the publication,
the pipeline would require large memory and multiple cores to be executed. Thus, the pipeline should be
run on a server rather than personal computers.
