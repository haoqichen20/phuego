# phuEGO Version History

## [2.0.0] - 2026-12-11

Merges the phuego2 release (single-cell support and optimal KDE cutoff search) into the
phuego package, together with fixes made in the nf-cell2organoid pipeline and new bug fixes.

### Added

    - Optimal KDE cutoff search (kde_optimization.py), the new default (-k optimal). The selected
      cutoff is written to optimization_results.txt and results to KDE_optimal folders.
    - -k accepts comma-separated values and ranges, e.g. "optimal,0.75,0.82-0.95".
    - -fg accepts comma-separated gene set codes, e.g. "P,RT,K", and the new codes KDi (KEGG disease),
      KDr (KEGG drug) and Dc (DisGeNET curated).
    - Support for the support_data_045 dataset: per-protein similarity files named <UniProtID>.txt
      (as well as <UniProtID>_all.txt), and the gic, resnikbma and consensus similarities.
    - Pre-made support data for mouse (support_data_03), with the gic, resnikbma and consensus similarities.
    - -ld sc (receptor/transcription factor layers from receptor_tf.txt) is documented in the CLI help.
    - The support folder is checked before running, listing any missing file and the available
      similarity types.
    - The result folder is created if it does not exist.
    - CITATION.cff, and the citation updated to the published article
      (Molecular & Cellular Proteomics, 2024, doi:10.1016/j.mcpro.2024.100771).
    - Test suite (pytest) with a synthetic support dataset, optional tests against a real dataset
      (PHUEGO_SUPPORT_DIR) and a GitHub Actions workflow.

### Changed (breaking)

    - The input file option is -i/--input_file (was -tpath/--test_path); the Python argument is input_file.
    - Default kde_cutoff is "optimal" (was 0.85).
    - Fixed kde_cutoff values must be within [0.5, 0.95], as documented.

### Fixed

    - The per-cutoff signature enrichment (KDE_<cutoff>/fisher/) was not computed in phuego2 2.0.1.
    - -ld one required an empty.txt file in the support folder, which support_data_045 does not have.
    - -ipath: the removal list of the decreased direction overwrote the one of the increased
      direction, nodes were deleted twice from the same graph (removing the wrong nodes), and the
      reference network used by later steps was modified.
    - Module files are processed in module order instead of filesystem order, and set-derived node
      lists are sorted, so results are identical across machines and Python hash seeds
      (from nf-cell2organoid).
    - np.in1d, removed in NumPy 2.4, is replaced by np.isin.
    - Unknown -ld values and -ld custom without -ldpath now fail with a clear message.
    - Damping factors outside (0, 1) are rejected; values outside [0.5, 0.95] give a warning.
    - Sig cluster files are closed after writing, and optimization_results.txt is rewritten (not
      appended to) when a result folder is reused.
    - phuEGO stops with a clear message when none of the input proteins is in the network (e.g. a
      mouse protein list with human support data), and reports how many of them mapped (#5).
    - An empty supernode network is written without igraph's NCOL RuntimeWarning (#4).

### Deprecated

    - -tpath/--test_path, and the Python list syntax for -k ("[0.85]") and -fg ("['K']"). They still
      work and print a warning.

## [1.2.0] - 2024-03-18

### Added

    - --semsim/-ss option to choose the semantic similarity type of the support dataset.

### Updated

    - Documentation: support dataset hosted on Zenodo (slim version, gic only).

## [1.1.0] - 2023-10-26

### Updated

    - CLI.py
    - __init__.py
    - utils_CLI.py
    - README.md
        Retire the data_prep() and associated functions for supporting dataset download. Recommend using zenodo-get package instead.

    - generate_net.py
        Enhance network output for module_net by adding two composite attributes for the node, annotating the modules for CytoScape visualization.

    - utils.py
        Update convert_result() function to fix the kde mapping bug.

## [1.0.1] - 2023-08-08

### Added

    - CHANGELOG.md

### Updated

    - README.md

## [1.0.0](https://github.com/haoqichen20/phuego/releases/tag/v1.0.0) - 2023-08-07

### Added

    - Initial release.
