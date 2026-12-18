# Software and execution environments

The clean release figure/calculation check used Python **3.12.16**. The earlier count-level validation receipt records Python **3.12.14**. This distinguishes the release check from the original execution; the same Python patch release is not claimed.

| Package | Installed version | Use |
| --- | --- | --- |
| numpy | 2.5.3 | Arrays and numerical calculations |
| pandas | 3.0.6 | Analysis tables |
| scipy | 1.18.1 | Sparse counts and statistics utilities |
| anndata | 0.13.3.post0 | Count/metadata containers |
| scanpy | 1.12.4 | Normalization, PCA, neighbors, UMAP and clustering workflow |
| matplotlib | 3.11.2 | Scientific plots and report figures |
| seaborn | 0.13.2 | Earlier exploratory plots |
| scikit-learn | 1.9.1 | PCA and clustering comparisons |
| igraph | 1.0.0 | Graph clustering implementation |
| leidenalg | 0.12.0 | Supporting Leiden package |
| numba | 0.67.0 | Numerical workflow dependencies |
| h5py | 3.16.0 | HDF5 matrix I/O |
| Pillow | 12.3.0 | Figure schematic image inputs and pixel comparisons |

`requirements-figures.txt` pins the three direct figure dependencies; `requirements.txt` pins direct count-analysis dependencies. These are inspected installed versions, not a claim that a fresh network install was tested. The original broader environment freeze is retained at `archive/environment/original_full_environment.txt`; packages listed there but unused here (including DESeq2/memento wrappers) are not analysis methods in this report.

Optional report authoring requires `python-docx==1.2.0` (`requirements-artifacts.txt`). Its version comes from the earlier authoring recipe; it is not required by the figure or arithmetic check. PDF creation requires a separate renderer. Older slides use an optional authorized Artifact Tool runtime, not the analysis environment. Node `sharp` is only needed to redraw the optional SVG-to-PNG illustration assets; the required PNG inputs are already included.

Public-data recovery uses the system **curl** command in addition to Python. Frozen input hashes detect changed public files. Numeric-library/hardware differences can alter a recomputed UMAP layout, even with a fixed seed; the figure-only route retains the original saved coordinates.

For methods citations, cite Vial et al. for the dataset and reference labels, Wolf et al. (2018), DOI10.1186/s13059-017-1382-0, for Scanpy, and the project code for this workflow. The report should name the tested versions alongside appropriate software references; versions are also machine-readable in `provenance/software_versions.json`.
