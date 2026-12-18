# Source data and attribution

The experimental data are from Vial et al., *Cell Genomics* (2025), DOI [10.1016/j.xgen.2025.100924](https://doi.org/10.1016/j.xgen.2025.100924), [GEO GSE281673](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673), and the [Aedes Cell Atlas](https://aedes-cell-atlas.pasteur.cloud/). Source annotations, whitelist cells, published gene sets and supplemental product descriptions are inherited research outputs.

`provenance/input_sources.json` records exact URLs, sizes and source hashes. The downloader verifies these rather than silently accepting a changed atlas. Original author R files are fetched from their recorded public URLs for audit/recovery and are not redistributed in this release. No independent license for those R files was established.

The Vial article is distributed under **CC BY-NC 4.0**, as stated in its [PMC record](https://pmc.ncbi.nlm.nih.gov/articles/PMC12366660/). Preserve the original attribution and applicable terms for article/supplement-derived material. The independent early bulk-gut context comes from Hixson et al., *eLife* e76132, DOI [10.7554/eLife.76132](https://doi.org/10.7554/eLife.76132); its source XML states **CC BY 4.0**. Its 24–48-hour bulk-gut context is not a day-7 replication of this single-cell comparison.

Public GEO access does not transfer original data ownership to this project. [NCBI's data-use policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) and the original submitter/source terms remain relevant. The repository does not relicense all third-party data, annotations or derived source tables under MIT/CC0, and does not claim these are newly collected data.

Project-written Python/SVG sources and derived numerical analyses are identified in `provenance/release_source_files.json`. A separate project code license may be added by its author; none is inferred for the original researchers' material. Local count matrices, personal templates, credentials, temporary renderer files and previous slide/report exports are excluded.
