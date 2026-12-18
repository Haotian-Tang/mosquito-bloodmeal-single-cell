# Scope of reproducibility

The release supports three different operations:

1. **Independent downstream arithmetic check:** recompute observed and standardized means, C/W contributions, shared-type proportions, selected-draw invariants and saved-coordinate counts using included CSV/JSON files. This needs only the Python standard library.
2. **Figure rebuild:** run the original stage 53 with pinned NumPy/Matplotlib/Pillow. It renders all five report figures from frozen source values and coordinates, with source hashes and assertions. Rendering is checked separately from numeric agreement.
3. **Count-level recomputation:** fetch public raw integer matrices/metadata and run the preserved original analysis scripts. This regenerates count-derived estimates and supporting explorations. The original project executed this path; the clean release's validation does not claim a new end-to-end network recovery run.

`provenance/historical_validation/` contains earlier checks of source/count identity, normalization, means and technical sensitivities. They are historical evidence, not the current release's fresh test result. The current result is `provenance/release_validation.json`; additional figure-rebuild evidence is recorded after execution.

The two historical notebooks are preserved with cached inspection outputs. Their count-dependent cells require downloaded/rebuilt matrices and complete analysis outputs. `Reported_Results_Walkthrough.ipynb` is the short current-report inspection route.

No statistical check here creates independent biological replication. The design has one pool per tissue-day. Cell fractions and relative RNA are captured-sample measurements, and the same-reference-type comparison does not follow the same cells over time.
