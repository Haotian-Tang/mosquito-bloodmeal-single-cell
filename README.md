# Mosquito bloodmeal single-cell project

This CBIO7102 course project asks whether an observed RNA difference between days 2 and 7 after a bloodmeal is associated with the mixture of captured cells, expression differences within annotated types, or both. It reanalyzes public **Aedes aegypti** midgut and abdominal fat-body counts from [Vial et al.](https://doi.org/10.1016/j.xgen.2025.100924), [GEO GSE281673](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281673).

Repository: https://github.com/Haotian-Tang/mosquito-bloodmeal-single-cell

[Final CBIO 7102 report (PDF)](report/CBIO7102_Final_Report.pdf). Reported numerical results are pinned to [analysis commit 3a18048737ed](https://github.com/Haotian-Tang/mosquito-bloodmeal-single-cell/tree/3a18048737eda883744ee03f00a531cf1a06886d).

The current report focuses on **composition versus within-type expression**, with NimB2 and VLG-1 in fat body and Lipase 1 in midgut. The earlier granulocyte-state and gene-association analyses remain supporting exploration. The source paper already described cuticle-associated granulocytes; this project does not claim to discover that population.

There is **one pooled library per tissue and day**. Cells and molecular subsampling draws are not biological replicates. All temporal contrasts are descriptive; the project does not call FDR-significant temporal DEGs or infer causal immune activation.

## Rebuild the five reported figures

Python 3.12 is the tested Python series. From the repository root:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-figures.txt
python reproduce.py --mode check
python reproduce.py --mode figures
```

This route works **without downloading count matrices**. It independently checks the frozen type-level accounting tables, selected molecular-depth draw records and saved UMAP coordinates, then runs `scripts/53_prepare_report_figures.py`. PNG/SVG outputs and a source-hash manifest are written to `results/report_v9/`. It reproduces the figure calculations and rendering from included results; it does not independently repeat raw-count recovery or the upstream count-to-mean computation.

Start with [Reported_Results_Walkthrough.ipynb](Reported_Results_Walkthrough.ipynb). The executed `Final_Project_Walkthrough.ipynb` and `Mosquito_Bloodmeal_walkthrough.ipynb` preserve earlier inspections; running their count-dependent cells requires the full recovery route below.

## Main results and scale

Expression is normalized **per cell** to 10,000 host UMIs (CP10K). The accounting uses linear per-cell means including zero counts. It does not use means of log expression, absolute RNA content, or pooled summed-count CPM. The earlier transcriptome-wide effects use summed-count CPM and have a different scale.

For each shared reference type, both endpoints are reweighted to the midpoint of their observed captured proportions. These are type-specific weights, not equal weights across types. The same-mixture difference is the within-type term W. The remaining difference is the composition term C; **observed change = C + W** exactly on the linear scale. These are descriptive accounting terms.

| Example | Actual D2 → D7 mean CP10K | C | W |
| --- | ---: | ---: | ---: |
| Fat-body NimB2 | 2.478852 → 7.345383 | +3.088295 | +1.778235 |
| Fat-body VLG-1 | 2.017709 → 6.396872 | +0.605977 | +3.773187 |
| Midgut Lipase 1 | 11.381952 → 0.011433 | −0.227124 | −11.143396 |

The fat-body calculation retains **11 original author types** with at least 100 cells on both days: 13,233 day-2 and 13,915 day-7 cells. The full UMAP displays **all 27,726** fat-body cells, with 16 author labels summarized into nine display groups. Those nine groups do not replace the original types in the accounting. Lipase 1 uses **six midgut types**, with 6,876 and 6,497 cells.

Exact 500/1,000-UMI draws are technical sensitivity checks. All 27,148 shared-compartment fat-body cells qualify at both depths. In midgut, only 6,699/1,664 day-2 cells qualify at 500/1,000 UMIs, versus 6,497 day-7 cells at either depth. The Lipase 1 within-type decline persists, but its small composition term changes sign at 1,000 UMIs. Captured proportions are not absolute tissue cell numbers; within-type differences may include library effects and unresolved states.

## Recompute from public integer counts

```bash
python -m pip install -r requirements.txt
python reproduce.py --mode fetch
python reproduce.py --mode analysis --list
python reproduce.py --mode analysis
```

`fetch` requires the system `curl` command. It uses `provenance/input_sources.json` to recover and hash-check public GEO matrices, atlas metadata, source annotation tables and author reference code. It downloads roughly 650 MB of compressed raw-count inputs plus supporting files; it does not download or align FASTQ reads. The matrices include empty droplets. `01_prepare.py` recovers the authors' retained cells by exact barcode identity and retains 19,763 host genes. Expect several GB of RAM/disk use and substantially longer execution than the figure-only route.

`analysis` runs the historical count-recovery/analysis entrypoint (00–26 and checks), then the later 36/41/44 result-preparation stages and 53. It recomputes numerical evidence from counts. It intentionally retains the included **frozen report UMAP CSV and annotation audit** for the report figure so that changing numerical libraries cannot silently put the old day labels on a rotated embedding.

To export a newly recomputed embedding into the report, run `python reproduce.py --mode atlas` **after reviewing** the newly generated `data/processed/fatbody.h5ad` layout. Stages 47/50 export and annotate it. Manual label positions and orientation assertions belong to the saved layout; a different UMAP orientation can require explicit annotation review. Do not remove an assertion and keep an incorrect day heading. UMAP differences do not change the composition identity.

Full count-level recovery was executed during the original project. The clean release was checked with its included downstream data and figure rebuild; the large network recovery/full pipeline was not repeated as a release check. Historical validation receipts are labeled as such under `provenance/historical_validation/`.

## Files and optional authoring

- `scripts/`: analysis stages, figure preparation and validation code. Scientific scripts copied from the completed analysis retain their original calculations and parameters.
- `data/`: compact published annotation/external-context inputs; count matrices are excluded and fetched separately.
- `results/`: compact frozen report evidence, selected original technical draws and the five report figures. Large all-gene result tables regenerate during full analysis.
- `provenance/`: source URLs/hashes, protocols, frozen figure inputs, input-copy traceability and current release checks.
- `docs/FIGURE_PROVENANCE.md`: the exact five-figure dependency chain.
- `docs/SOFTWARE.md`: actual tested software versions and earlier execution environment distinction.
- `archive/artifact_recipes/`: older report/slide/guide source recipes and text inputs, without old exported versions or private presentation templates. See its README for dependencies and restoration instructions.

The current report recipe is `scripts/55_build_cbio7102_report.py`, using `provenance/final_report_v10_content.json`. After setting up the figure environment, install `requirements-artifacts.txt` for `python-docx`; `python reproduce.py --mode report` then builds the current DOCX/HTML in `deliverables/`. The earlier v9 recipe is retained for history. To export a PDF, use LibreOffice (`libreoffice --headless --convert-to pdf --outdir deliverables deliverables/CBIO7102_Final_Report_Dec18.docx`) or Word PDF export; typesetting depends on installed fonts. Old slide recipes require the optional authorized Artifact Tool runtime. Neither Word authoring nor that runtime is an analysis dependency. Newer report revisions can cite this repository without changing the scientific calculations.

See [AI_ASSISTANCE.md](AI_ASSISTANCE.md) for the AI contribution disclosure and [docs/DATA_AND_ATTRIBUTION.md](docs/DATA_AND_ATTRIBUTION.md) for source attribution and licensing distinctions. Cite the original researchers for data and the project author for this analysis; `CITATION.cff` provides project metadata.
