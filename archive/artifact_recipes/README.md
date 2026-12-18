# Historical artifact source recipes

These are the actual earlier report, slide, guide and export recipes used while developing this project. Their names record the original sequence. Old exported DOCX/PDF/PPTX versions and the private design-template PPTX/background are omitted to keep the scientific release focused.

The original recipes assume `scripts/` immediately below the project root. They are archived unchanged here for provenance, not executable in place. To adapt one, restore it to the root `scripts/` location and review its named inputs and output filename first. Related historical text inputs are under this archive's `provenance/`; restoring them is also required where referenced. Some historical design assets/templates are intentionally absent.

- Python report recipes use optional `python-docx`; standalone guides mainly use the standard library.
- Node slide recipes use `@oai/artifact-tool` from an authorized artifact runtime, with `PRESENTATION_SKILL_DIR`, `ARTIFACT_PYTHON` and `RUNTIME_NODE_MODULES` supplied by that runtime. They are not general npm-only analysis dependencies.
- The archived browser check assumes an optional local browser environment.
- The historical package/inventory tools describe earlier distributions, not the public release's exact inventory.

For the current five report figures use `scripts/53_prepare_report_figures.py`. The working v9 DOCX/HTML recipe is retained at `scripts/54_build_final_report_v9.py` and uses ordinary `python-docx`, without the private template or Artifact Tool. PDF generation is a separate rendering step.
