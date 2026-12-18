# TBI-HippoAtlas (v2.1 · GSE333879)

**Live Interactive Portal:** https://sjt503.github.io/TBI-HippoAtlas/

**TBI-HippoAtlas** is an open, zero-backend interactive single-nucleus transcriptomic and human-translational reference database of the adult mouse ipsilateral hippocampus during the chronic phase (30 days post-injury) after controlled cortical impact (CCI) traumatic brain injury.

## Key Highlights
- **35,047 quality-controlled hippocampal nuclei** across 7 major lineages (`Excitatory`, `Oligodendrocytes`, `Inhibitory`, `Microglia`, `Astrocytes`, `OPCs`, and `Vascular/Mural`), comprising **65.3% neuronal nuclei** (`18,131` excitatory `DG`, `CA3`, `CA2`, `CA1`, and unassigned nuclei; `4,739` inhibitory interneurons).
- **Complete 32,285-feature lookup** (`27,371` detected features with `any(pct_detected > 0)`; `24,514` features in the per-library post-QC `min.cells >= 3` union; `16,458` 1:1 ortholog rows mapping to `16,428` unique human HGNC symbols) validated against **Hipposeq** (`GSE74985`) and **Human Protein Atlas v24** adult human brain single-cell profiles (`13,415` mapped features across `13,399` unique human symbols).
- **Translational Biomarker & Druggable Genome Browser** profiling parenchymal nuclear transcriptional origins across 12 evidence-graded clinical (Tier A) and exploratory (Tier B) TBI biomarkers and **220** high-specificity hippocampal lineage markers annotated against **Open Targets Platform v26.09**.
- **snRNA-seq QC & Viral-CRISPR Capture Workbench** providing continuous `500–3,000 UMI` lineage-retention curves, stratified `decontX` ambient-RNA profiles, and `516,564,586`-read `3'` viral-CRISPR capture sensitivity bounds.

## Data Release & Integrity Notice (v2.1.1)
- **`data/featureplot_44genes.json` Multi-Library Barcode Bijection Update:** Rebuilt from the three public GEO filtered 10x matrices (`GSM9776429` Sham, `GSM9776430` CCI_Scr, `GSM9776431` CCI_TGFbetaR1_KO) using strict 1-to-1 `(library, barcode_prefix)` matching across all `35,047` nuclei (`89,379` Sham + `60,725` CCI_Scr + `117,122` CCI_TGFbetaR1_KO = `267,226` non-zero single-nucleus entries across 44 curated genes), correcting a v2.0 barcode-suffix collision that previously zeroed out Sham and CCI_TGFbetaR1_KO overlays in Module 1 FeaturePlot.
- **`data/genes_32285.json` & `data/translational_bundle.json`:** Standardized human brain composite vascular class label to `Vascular/Mural` (`0.5 * [pericytes + vascular endothelial cells]`), unified unrounded Yanai `tau` rounding, and masked non-excitatory subfield assignments as `Not applicable (non-excitatory)`.

## Offline Local Execution
```bash
python -m http.server 8765
# Open http://localhost:8765 in any modern WebGL-enabled browser
```

## Repositories & Permanent Archives
- **NCBI GEO (Raw FASTQs, 10x MEX/HDF5 Matrices & 18-Column Metadata):** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333879 (`PRJNA1473151`; `GSM9776429–GSM9776431`; `SRX33691010–SRX33691012`)
- **Interactive Portal Repository:** https://github.com/SJT503/TBI-HippoAtlas
- **Analysis Pipeline Repository:** https://github.com/SJT503/TBI_hippocampus_snRNAseq_descriptor
- **Zenodo Archival Record (Direct Record URL):** https://zenodo.org/records/20508985
- **License:** Code MIT; Data & JSON bundles CC0 1.0 Universal. Drug & tractability annotations derived from Open Targets Platform v26.09 (CC0); adult human brain single-cell nCPM derived from Human Protein Atlas v24.
