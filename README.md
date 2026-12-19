# TBI-HippoAtlas (v2.1.0) — Reproducible Analysis Pipeline, Processed Tables & Offline WebGL Database

[![Zenodo Concept Record](https://img.shields.io/badge/Zenodo-Record%2020508985-blue)](https://zenodo.org/records/20508985)

> Companion repository for the *BMC Genomics* Database article:
> **TBI-HippoAtlas: a single-nucleus transcriptomic and translational biomarker database of the chronic post-traumatic mouse hippocampus**
> Jiangtao Sheng\*, Lihong Zhu, Xueer Liu, Runmin Lin, Kangsheng Li\*, Weiqiang Chen\*
>
> - **Live WebGL Database**: https://sjt503.github.io/TBI-HippoAtlas/ (dedicated portal repository: https://github.com/SJT503/TBI-HippoAtlas)
> - **NCBI GEO Accession**: **GSE333879** (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333879; BioProject `PRJNA1473151`; `GSM9776429` [Sham], `GSM9776430` [CCI_Scr], `GSM9776431` [CCI_TGFbetaR1_KO])
> - **Zenodo Archives**: Concept Record https://zenodo.org/records/20508985 (v2.1.0 release archive: https://zenodo.org/records/25389770; initial v2.0.0 script snapshot: https://zenodo.org/records/24588468)

## Repository Contents (`v2.1.0`)

- `offline_portal/` — HTML, JavaScript and CSS for the WebGL portal. The five JSON bundles are distributed in the separate [v2.1.0 offline portal ZIP](https://github.com/SJT503/TBI_hippocampus_snRNAseq_descriptor/releases/download/v2.1.0/TBI-HippoAtlas_v2.1.0_offline_portal.zip), not in the GitHub or Zenodo source archives.
  - **Offline launch**: Extract the portal ZIP, run `python3 -m http.server 8080 --directory <extracted-portal-directory>`, and open `http://127.0.0.1:8080/`.
- `processed_tables/` — Expanded 24-column per-nucleus and trisynaptic subfield metadata (`per_nucleus_metadata_v2_24col.csv.gz`), excitatory subfield scores (`per_nucleus_subregion.csv.gz`), 32,285-feature lineage detection tables (`gene_by_celltype_detection.csv.gz`), and explicit dual-denominator pseudobulk count matrices:
  - `pseudobulk_by_condition.csv.gz` — Summed across **all 39,465 Cell Ranger v7.1.0 EmptyDrops-called barcodes** (`Sham = 70,912,993`, `CCI_Scr = 65,917,051`, `CCI_TGFbetaR1_KO = 74,108,257`; total `210,938,301` UMIs; matches primary Cell Ranger library matrices in GEO `GSE333879`).
  - `pseudobulk_by_condition_postqc_35047.csv.gz` & `pseudobulk_by_condition_celltype.csv.gz` — Summed strictly across the **35,047 post-QC annotated nuclei** (`Sham = 55,368,074`, `CCI_Scr = 52,715,383`, `CCI_TGFbetaR1_KO = 55,547,437`; total `163,630,894` UMIs; exact gene-by-library parity between the two post-QC files).
- `results_tables/` — Verified primary CSV outputs underpinning Tables S1–S8 (`qc_tables/` and `jtm_v4/`).
- `scripts/` — Whitelisted R and Python pipelines (`00_gates.R`, `01..09`, `14..16`, `29..30`, `40a_pack_web_atlas_data.py`, `49_build_bmc_genomics_v6.py`, `51_recompute_upstream_and_pack_portal_v6.py`). Internal editorial/pre-submission compliance scripts are kept outside the public release.
- `manuscript_sources/` — Canonical *BMC Genomics* manuscript text source (`bmc_genomics_v6_content.py`), `MANUSCRIPT_STATE.json`, and SHA-256-bound `numbers_ledger.csv`.
- `SHA256SUMS.txt` — SHA-256 manifest for this source tree (excluding the manifest itself). The separate offline portal has its own manifest in future packages.

## Release verification

**Existing v2.1.0 downloads.** The original archives are unchanged. The checksum list embedded in the v2.1.0 source archive included Windows line endings and files from the separate offline ZIP. Use the corrected manifests below instead. Use the extracted bytes as downloaded, without opening and resaving files before verification.

- [Source manifest](release_checksums/v2.1.0/source.sha256): Run `sha256sum -c /path/to/source.sha256` from the extracted source root (the folder containing `README.md`). This applies to the GitHub source downloads and [Zenodo version 25389770](https://zenodo.org/records/25389770).
- [Offline portal manifest](release_checksums/v2.1.0/offline-portal.sha256): Run `sha256sum -c /path/to/offline-portal.sha256` from the extracted portal root (the folder containing `index.html` and `data/`).

**Future releases.** Build the source and portal ZIPs from a Git ref and the already-generated portal bundles. Put the contents of each ZIP in a separate directory and run `sha256sum -c SHA256SUMS.txt` inside each. Publish these explicit ZIPs rather than treating GitHub's automatic source download as the offline portal.

```bash
python3 scripts/package_release.py --ref HEAD --portal-data /path/to/portal/data --out dist
```

## Reproducing Upstream Bundles from Public Archives (`geo_cache/`)

To re-run `scripts/51_recompute_upstream_and_pack_portal_v6.py` from raw public archives, download the following external files into `./geo_cache/` (or set `TBI_GEO_CACHE`):
1. **NCBI GEO `GSE333879`** (`GSM9776429`, `GSM9776430`, `GSM9776431` Cell Ranger MEX files renamed to `{Sham,CCI_Scr,CCI_TGFbetaR1_KO}_{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}`).
2. **NCBI GEO `GSE74985`** (`GSE74985_genes.fpkm_tracking.gz`, Hipposeq bulk reference).
3. **Human Protein Atlas v24** (`rna_single_cell_type.tsv` extracted from `https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip` as `hpa_rna_single_cell_type.tsv`).

## Multi-Library Barcode Bijection Note

Each per-sample Cell Ranger `v7.1.0` filtered matrix in GEO (`GSM9776429`, `GSM9776430`, `GSM9776431`) uses `-1` barcode suffixes, whereas integrated 35,047-nucleus metadata uses `-3` (`Sham`), `-1` (`CCI_Scr`), and `-2` (`CCI_TGFbetaR1_KO`). Always join per-nucleus counts by `(library, stripped_barcode)` (implemented in `scripts/40a_pack_web_atlas_data.py`, `scripts/51_recompute_upstream_and_pack_portal_v6.py`, and Module 5 starter templates).

## License

- Analysis & web application code: **MIT License** (`LICENSE`)
- Processed database tables & JSON bundles: **CC0 1.0 Universal**
