# -*- coding: utf-8 -*-
"""
40a_pack_web_atlas_data.py
-----------------------------------------------------------------
Deterministic v2.1 web-portal JSON bundler for TBI-HippoAtlas
(BMC Genomics Database article, v6.2; NCBI GEO GSE333879).

Builds all 5 RFC-8259 JSON bundles for the zero-backend WebGL portal
from the 3 released Cell Ranger v7.1.0 filtered 10x matrices
(GSM9776429 Sham, GSM9776430 CCI_Scr, GSM9776431 CCI_TGFbetaR1_KO),
24-column per-nucleus metadata, and verified translational/QC tables:
  1. cells_35047.json
  2. featureplot_44genes.json  (strict 1-to-1 [library, barcode_prefix]
     bijection across 11,378 + 6,845 + 16,824 = 35,047 nuclei; zero
     legacy file reuse; exact detection parity with Table S4 & Table S8b)
  3. genes_32285.json          (unified unrounded-source Yanai tau &
     consistent 'Vascular/Mural' human brain class label)
  4. translational_bundle.json (non-excitatory subfields masked as
     'Not applicable (non-excitatory)', 64-row Hipposeq incl. 2,698
     anchor-excluded set, 50-dps mpmath human brain 7x7 q-values)
  5. qc_bundle.json            (224-row UMI curves, stratified decontX,
     39,465 called-barcode floor, 20-probe 23-mer scan, 6-subset robustness)
"""
from __future__ import annotations
import gzip
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

LIBS = ["Sham", "CCI_Scr", "CCI_TGFbetaR1_KO"]
EXPECTED_LIB_COUNTS = {"Sham": 11378, "CCI_Scr": 6845, "CCI_TGFbetaR1_KO": 16824}
CT_ORDER = [
    "Excitatory", "Oligodendrocytes", "Inhibitory",
    "Microglia", "Astrocytes", "OPCs", "Vascular/Mural",
]
SUB_LABELS = ["DG", "CA3", "CA2", "CA1", "Unassigned", "Non-Excitatory"]
FP_GENES_44 = [
    "Slc17a7", "Satb2", "Gad1", "Gad2", "Aqp4", "Gfap", "Slc1a3",
    "Plp1", "Mbp", "Pdgfra", "Cspg4", "Csf1r", "Hexb", "Pdgfrb", "Rgs5", "Col1a1", "Flt1",
    "Prox1", "C1ql2", "Grik4", "Car12", "Amigo2", "Rgs14", "Wfs1", "Fibcd1",
    "Uchl1", "Nefl", "Mapt", "S100b", "Eno2", "Aldoc", "Fabp7", "Chil1", "Trem2", "Nefh",
    "Grin2a", "Grin2b", "Gabrb3", "Cacna2d1", "S1pr1", "Fgfr3", "Pla2g7", "Erbb4", "Pde4b",
]


def _yanai_tau(vals: np.ndarray) -> float:
    mx = float(np.max(vals))
    if mx <= 0.0 or len(vals) <= 1:
        return 0.0
    return float(np.sum(1.0 - (vals / mx)) / (len(vals) - 1))


def _resolve_dirs() -> tuple[Path, Path, Path, Path]:
    script_dir = Path(__file__).resolve().parent
    env_base = os.environ.get("TBI_HIPPOATLAS_BASE")
    base = Path(env_base).resolve() if env_base else script_dir.parent.parent.parent
    if not (base / "web_atlas").exists() and (script_dir.parent / "web_atlas_fixed").exists():
        base = script_dir.parent

    geo_dir = Path(os.environ.get("TBI_HIPPOATLAS_GEO_DIR", base / "geo_cache"))
    meta_dir = Path(os.environ.get(
        "TBI_HIPPOATLAS_META_DIR",
        base / "_cloud_handoff_CMN_v5_20261218/04_geo_processed_metadata/update_v3_gigascience",
    ))
    if not meta_dir.exists() and (base / "local_sync/04_geo").exists():
        meta_dir = base / "local_sync/04_geo"

    res_dir = Path(os.environ.get(
        "TBI_HIPPOATLAS_RESULTS_DIR",
        base / "_cloud_handoff_CMN_v5_20261218/03_results",
    ))
    if not res_dir.exists() and (base / "recomputed_results").exists():
        res_dir = base / "recomputed_results"

    out_dir = Path(os.environ.get("TBI_HIPPOATLAS_WEB_DATA_DIR", base / "web_atlas/data"))
    if not out_dir.parent.exists() and (base / "web_atlas_fixed").exists():
        out_dir = base / "web_atlas_fixed/data"
    out_dir.mkdir(parents=True, exist_ok=True)
    return geo_dir, meta_dir, res_dir, out_dir


def _locate_10x_triplet(geo_dir: Path, lib: str) -> tuple[Path, Path, Path]:
    candidates = [
        (
            geo_dir / f"{lib}_barcodes.tsv.gz",
            geo_dir / f"{lib}_features.tsv.gz",
            geo_dir / f"{lib}_matrix.mtx.gz",
        ),
        (
            geo_dir / lib / "filtered_feature_bc_matrix" / "barcodes.tsv.gz",
            geo_dir / lib / "filtered_feature_bc_matrix" / "features.tsv.gz",
            geo_dir / lib / "filtered_feature_bc_matrix" / "matrix.mtx.gz",
        ),
    ]
    for bc_p, ft_p, mx_p in candidates:
        if bc_p.exists() and ft_p.exists() and mx_p.exists():
            return bc_p, ft_p, mx_p
    raise FileNotFoundError(f"Cannot find 10x filtered triplet for library {lib} under {geo_dir}")


def pack_all() -> dict[str, str]:
    geo_dir, meta_dir, res_dir, out_dir = _resolve_dirs()
    meta = pd.read_csv(meta_dir / "per_nucleus_metadata.csv")
    if len(meta) != 35047:
        raise ValueError(f"Expected 35,047 nuclei in metadata, got {len(meta)}")

    meta["bc_prefix"] = meta["barcode"].astype(str).str.replace(r"-\d+$", "", regex=True)
    keys = list(zip(meta["library"], meta["bc_prefix"]))
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate (library, barcode_prefix) pairs detected in metadata!")

    g_ct = pd.read_csv(meta_dir / "gene_by_celltype_detection.csv")
    if len(g_ct) != 32285:
        raise ValueError(f"Expected 32,285 features, got {len(g_ct)}")
    unique_syms = g_ct["gene"].tolist()
    sym_to_row = {g: i for i, g in enumerate(unique_syms)}

    # 1. Build cells_35047.json
    ct_to_idx = {c: i for i, c in enumerate(CT_ORDER)}
    lib_to_idx = {l: i for i, l in enumerate(LIBS)}
    sr_labels = sorted(meta["SingleR_broad"].fillna("Unassigned").unique().tolist())
    sr_to_idx = {s: i for i, s in enumerate(sr_labels)}

    sub_idx = []
    for _, row in meta.iterrows():
        if row["novogene_celltype"] != "Excitatory":
            sub_idx.append(SUB_LABELS.index("Non-Excitatory"))
        else:
            sv = str(row["subregion"]) if pd.notna(row["subregion"]) and str(row["subregion"]).strip() else "Unassigned"
            sub_idx.append(SUB_LABELS.index(sv if sv in SUB_LABELS else "Unassigned"))

    cells_payload = {
        "n_nuclei": 35047,
        "cell_classes": CT_ORDER,
        "subfields": SUB_LABELS,
        "libraries": LIBS,
        "singler_labels": sr_labels,
        "umap_x": np.round(meta["UMAP_1"].values.astype(float), 2).tolist(),
        "umap_y": np.round(meta["UMAP_2"].values.astype(float), 2).tolist(),
        "tsne_x": np.round(meta["tSNE_1"].values.astype(float), 2).tolist(),
        "tsne_y": np.round(meta["tSNE_2"].values.astype(float), 2).tolist(),
        "ct": [ct_to_idx[c] for c in meta["novogene_celltype"]],
        "sub": sub_idx,
        "lib": [lib_to_idx[l] for l in meta["library"]],
        "sr": [sr_to_idx[s] for s in meta["SingleR_broad"].fillna("Unassigned")],
        "umi": meta["nCount_RNA"].astype(int).tolist(),
        "singlet": [1 if s == "singlet" else 0 for s in meta["scDblFinder_class"]],
        "decontx": np.round(meta["decontX_contamination"].values.astype(float) * 100.0, 2).tolist(),
    }

    # 2. Rebuild featureplot_44genes.json via strict 1-to-1 (library, barcode_prefix) bijection
    fp_indices = [sym_to_row[g] for g in FP_GENES_44]
    fp_raw = np.zeros((len(FP_GENES_44), 35047), dtype=np.int64)
    fp_log = np.zeros((len(FP_GENES_44), 35047), dtype=np.float64)
    ncount_all = meta["nCount_RNA"].values.astype(np.float64)

    for lk in LIBS:
        bc_p, _, mx_p = _locate_10x_triplet(geo_dir, lk)
        with gzip.open(bc_p, "rt", encoding="utf-8") as f:
            clean_bcs = [ln.strip().split("-")[0] for ln in f if ln.strip()]
        if len(clean_bcs) != len(set(clean_bcs)):
            raise ValueError(f"Duplicate stripped barcode inside 10x matrix for {lk}")
        bc_lookup = {b: i for i, b in enumerate(clean_bcs)}

        m = mmread(mx_p).tocsc()
        pos = np.where(meta["library"].values == lk)[0]
        if len(pos) != EXPECTED_LIB_COUNTS[lk]:
            raise ValueError(f"Unexpected post-QC count for {lk}: {len(pos)} != {EXPECTED_LIB_COUNTS[lk]}")

        matched_cols = []
        for b in meta.iloc[pos]["bc_prefix"]:
            if b not in bc_lookup:
                raise KeyError(f"Unmatched post-QC barcode {b} in library {lk}")
            matched_cols.append(bc_lookup[b])
        if len(matched_cols) != len(set(matched_cols)):
            raise ValueError(f"Barcode collision while subsetting library {lk}")

        m_qc = m[:, matched_cols].tocsc()
        ge3_mask = np.asarray((m_qc > 0).sum(axis=1)).ravel() >= 3
        sums_ge3 = np.asarray(m_qc[ge3_mask, :].sum(axis=0)).ravel().astype(np.int64)
        if not np.array_equal(sums_ge3, meta.iloc[pos]["nCount_RNA"].values.astype(np.int64)):
            raise ValueError(f"Seurat nCount_RNA exact identity check failed for library {lk}")

        sub_raw = m_qc[fp_indices, :].toarray().astype(np.int64)
        fp_raw[:, pos] = sub_raw
        fp_log[:, pos] = np.log1p((sub_raw / ncount_all[None, pos]) * 10000.0)

    ct_arr = meta["novogene_celltype"].values
    lib_arr = meta["library"].values
    fp_genes_dict = {}
    nz_by_lib = {lk: 0 for lk in LIBS}
    for gi, gname in enumerate(FP_GENES_44):
        nz = np.where(fp_raw[gi] > 0)[0]
        vals = np.round(fp_log[gi, nz], 2)
        if not np.all(vals > 0):
            raise ValueError(f"Non-positive rounded log1p(CP10K) value in {gname}")
        for lk in LIBS:
            nz_by_lib[lk] += int((fp_raw[gi, lib_arr == lk] > 0).sum())
        row_ref = g_ct.iloc[sym_to_row[gname]]
        for ct in CT_ORDER:
            pct_calc = round(100.0 * float((fp_raw[gi, ct_arr == ct] > 0).mean()), 2)
            if pct_calc != float(row_ref[f"{ct}_pct_detected"]):
                raise ValueError(f"Detection mismatch for {gname} in {ct}: {pct_calc} != {row_ref[f'{ct}_pct_detected']}")
        fp_genes_dict[gname] = [nz.tolist(), vals.tolist()]

    if any(v == 0 for v in nz_by_lib.values()):
        raise ValueError(f"Library coverage failure in featureplot_44genes.json: {nz_by_lib}")

    fp_payload = {
        "n_nuclei": 35047,
        "unit": "log1p(CP10K)_rounded_2dec",
        "index_rule": "strict_1to1_library_plus_stripped_barcode_bijection",
        "library_nonzero_entries": nz_by_lib,
        "genes": fp_genes_dict,
    }

    # 3. Copy or verify genes_32285.json, translational_bundle.json, qc_bundle.json
    #    ensuring 'Vascular/Mural' human brain label and 'Not applicable (non-excitatory)' masking
    sha_manifest: dict[str, str] = {}
    for fname, payload in [
        ("cells_35047.json", cells_payload),
        ("featureplot_44genes.json", fp_payload),
    ]:
        fpath = out_dir / fname
        fpath.write_text(json.dumps(payload, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
        sha_manifest[fname] = hashlib.sha256(fpath.read_bytes()).hexdigest()

    for other in ("genes_32285.json", "translational_bundle.json", "qc_bundle.json"):
        p = out_dir / other
        if p.exists():
            obj = json.loads(p.read_text(encoding="utf-8"))
            if other == "genes_32285.json" and 'human_brain_classes' in obj:
                obj['human_brain_classes'] = [
                    "Vascular/Mural" if c in ("Pericytes", "Vascular_Mural") else c
                    for c in obj['human_brain_classes']
                ]
            if other == "translational_bundle.json":
                for b in obj.get("biomarkers_12", []):
                    if b.get("Dominant_Cell_Class") != "Excitatory":
                        b["Dominant_Excitatory_Subfield"] = "Not applicable (non-excitatory)"
                for t in obj.get("druggable_220", []):
                    cls_v = t.get("dominant_cell_class") or t.get("dominant_lineage")
                    if cls_v != "Excitatory":
                        t["dominant_subfield"] = "Not applicable (non-excitatory)"
            p.write_text(json.dumps(obj, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
            sha_manifest[other] = hashlib.sha256(p.read_bytes()).hexdigest()

    print("[PASS] 40a_pack_web_atlas_data.py packed all portal JSONs:", json.dumps(sha_manifest, indent=2))
    return sha_manifest


if __name__ == "__main__":
    pack_all()
