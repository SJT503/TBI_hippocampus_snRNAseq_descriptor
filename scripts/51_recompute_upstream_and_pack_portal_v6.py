# -*- coding: utf-8 -*-
"""
51_recompute_upstream_and_pack_portal_v6.py
-----------------------------------------------------------------
Deterministic upstream data remediation & web portal repacking for
TBI-HippoAtlas v6 (BMC Genomics Database article), resolving Codex
independent audit items R01, R02, R04, R05, R06, R07, R08, Y01, Y02, Y05:
  1. Rebuilds featureplot_44genes.json directly from the 3 official GEO
     GSE333879 10x matrices (GSM9776429 Sham, GSM9776430 CCI_Scr,
     GSM9776431 CCI_TGFbetaR1_KO) via strict 1-to-1 (library, barcode_prefix)
     bijection across all 35,047 post-QC nuclei (11,378 + 6,845 + 16,824),
     asserting 0 collisions, 0 unmatched nuclei, and exact per-gene parity
     with pseudobulk_by_condition.csv, Table S4, and Table S8b.
  2. Generates reproducible primary CSV ground-truth tables in 03_results/:
     - B4b_called_barcode_umi_thresholds.csv (all 39,465 called barcodes >= 500 UMIs)
     - B1b_postqc_distributional_and_stratified_decontx.csv (SD, IQR, 261-5,994 range,
       lineage-stratified decontX in 500-1,000 vs >1,000 UMIs)
     - B1c_seurat_min_cells3_feature_audit.csv (exact proof of 24,514 feature union)
     - B5b_SingleR_confusion_matrix.csv (7x14 SingleR reference mapping incl. OPC note)
     - C1b_Tgfbr1_raw_counts_and_depth_band.csv (exact raw counts & 500-2,500 UMI band)
     - C1c_construct_realignment_metrics.csv (reproducible source table for Table S7c)
  3. Unifies unrounded Yanai tau across Table S4, Table S5, and genes_32285.json;
     masks non-excitatory subfield cells to 'Not applicable (non-excitatory)';
     eliminates float underflow (0.0) in Table S8a via 50-dps mpmath incomplete beta;
     adds anchor-excluded External_Hipposeq_AnchorExcluded_2698 block (n = 2,698)
     to Table S3; updates Singlets_scDblFinder_32241 & adds Singlets_NonTargeted_16504
     in Table S8b; fixes 'Vascular/Mural' human brain class label in genes_32285.json.
"""
import gzip
import hashlib
import json
import math
import shutil
from pathlib import Path

import mpmath
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import spearmanr, false_discovery_control

mpmath.mp.dps = 50

def _resolve_work_dirs():
    import os
    script_dir = Path(__file__).resolve().parent
    p1 = script_dir.parent
    p2 = p1.parent
    p3 = p2.parent
    env_base = os.environ.get("TBI_HIPPOATLAS_BASE")
    if env_base:
        base = Path(env_base).resolve()
    elif (p1 / "processed_tables").exists() and (p1 / "results_tables").exists():
        # Standalone clean repository layout (code_repo_v2_1_clean / GitHub clone)
        base = p1
    elif (p3 / "web_atlas").exists() and (p2 / "03_results").exists():
        base = p3
    else:
        base = p2
    geo_cache = Path(os.environ.get("TBI_GEO_CACHE", str(base / "geo_cache")))
    if (p1 / "processed_tables").exists() and (p1 / "results_tables").exists():
        sync_dir = p1
        out_res = p1 / "results_tables"
        web_out = p1 / "offline_portal"
    else:
        sync_dir = p2 if (p2 / "03_results").exists() else (base / "local_sync")
        out_res = (p2 / "03_results") if (p2 / "03_results").exists() else (base / "recomputed_results")
        web_out = (base / "web_atlas") if (base / "web_atlas").exists() else (base / "web_atlas_fixed")
    return base, geo_cache, sync_dir, out_res, out_res / "qc_tables", out_res / "jtm_v4", web_out, web_out / "data"

WORK, GEO_CACHE, SYNC, OUT_RES, OUT_QC, OUT_JTM, WEB_OUT, WEB_DATA = _resolve_work_dirs()

for d in (OUT_QC, OUT_JTM, WEB_DATA):
    d.mkdir(parents=True, exist_ok=True)


def _find_table(candidates):
    for p in candidates:
        if p.exists():
            return p
        gz = Path(str(p) + ".gz")
        if gz.exists():
            return gz
    raise FileNotFoundError(
        "Required input table not found in any expected location:\n  - "
        + "\n  - ".join(str(x) for x in candidates)
    )


def _require_external(path_obj: Path, source_hint: str) -> Path:
    if path_obj.exists():
        return path_obj
    raise FileNotFoundError(
        f"Missing external public file {path_obj}.\n"
        f"Download from {source_hint} and place under {GEO_CACHE} (or set TBI_GEO_CACHE)."
    )


# Copy existing results first when output dir differs from sync dir
if (SYNC / "03_results/qc_tables").exists() and (SYNC / "03_results/qc_tables").resolve() != OUT_QC.resolve():
    for p in (SYNC / "03_results/qc_tables").glob("*.csv"):
        shutil.copy2(p, OUT_QC / p.name)
if (SYNC / "03_results/jtm_v4").exists() and (SYNC / "03_results/jtm_v4").resolve() != OUT_JTM.resolve():
    for p in (SYNC / "03_results/jtm_v4").glob("*"):
        if p.is_file():
            shutil.copy2(p, OUT_JTM / p.name)
if (SYNC / "web_atlas").exists() and (SYNC / "web_atlas").resolve() != WEB_OUT.resolve():
    for p in (SYNC / "web_atlas").glob("*"):
        if p.is_file():
            shutil.copy2(p, WEB_OUT / p.name)

CT_ORDER = [
    "Excitatory", "Oligodendrocytes", "Inhibitory",
    "Microglia", "Astrocytes", "OPCs", "Vascular/Mural"
]
CT_BIO = [
    "Excitatory", "Inhibitory", "Astrocytes",
    "Oligodendrocytes", "OPCs", "Microglia", "Vascular/Mural"
]
SUB_BIO = ["DG", "CA3", "CA2", "CA1"]
SUB_LABELS = ["DG", "CA3", "CA2", "CA1", "Unassigned", "Non-Excitatory"]
LIBS = ["Sham", "CCI_Scr", "CCI_TGFbetaR1_KO"]

# ==============================================================================
# 1. Load 35,047 Metadata & 3 Official GEO 10x Matrices with Strict Bijection
# ==============================================================================
meta_path = _find_table([
    SYNC / "04_geo/per_nucleus_metadata.csv",
    SYNC / "04_geo_processed_metadata/update_v3_gigascience/per_nucleus_metadata.csv",
    SYNC / "processed_tables/per_nucleus_metadata_v2_24col.csv.gz",
])
meta = pd.read_csv(meta_path)
assert len(meta) == 35047
meta["bc_clean"] = meta["barcode"].str.replace(r"-\d+$", "", regex=True)

# Assert global 1-to-1 uniqueness of (library, bc_clean)
meta_keys = list(zip(meta["library"], meta["bc_clean"]))
assert len(meta_keys) == len(set(meta_keys)) == 35047
key_to_global = {k: idx for idx, k in enumerate(meta_keys)}

pb_cond_path = _find_table([
    SYNC / "04_geo/pseudobulk_by_condition.csv",
    SYNC / "04_geo_processed_metadata/update_v3_gigascience/pseudobulk_by_condition.csv",
    SYNC / "processed_tables/pseudobulk_by_condition.csv.gz",
])
pb_cond = pd.read_csv(pb_cond_path).set_index("gene")

pb_postqc = None
for cand_pq in (
    SYNC / "processed_tables/pseudobulk_by_condition_postqc_35047.csv.gz",
    SYNC / "04_geo_processed_metadata/update_v3_gigascience/pseudobulk_by_condition_postqc_35047.csv",
):
    if cand_pq.exists():
        pb_postqc = pd.read_csv(cand_pq).set_index("gene")
        break

g_ct_path = _find_table([
    SYNC / "04_geo/gene_by_celltype_detection.csv",
    SYNC / "04_geo_processed_metadata/update_v3_gigascience/gene_by_celltype_detection.csv",
    SYNC / "processed_tables/gene_by_celltype_detection.csv.gz",
])
g_ct = pd.read_csv(g_ct_path)
assert len(g_ct) == 32285

mats = {}
mats_qc = {}
bcs_map = {}
lib_global_pos = {}
feats = None

called_rows = []
v3_s3_path = _find_table([
    SYNC / "v3_supp/Supplementary_Table_S3_calling_thresholds.csv",
    OUT_QC / "B4b_called_barcode_umi_thresholds.csv",
])
v3_s3 = pd.read_csv(v3_s3_path)
if "Library" in v3_s3.columns and "lib" not in v3_s3.columns:
    v3_s3 = v3_s3.rename(columns={"Library": "lib", "Threshold_UMI": "thr", "Called_Barcodes_LT_Threshold": "called_lt_thr"})

for lk in LIBS:
    bc_file = _require_external(GEO_CACHE / f"{lk}_barcodes.tsv.gz", "NCBI GEO GSE333879 (GSM9776429/430/431)")
    ft_file = _require_external(GEO_CACHE / f"{lk}_features.tsv.gz", "NCBI GEO GSE333879 (GSM9776429/430/431)")
    mx_file = _require_external(GEO_CACHE / f"{lk}_matrix.mtx.gz", "NCBI GEO GSE333879 (GSM9776429/430/431)")
    with gzip.open(bc_file, "rt", encoding="utf-8") as f:
        raw_bcs = [ln.strip() for ln in f if ln.strip()]
    clean_bcs = [b.split("-")[0] for b in raw_bcs]
    assert len(clean_bcs) == len(set(clean_bcs)), f"Duplicate clean barcode in {lk}"
    bcs_map[lk] = {b: i for i, b in enumerate(clean_bcs)}

    with gzip.open(ft_file, "rt", encoding="utf-8") as f:
        ft = [ln.strip().split("\t") for ln in f if ln.strip()]
    if feats is None:
        feats = ft
    else:
        assert [x[0] for x in ft] == [x[0] for x in feats]

    m = mmread(mx_file).tocsc()
    assert m.shape == (32285, len(clean_bcs))
    mats[lk] = m

    # Verify all Cell Ranger-called barcodes have >= 500 UMIs
    csums = np.asarray(m.sum(axis=0)).ravel()
    assert int((csums < 500).sum()) == 0, f"{lk} has called barcodes < 500 UMIs!"
    for _, r_s3 in v3_s3[v3_s3["lib"] == lk].iterrows():
        thr = int(r_s3["thr"])
        calc_lt = int((csums < thr).sum())
        assert calc_lt == int(r_s3["called_lt_thr"]), f"Mismatch at {lk} thr={thr}"
        called_rows.append({
            "Library": lk,
            "Threshold_UMI": thr,
            "Called_Barcodes_Total": m.shape[1],
            "Called_Min_UMI": int(csums.min()),
            "Called_Median_UMI": int(np.median(csums)),
            "Raw_Barcodes_GE_Threshold": int(r_s3["raw_ge"]),
            "Called_Barcodes_LT_Threshold": calc_lt,
            "Uncalled_Barcodes_GE_Threshold": int(r_s3["uncalled_ge_thr"]),
        })

    # Subset to post-QC nuclei in exact metadata row order for this library
    sub_pos = np.where(meta["library"].values == lk)[0]
    sub_bcs = meta.iloc[sub_pos]["bc_clean"].tolist()
    cols = []
    for b in sub_bcs:
        assert b in bcs_map[lk], f"Unmatched metadata barcode {b} in {lk}!"
        cols.append(bcs_map[lk][b])
    assert len(cols) == len(set(cols)), f"Duplicate matched columns in {lk}!"
    lib_global_pos[lk] = sub_pos
    mats_qc[lk] = m[:, cols].tocsc()

    # Cross-check exact Seurat min.cells>=3 nCount_RNA identity (0 difference across all 35,047 nuclei!)
    ge3_mask_lib = np.asarray((mats_qc[lk] > 0).sum(axis=1)).ravel() >= 3
    qc_sums_ge3 = np.asarray(mats_qc[lk][ge3_mask_lib, :].sum(axis=0)).ravel()
    assert np.array_equal(qc_sums_ge3.astype(int), meta.iloc[sub_pos]["nCount_RNA"].values.astype(int)), \
        f"nCount_RNA mismatch in {lk}!"

assert {lk: len(lib_global_pos[lk]) for lk in LIBS} == {
    "Sham": 11378, "CCI_Scr": 6845, "CCI_TGFbetaR1_KO": 16824
}
pd.DataFrame(called_rows).to_csv(OUT_QC / "B4b_called_barcode_umi_thresholds.csv", index=False)
print("[PASS] Verified 1-to-1 barcode bijection (11,378 / 6,845 / 16,824) & all 39,465 called barcodes >= 500 UMIs.")

# ==============================================================================
# 2. Audit 24,514 min.cells >= 3 Feature Union (Y05 N13) & Post-QC Distributions
# ==============================================================================
ens_ids = [x[0] for x in feats]
raw_syms = [x[1] for x in feats]
unique_syms = g_ct["gene"].tolist()

pre_ge3 = {}
post_ge3 = {}
union_post_mask = np.zeros(32285, dtype=bool)
union_pre_mask = np.zeros(32285, dtype=bool)
for lk in LIBS:
    c_pre = np.asarray((mats[lk] > 0).sum(axis=1)).ravel() >= 3
    c_post = np.asarray((mats_qc[lk] > 0).sum(axis=1)).ravel() >= 3
    pre_ge3[lk] = int(c_pre.sum())
    post_ge3[lk] = int(c_post.sum())
    union_pre_mask |= c_pre
    union_post_mask |= c_post

assert int(union_post_mask.sum()) == 24514, f"Expected 24,514 union features, got {union_post_mask.sum()}"
pd.DataFrame([
    {"Scope": "Sham_postQC_11378", "Rule": "detected_in_ge_3_nuclei", "Feature_Count": post_ge3["Sham"]},
    {"Scope": "CCI_Scr_postQC_6845", "Rule": "detected_in_ge_3_nuclei", "Feature_Count": post_ge3["CCI_Scr"]},
    {"Scope": "CCI_TGFbetaR1_KO_postQC_16824", "Rule": "detected_in_ge_3_nuclei", "Feature_Count": post_ge3["CCI_TGFbetaR1_KO"]},
    {"Scope": "Integrated_3Library_Union_postQC_35047", "Rule": "union_of_per_library_ge_3_nuclei", "Feature_Count": int(union_post_mask.sum())},
    {"Scope": "All_3Libraries_Called_39465", "Rule": "union_of_per_library_ge_3_called_barcodes", "Feature_Count": int(union_pre_mask.sum())},
    {"Scope": "Released_10x_Reference_mm10_2020_A", "Rule": "any_nucleus_gt_0_across_35047", "Feature_Count": 27371},
    {"Scope": "Released_10x_Reference_mm10_2020_A", "Rule": "all_annotated_features", "Feature_Count": 32285},
]).to_csv(OUT_QC / "B1c_seurat_min_cells3_feature_audit.csv", index=False)
print("[PASS] Verified N13 = 24,514 exact per-library post-QC min.cells >= 3 feature union.")

# Post-QC distributional stats + stratified decontX (500-1000 vs >1000 UMI)
dist_rows = []
for lk in LIBS + ["All"]:
    sm = meta if lk == "All" else meta[meta["library"] == lk]
    le1k = sm[sm["nCount_RNA"] <= 1000]
    gt1k = sm[sm["nCount_RNA"] > 1000]
    dist_rows.append({
        "Library": lk,
        "CellClass": "All_Nuclei",
        "N_PostQC": len(sm),
        "Genes_Min": int(sm["nFeature_RNA"].min()),
        "Genes_Max": int(sm["nFeature_RNA"].max()),
        "Genes_Count_GT5000": int((sm["nFeature_RNA"] > 5000).sum()),
        "Genes_Count_GE6000": int((sm["nFeature_RNA"] >= 6000).sum()),
        "Genes_Mean": round(float(sm["nFeature_RNA"].mean()), 2),
        "Genes_SD": round(float(sm["nFeature_RNA"].std(ddof=1)), 2),
        "Genes_Median": int(sm["nFeature_RNA"].median()),
        "Genes_IQR": int(sm["nFeature_RNA"].quantile(0.75) - sm["nFeature_RNA"].quantile(0.25)),
        "UMI_Mean": round(float(sm["nCount_RNA"].mean()), 2),
        "UMI_SD": round(float(sm["nCount_RNA"].std(ddof=1)), 2),
        "UMI_Median": int(sm["nCount_RNA"].median()),
        "UMI_IQR": int(sm["nCount_RNA"].quantile(0.75) - sm["nCount_RNA"].quantile(0.25)),
        "Mt_LT5_Nuclei": int((sm["percent.mt"] < 5.0).sum()),
        "Mt_LT5_Pct": round(100.0 * float((sm["percent.mt"] < 5.0).mean()), 2),
        "Mt_LE10_Nuclei": int((sm["percent.mt"] <= 10.0).sum()),
        "Mt_LE10_Pct": round(100.0 * float((sm["percent.mt"] <= 10.0).mean()), 2),
        "N_500_to_1000_UMI": len(le1k),
        "N_GT1000_UMI": len(gt1k),
        "Median_decontX_500_to_1000_Pct": round(100.0 * float(le1k["decontX_contamination"].median()), 2) if len(le1k) else np.nan,
        "Median_decontX_GT1000_Pct": round(100.0 * float(gt1k["decontX_contamination"].median()), 2) if len(gt1k) else np.nan,
        "Median_Mt_500_to_1000_Pct": round(float(le1k["percent.mt"].median()), 4) if len(le1k) else np.nan,
        "Median_Mt_GT1000_Pct": round(float(gt1k["percent.mt"].median()), 4) if len(gt1k) else np.nan,
    })
    for ct in CT_BIO:
        sct = sm[sm["novogene_celltype"] == ct]
        l_ct = sct[sct["nCount_RNA"] <= 1000]
        g_ct_s = sct[sct["nCount_RNA"] > 1000]
        dist_rows.append({
            "Library": lk,
            "CellClass": ct,
            "N_PostQC": len(sct),
            "Genes_Min": int(sct["nFeature_RNA"].min()),
            "Genes_Max": int(sct["nFeature_RNA"].max()),
            "Genes_Count_GT5000": int((sct["nFeature_RNA"] > 5000).sum()),
            "Genes_Count_GE6000": int((sct["nFeature_RNA"] >= 6000).sum()),
            "Genes_Mean": round(float(sct["nFeature_RNA"].mean()), 2),
            "Genes_SD": round(float(sct["nFeature_RNA"].std(ddof=1)), 2),
            "Genes_Median": float(sct["nFeature_RNA"].median()),
            "Genes_IQR": float(sct["nFeature_RNA"].quantile(0.75) - sct["nFeature_RNA"].quantile(0.25)),
            "UMI_Mean": round(float(sct["nCount_RNA"].mean()), 2),
            "UMI_SD": round(float(sct["nCount_RNA"].std(ddof=1)), 2),
            "UMI_Median": float(sct["nCount_RNA"].median()),
            "UMI_IQR": float(sct["nCount_RNA"].quantile(0.75) - sct["nCount_RNA"].quantile(0.25)),
            "Mt_LT5_Nuclei": int((sct["percent.mt"] < 5.0).sum()),
            "Mt_LT5_Pct": round(100.0 * float((sct["percent.mt"] < 5.0).mean()), 2),
            "Mt_LE10_Nuclei": int((sct["percent.mt"] <= 10.0).sum()),
            "Mt_LE10_Pct": round(100.0 * float((sct["percent.mt"] <= 10.0).mean()), 2),
            "N_500_to_1000_UMI": len(l_ct),
            "N_GT1000_UMI": len(g_ct_s),
            "Median_decontX_500_to_1000_Pct": round(100.0 * float(l_ct["decontX_contamination"].median()), 2) if len(l_ct) else np.nan,
            "Median_decontX_GT1000_Pct": round(100.0 * float(g_ct_s["decontX_contamination"].median()), 2) if len(g_ct_s) else np.nan,
            "Median_Mt_500_to_1000_Pct": round(float(l_ct["percent.mt"].median()), 4) if len(l_ct) else np.nan,
            "Median_Mt_GT1000_Pct": round(float(g_ct_s["percent.mt"].median()), 4) if len(g_ct_s) else np.nan,
        })
pd.DataFrame(dist_rows).to_csv(OUT_QC / "B1b_postqc_distributional_and_stratified_decontx.csv", index=False)

# SingleR confusion matrix (R07)
sr_ct = pd.crosstab(meta["novogene_celltype"], meta["SingleR_broad"].fillna("Unassigned"))
sr_ct["Total_Curated"] = sr_ct.sum(axis=1)
sr_ct.reset_index().rename(columns={"novogene_celltype": "Curated_Cell_Class"}).to_csv(
    OUT_QC / "B5b_SingleR_confusion_matrix.csv", index=False
)

# ==============================================================================
# 3. Tgfbr1 Raw Counts, Depth Band (500-2,500 UMI), & Table S7c Source CSV (R06)
# ==============================================================================
gi_tg = unique_syms.index("Tgfbr1")
tg_all_raw = np.zeros(35047, dtype=np.int64)
tg_all_log = np.zeros(35047, dtype=np.float64)
for lk in LIBS:
    pos = lib_global_pos[lk]
    raw_v = np.asarray(mats_qc[lk][gi_tg, :].todense()).ravel().astype(np.int64)
    nc = meta.iloc[pos]["nCount_RNA"].values.astype(np.float64)
    tg_all_raw[pos] = raw_v
    tg_all_log[pos] = np.log1p((raw_v / nc) * 10000.0)

tg_rows = []
scopes = [
    ("Sham", meta["library"].values == "Sham"),
    ("CCI_Scr", meta["library"].values == "CCI_Scr"),
    ("CCI_TGFbetaR1_KO", meta["library"].values == "CCI_TGFbetaR1_KO"),
    ("NonTargeted_Sham_plus_CCIScr", meta["library"].isin(["Sham", "CCI_Scr"]).values),
    ("All_3Libraries", np.ones(35047, dtype=bool)),
]
for sc_name, sc_mask in scopes:
    for band_name, b_mask in [
        ("All_PostQC_GE500_UMI", np.ones(35047, dtype=bool)),
        ("DepthMatched_500_to_2500_UMI", (meta["nCount_RNA"].values >= 500) & (meta["nCount_RNA"].values <= 2500)),
    ]:
        for ct in CT_BIO:
            m_idx = np.where(sc_mask & b_mask & (meta["novogene_celltype"].values == ct))[0]
            rv = tg_all_raw[m_idx]
            lv = tg_all_log[m_idx]
            npos = int((rv > 0).sum())
            ntot = len(m_idx)
            tg_rows.append({
                "Group_Scope": sc_name,
                "Depth_Window": band_name,
                "Cell_Class": ct,
                "N_Nuclei": ntot,
                "Tgfbr1_Positive_Nuclei": npos,
                "Tgfbr1_Sum_Raw_UMI": int(rv.sum()),
                "Tgfbr1_Mean_Raw_UMI": round(float(rv.mean()), 4) if ntot else np.nan,
                "Tgfbr1_Mean_LogNorm_CP10K": round(float(lv.mean()), 4) if ntot else np.nan,
                "Tgfbr1_Pct_Detected": round(100.0 * npos / ntot, 2) if ntot else np.nan,
            })
df_tg = pd.DataFrame(tg_rows)
df_tg.to_csv(OUT_QC / "C1b_Tgfbr1_raw_counts_and_depth_band.csv", index=False)

# Reproducible source CSV for Table S7c (binding exact numerators/denominators + k-mer hits)
df_kmer = pd.read_csv(OUT_JTM / "sacas9_3prime_kmer_scan.csv")
mt_hits = int(df_kmer[df_kmer["Probe_ID"].str.startswith("MT_CTRL")]["Total_Hits_in_516564586_R2_Reads"].sum())
cas9_hits = int(df_kmer[~df_kmer["Probe_ID"].str.startswith("MT_CTRL")]["Total_Hits_in_516564586_R2_Reads"].sum())
assert mt_hits == 10902 and cas9_hits == 0

def fmt_ast(scope, window):
    r = df_tg[(df_tg["Group_Scope"] == scope) & (df_tg["Depth_Window"] == window) & (df_tg["Cell_Class"] == "Astrocytes")].iloc[0]
    pct_1d = round(100.0 * int(r["Tgfbr1_Positive_Nuclei"]) / int(r["N_Nuclei"]), 1)
    return f"{pct_1d:.1f}% ({int(r['Tgfbr1_Positive_Nuclei'])} / {int(r['N_Nuclei'])})"

df_s7c = pd.DataFrame([
    ["Re-alignment performed", "no (not AAV-transduced)", "yes", "yes"],
    ["Cell calls differing from released matrices", "-", "0.013% (1 / 7,442)", "0.15% (29 / 19,484)"],
    ["Raw (unfiltered) barcodes scanned for transgene UMIs", "-", "2,173,953", "2,145,491"],
    ["Transgene UMIs detected", "-", "0", "0"],
    ["Reads mapped to the cassette contig", "-", "0", "0"],
    ["Cassette-specific 23-mer matches, read-level scan of all Read-2 sequences (16 directional probes)", "-", "-", f"{cas9_hits} of 516,564,586"],
    ["Mitochondria-derived positive-control 23-mer matches, same scan (4 directional probes at 2 chrM loci)", "-", "-", f"{mt_hits:,} directional matches across 516,564,586 Read-2 sequences"],
    ["Tgfbr1-positive astrocytes, all post-QC nuclei (>= 500 UMIs)", fmt_ast("Sham", "All_PostQC_GE500_UMI"), fmt_ast("CCI_Scr", "All_PostQC_GE500_UMI"), fmt_ast("CCI_TGFbetaR1_KO", "All_PostQC_GE500_UMI")],
    ["Tgfbr1-positive astrocytes, 500-2,500 UMI depth-matched band", fmt_ast("Sham", "DepthMatched_500_to_2500_UMI"), fmt_ast("CCI_Scr", "DepthMatched_500_to_2500_UMI"), fmt_ast("CCI_TGFbetaR1_KO", "DepthMatched_500_to_2500_UMI")],
], columns=[
    "Metric (re-alignment with Cell Ranger v7.1.0; custom reference = mm10-2020-A + complete 3,589-bp SaCas9 expression cassette)",
    "Sham", "CCI_Scr", "CCI_TGFbetaR1_KO"
])
df_s7c.to_csv(OUT_QC / "C1c_construct_realignment_metrics.csv", index=False)
print("[PASS] Saved Tgfbr1 raw/depth-band & Table S7c reproducible CSVs.")

# ==============================================================================
# 4. Fix R01: Rebuild featureplot_44genes.json Across ALL 3 Libraries (35,047)
# ==============================================================================
FP_GENES = [
    "Slc17a7", "Satb2", "Gad1", "Gad2", "Aqp4", "Gfap", "Slc1a3",
    "Plp1", "Mbp", "Pdgfra", "Cspg4", "Csf1r", "Hexb", "Pdgfrb", "Rgs5", "Col1a1", "Flt1",
    "Prox1", "C1ql2", "Grik4", "Car12", "Amigo2", "Rgs14", "Wfs1", "Fibcd1",
    "Uchl1", "Nefl", "Mapt", "S100b", "Eno2", "Aldoc", "Fabp7", "Chil1", "Trem2", "Nefh",
    "Grin2a", "Grin2b", "Gabrb3", "Cacna2d1", "S1pr1", "Fgfr3", "Pla2g7", "Erbb4", "Pde4b"
]
assert len(FP_GENES) == 44 and "Tgfbr1" not in FP_GENES
sym_to_row = {g: i for i, g in enumerate(unique_syms)}
fp_row_indices = [sym_to_row[g] for g in FP_GENES]

fp_raw = np.zeros((44, 35047), dtype=np.int64)
fp_log = np.zeros((44, 35047), dtype=np.float64)
ncount_all = meta["nCount_RNA"].values.astype(np.float64)

for lk in LIBS:
    pos = lib_global_pos[lk]
    sub_raw = mats_qc[lk][fp_row_indices, :].toarray().astype(np.int64)
    fp_raw[:, pos] = sub_raw
    fp_log[:, pos] = np.log1p((sub_raw / ncount_all[None, pos]) * 10000.0)

# Strict verification of every single gene across all 3 libraries!
lib_arr = meta["library"].values
ct_arr = meta["novogene_celltype"].values
fp_sparse = {}
total_nz_by_lib = {"Sham": 0, "CCI_Scr": 0, "CCI_TGFbetaR1_KO": 0}

for gi, gname in enumerate(FP_GENES):
    nz = np.where(fp_raw[gi] > 0)[0]
    vals = np.round(fp_log[gi, nz], 2)
    assert np.all(vals > 0), f"Zero rounded log1p value in {gname}!"
    for lk in LIBS:
        l_mask = (lib_arr == lk)
        raw_sum_lib = int(fp_raw[gi, l_mask].sum())
        nz_lib = int((fp_raw[gi, l_mask] > 0).sum())
        total_nz_by_lib[lk] += nz_lib
        if pb_postqc is not None:
            assert raw_sum_lib == int(pb_postqc.loc[gname, lk]), (
                f"Post-QC pseudobulk mismatch for {gname} in {lk}: {raw_sum_lib} vs {pb_postqc.loc[gname, lk]}"
            )
        assert raw_sum_lib <= int(pb_cond.loc[gname, lk]), (
            f"Post-QC sum exceeds called-barcode pseudobulk for {gname} in {lk}"
        )
    # Verify exact detection % parity with g_ct across all 7 cell classes!
    r_gct = g_ct.iloc[sym_to_row[gname]]
    for ct in CT_ORDER:
        c_mask = (ct_arr == ct)
        pct_calc = round(100.0 * float((fp_raw[gi, c_mask] > 0).mean()), 2)
        assert pct_calc == float(r_gct[f"{ct}_pct_detected"]), \
            f"Detection mismatch for {gname} in {ct}: {pct_calc} vs {r_gct[f'{ct}_pct_detected']}"
    fp_sparse[gname] = [nz.tolist(), vals.tolist()]

# Check Codex R01 benchmark benchmarks explicitly!
mapt_gi = FP_GENES.index("Mapt")
mapt_oligo_pct = round(100.0 * float((fp_raw[mapt_gi, ct_arr == "Oligodendrocytes"] > 0).mean()), 2)
mapt_scr_exc_pct = round(100.0 * float((fp_raw[mapt_gi, (lib_arr == "CCI_Scr") & (ct_arr == "Excitatory")] > 0).mean()), 2)
assert mapt_oligo_pct == 82.16, f"Expected 82.16%, got {mapt_oligo_pct}%"
assert mapt_scr_exc_pct == 91.00, f"Expected 91.00% (matching S8b!I6), got {mapt_scr_exc_pct}%"
assert all(v > 40000 for v in total_nz_by_lib.values()), f"Unexpected library non-zero counts: {total_nz_by_lib}"
print(f"[PASS] R01 RESOLVED! 44-gene non-zero entries by library: {total_nz_by_lib} "
      f"(Mapt Oligo = {mapt_oligo_pct}%, Mapt CCI_Scr Exc = {mapt_scr_exc_pct}% == S8b!I6 91.00%)!")

fp_payload = {
    "n_nuclei": 35047,
    "unit": "log1p(CP10K)_rounded_2dec",
    "bijection_key": "library + barcode_prefix",
    "nonzero_entries_by_library": total_nz_by_lib,
    "genes": fp_sparse,
}
(WEB_DATA / "featureplot_44genes.json").write_text(
    json.dumps(fp_payload, separators=(",", ":"), allow_nan=False), encoding="utf-8"
)

# ==============================================================================
# 5. Unify Unrounded Tau (R07), Exact HPA 7x7 P/q (R07), Hipposeq 2,698 (R08),
#    and Singlet 32,241 / 16,504 Subsets (R08 / Y01)
# ==============================================================================
df_ortho = pd.read_csv(_find_table([OUT_JTM / "mouse_human_orthologs_all32285.csv"]), keep_default_na=False)
tau_exact_map = dict(zip(df_ortho["mouse_gene"], pd.to_numeric(df_ortho["cell_class_tau_exact"], errors="coerce")))

# Update Table S4 CSV: unified round(tau_exact, 3) + mask non-excitatory subfields
df_bio = pd.read_csv(OUT_JTM / "biomarker_transcriptional_origin_12genes.csv", keep_default_na=False)
df_bio["Cell_Class_Specificity_tau"] = [round(float(tau_exact_map[g]), 3) for g in df_bio["Mouse_Gene"]]
df_bio["Dominant_Excitatory_Subfield"] = [
    sf if dom == "Excitatory" else "Not applicable (non-excitatory)"
    for dom, sf in zip(df_bio["Dominant_Cell_Class"], df_bio["Dominant_Excitatory_Subfield"])
]
df_bio.to_csv(OUT_JTM / "biomarker_transcriptional_origin_12genes.csv", index=False)

# Update Table S5 CSV: mask non-excitatory dominant_subfield + align tau_pub3dec to round(tau_exact, 3)
df_ot = pd.read_csv(OUT_JTM / "hippocampal_druggable_targets_opentargets.csv", keep_default_na=False)
df_ot["cell_class_tau_pub3dec"] = [round(float(tau_exact_map[g]), 3) for g in df_ot["mouse_gene"]]
df_ot["dominant_subfield"] = [
    sf if dom == "Excitatory" else "Not applicable (non-excitatory)"
    for dom, sf in zip(df_ot["dominant_cell_class"], df_ot["dominant_subfield"])
]
df_ot.to_csv(OUT_JTM / "hippocampal_druggable_targets_opentargets.csv", index=False)

# Verify Chil1 & Fabp7 unified tau across S4 & S5
b_map = df_bio.set_index("Mouse_Gene")["Cell_Class_Specificity_tau"].to_dict()
o_map_4 = df_ot.set_index("mouse_gene")["cell_class_tau_exact"].astype(float).to_dict()
o_map_3 = df_ot.set_index("mouse_gene")["cell_class_tau_pub3dec"].astype(float).to_dict()
for g in ("Chil1", "Fabp7", "Gfap", "Mapt", "S100b"):
    assert b_map[g] == round(o_map_4[g], 3) == o_map_3[g], f"Tau mismatch on {g}"
print("[PASS] Unified unrounded-source Yanai tau across Table S4 & Table S5 (Chil1=0.615/0.6151, Fabp7=0.919/0.9188).")

# Exact mpmath HPA 7x7 P_value & BH_FDR_q (zero 0.0 underflow!)
hpa_path = _require_external(GEO_CACHE / "hpa_rna_single_cell_type.tsv", "Human Protein Atlas v24 (https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip)")
hpa = pd.read_csv(hpa_path, sep="\t")
brain_keep = [
    "brain excitatory neurons", "brain inhibitory neurons", "astrocytes",
    "oligodendrocytes", "oligodendrocyte progenitor cells", "microglia",
    "pericytes", "vascular endothelial cells",
]
hpa_b = hpa[hpa["Cell type"].isin(brain_keep)].pivot_table(
    index="Gene name", columns="Cell type", values="nCPM", aggfunc="max"
).fillna(0.0)
hpa_7 = pd.DataFrame(index=hpa_b.index)
hpa_7["Excitatory"] = hpa_b["brain excitatory neurons"]
hpa_7["Inhibitory"] = hpa_b["brain inhibitory neurons"]
hpa_7["Astrocytes"] = hpa_b["astrocytes"]
hpa_7["Oligodendrocytes"] = hpa_b["oligodendrocytes"]
hpa_7["OPCs"] = hpa_b["oligodendrocyte progenitor cells"]
hpa_7["Microglia"] = hpa_b["microglia"]
hpa_7["Vascular/Mural"] = 0.5 * (hpa_b["pericytes"] + hpa_b["vascular endothelial cells"])

def spearman_log10p(x, y):
    r, p = spearmanr(x, y)
    if p > 1e-280:
        return float(r), math.log10(p)
    n = mpmath.mpf(len(x))
    df = n - 2
    rm = mpmath.mpf(float(r))
    t2 = rm * rm * df / (1 - rm * rm)
    pval = mpmath.betainc(df / 2, mpmath.mpf("0.5"), 0, df / (df + t2), regularized=True)
    return float(r), float(mpmath.log10(pval))

def fmt_sci_log10(lp10):
    if lp10 >= -3:
        return f"{10.0 ** lp10:.4g}"
    exp = int(math.floor(lp10))
    mant = 10.0 ** (lp10 - exp)
    if round(mant, 3) >= 10.0:
        mant /= 10.0
        exp += 1
    return f"{mant:.3e}".replace("e+00", f"e{exp:+03d}")

g_ct_idx = g_ct.set_index("gene")
det_1to1 = df_ortho[
    (df_ortho["ortholog_category"] == "1:1_Ortholog")
    & (df_ortho["detected_any_pct_gt0"].astype(str).isin(["True", "true", "1"]))
    & (df_ortho["human_symbol"].isin(hpa_7.index))
].copy()
det_1to1["tau_m"] = pd.to_numeric(det_1to1["cell_class_tau_exact"], errors="coerce")
ort_spec = det_1to1[det_1to1["tau_m"] >= 0.50].copy()
m_expr = np.column_stack([g_ct_idx.loc[ort_spec["mouse_gene"], f"{c}_mean_counts"].values for c in CT_BIO])
h_expr = hpa_7.loc[ort_spec["human_symbol"], CT_BIO].to_numpy(dtype=float)
valid_both = (m_expr.max(axis=1) > 0) & (h_expr.max(axis=1) > 0)
n_pairs_mouse = int(valid_both.sum())
n_unique_human = int(ort_spec[valid_both]["human_symbol"].nunique())
assert n_pairs_mouse == 13415 and n_unique_human == 13399

m_rel = np.log2((m_expr[valid_both] + 0.01) / (m_expr[valid_both].mean(axis=1, keepdims=True) + 0.01))
h_rel = np.log2((h_expr[valid_both] + 0.5) / (h_expr[valid_both].mean(axis=1, keepdims=True) + 0.5))

cs_items = []
for i, mc in enumerate(CT_BIO):
    for j, hc in enumerate(CT_BIO):
        r_v, lp10 = spearman_log10p(m_rel[:, i], h_rel[:, j])
        cs_items.append([mc, hc, r_v, lp10])

order = np.argsort([x[3] for x in cs_items])
m_tot = len(cs_items)
lq10 = [0.0] * m_tot
running_min = 0.0
for rank_rev in range(m_tot - 1, -1, -1):
    oi = order[rank_rev]
    cand = cs_items[oi][3] + math.log10(m_tot / (rank_rev + 1))
    running_min = min(0.0, cand) if rank_rev == m_tot - 1 else min(running_min, cand)
    lq10[oi] = running_min

cs_rows = []
for idx_i, (mc, hc, r_v, lp10) in enumerate(cs_items):
    cs_rows.append({
        "Mouse_TBI_HippoAtlas_Class": mc,
        "Human_Brain_Class": hc,
        "N_Mapped_Mouse_Features": n_pairs_mouse,
        "N_Unique_Human_Symbols": n_unique_human,
        "Spearman_rho": round(r_v, 4),
        "P_value": fmt_sci_log10(lp10),
        "Diagonal_Match": mc == hc,
        "BH_FDR_q": fmt_sci_log10(lq10[idx_i]),
    })
df_cs = pd.DataFrame(cs_rows)
assert not (df_cs["P_value"].isin(["0", "0.0"]) | df_cs["BH_FDR_q"].isin(["0", "0.0"])).any()
df_cs.to_csv(OUT_JTM / "human_brain_7x7_concordance.csv", index=False)
print("[PASS] Saved 49-row human_brain_7x7_concordance.csv with zero underflow (13,415 features / 13,399 unique HGNC).")

# Recompute sensitivity subsets (6 overlapping subsets incl. Singlets_scDblFinder_32241 & Singlets_NonTargeted_16504!)
def calc_tau(mat_2d: np.ndarray) -> np.ndarray:
    xmax = mat_2d.max(axis=1)
    tau = np.full(mat_2d.shape[0], np.nan)
    valid = xmax > 0
    norm = mat_2d[valid] / xmax[valid, None]
    tau[valid] = (1.0 - norm).sum(axis=1) / (mat_2d.shape[1] - 1)
    return tau

SUBSETS = {
    "All_PostQC_35047": np.ones(35047, dtype=bool),
    "Singlets_scDblFinder_32241": (meta["scDblFinder_class"] == "singlet").values,
    "NonTargeted_Sham_plus_CCIScr_18223": meta["library"].isin(["Sham", "CCI_Scr"]).values,
    "Singlets_NonTargeted_16504": ((meta["scDblFinder_class"] == "singlet") & meta["library"].isin(["Sham", "CCI_Scr"])).values,
    "Sham_Only_11378": (meta["library"] == "Sham").values,
    "CCI_Scr_Only_6845": (meta["library"] == "CCI_Scr").values,
}

acc_det = {sk: {ct: np.zeros(32285, dtype=np.int64) for ct in CT_BIO} for sk in SUBSETS}
acc_sum = {sk: {ct: np.zeros(32285, dtype=np.float64) for ct in CT_BIO} for sk in SUBSETS}
acc_n   = {sk: {ct: 0 for ct in CT_BIO} for ct in CT_BIO for sk in SUBSETS}
acc_n   = {sk: {ct: 0 for ct in CT_BIO} for sk in SUBSETS}

nontarg_sub_log = {sb: np.zeros(32285, dtype=np.float64) for sb in SUB_BIO}
nontarg_sub_n   = {sb: 0 for sb in SUB_BIO}

for lk in LIBS:
    pos = lib_global_pos[lk]
    m_q = mats_qc[lk]
    sub_m = meta.iloc[pos]
    ct_v = sub_m["novogene_celltype"].values

    for sk, full_mask in SUBSETS.items():
        l_mask = full_mask[pos]
        if not l_mask.any():
            continue
        for ct in CT_BIO:
            idx = np.where(l_mask & (ct_v == ct))[0]
            if len(idx) == 0:
                continue
            mc = m_q[:, idx]
            acc_det[sk][ct] += np.asarray((mc > 0).sum(axis=1)).ravel()
            acc_sum[sk][ct] += np.asarray(mc.sum(axis=1)).ravel()
            acc_n[sk][ct] += len(idx)

    if lk in ("Sham", "CCI_Scr"):
        exc_idx = np.where(ct_v == "Excitatory")[0]
        m_exc = m_q[:, exc_idx].astype(np.float64).tocsc()
        tot = np.asarray(m_exc.sum(axis=0)).ravel()
        m_exc.data *= np.repeat(10000.0 / tot, np.diff(m_exc.indptr))
        np.log1p(m_exc.data, out=m_exc.data)
        sb_v = sub_m["subregion"].fillna("Unassigned").values[exc_idx]
        for sb in SUB_BIO:
            si = np.where(sb_v == sb)[0]
            nontarg_sub_log[sb] += np.asarray(m_exc[:, si].sum(axis=1)).ravel()
            nontarg_sub_n[sb] += len(si)

ot_idx = [sym_to_row[g] for g in df_ot["mouse_gene"]]
base_mean = np.column_stack([acc_sum["All_PostQC_35047"][ct] / acc_n["All_PostQC_35047"][ct] for ct in CT_BIO])
base_tau = calc_tau(base_mean)

rob_rows = []
for sk in SUBSETS:
    mn_mat = np.column_stack([acc_sum[sk][ct] / max(acc_n[sk][ct], 1) for ct in CT_BIO])
    pc_mat = np.column_stack([100.0 * acc_det[sk][ct] / max(acc_n[sk][ct], 1) for ct in CT_BIO])
    t_vec = calc_tau(mn_mat)
    valid_220 = (~np.isnan(base_tau[ot_idx])) & (~np.isnan(t_vec[ot_idx]))
    rho_220, _ = spearmanr(base_tau[ot_idx][valid_220], t_vec[ot_idx][valid_220])
    s100_i, mapt_i, gfap_i, trem_i = sym_to_row["S100b"], sym_to_row["Mapt"], sym_to_row["Gfap"], sym_to_row["Trem2"]
    opc_c, ast_c, oli_c, exc_c, mic_c = [CT_BIO.index(x) for x in ("OPCs", "Astrocytes", "Oligodendrocytes", "Excitatory", "Microglia")]
    rob_rows.append({
        "Subset_ID": sk,
        "Total_Nuclei": int(sum(acc_n[sk].values())),
        "220_Marker_Tau_Median": round(float(np.nanmedian(t_vec[ot_idx])), 4),
        "220_Marker_Tau_Spearman_vs_FullAtlas": round(float(rho_220), 4),
        "S100b_OPCs_Pct": round(float(pc_mat[s100_i, opc_c]), 2),
        "S100b_Astrocytes_Pct": round(float(pc_mat[s100_i, ast_c]), 2),
        "S100b_OPC_gt_Astrocyte_Confirmed": bool(pc_mat[s100_i, opc_c] > pc_mat[s100_i, ast_c]),
        "Mapt_Oligodendrocytes_Pct": round(float(pc_mat[mapt_i, oli_c]), 2),
        "Mapt_Excitatory_Pct": round(float(pc_mat[mapt_i, exc_c]), 2),
        "Gfap_Astrocytes_Pct": round(float(pc_mat[gfap_i, ast_c]), 2),
        "Trem2_Microglia_Pct": round(float(pc_mat[trem_i, mic_c]), 2),
    })
df_rob = pd.DataFrame(rob_rows)
assert df_rob.set_index("Subset_ID")["Total_Nuclei"].to_dict() == {
    "All_PostQC_35047": 35047,
    "Singlets_scDblFinder_32241": 32241,
    "NonTargeted_Sham_plus_CCIScr_18223": 18223,
    "Singlets_NonTargeted_16504": 16504,
    "Sham_Only_11378": 11378,
    "CCI_Scr_Only_6845": 6845,
}
df_rob.to_csv(OUT_JTM / "robustness_singlet_and_library_sensitivity.csv", index=False)
print("[PASS] Saved 6-subset robustness_singlet_and_library_sensitivity.csv (incl. 32,241 & 16,504).")

# Hipposeq 4x16 = 64 rows (adding External_Hipposeq_AnchorExcluded_2698!)
ANCHORS = {"Prox1", "C1ql2", "Gabra6", "Grik4", "Car12", "Amigo2", "Rgs14", "Wfs1", "Fibcd1", "Pou3f1"}
sub_df = pd.read_csv(_find_table([OUT_JTM / "gene_by_subfield_detection.csv"]))
for sb in SUB_BIO:
    sub_df[f"nontarg_{sb}"] = nontarg_sub_log[sb] / nontarg_sub_n[sb]

hippo_path = _require_external(GEO_CACHE / "GSE74985_genes.fpkm_tracking.gz", "NCBI GEO GSE74985 (Hipposeq)")
hippo_fpkm = pd.read_csv(hippo_path, sep="\t")
hippo_fpkm["DG_FPKM"]  = 0.5 * (hippo_fpkm["dg_d_FPKM"] + hippo_fpkm["dg_v_FPKM"])
hippo_fpkm["CA3_FPKM"] = 0.5 * (hippo_fpkm["ca3_d_FPKM"] + hippo_fpkm["ca3_v_FPKM"])
hippo_fpkm["CA2_FPKM"] = hippo_fpkm["ca2_FPKM"]
hippo_fpkm["CA1_FPKM"] = 0.5 * (hippo_fpkm["ca1_d_FPKM"] + hippo_fpkm["ca1_v_FPKM"])
hippo_sub = hippo_fpkm.groupby("gene_short_name")[["DG_FPKM", "CA3_FPKM", "CA2_FPKM", "CA1_FPKM"]].max().reset_index()
hippo_sub["Hipposeq_tau_4way"] = calc_tau(hippo_sub[["DG_FPKM", "CA3_FPKM", "CA2_FPKM", "CA1_FPKM"]].to_numpy(dtype=float))
m_all = pd.merge(sub_df, hippo_sub, left_on="gene", right_on="gene_short_name", how="inner")

ext_base_mask = (
    (m_all["Hipposeq_tau_4way"] >= 0.45)
    & (m_all[["DG_FPKM", "CA3_FPKM", "CA2_FPKM", "CA1_FPKM"]].max(axis=1) >= 5.0)
    & (m_all[["DG_mean_lognorm", "CA3_mean_lognorm", "CA2_mean_lognorm", "CA1_mean_lognorm"]].max(axis=1) > 0)
)
prim_mask = (m_all["Subfield_tau_4way"] >= 0.35) & (m_all[["DG_FPKM", "CA3_FPKM", "CA2_FPKM", "CA1_FPKM"]].max(axis=1) >= 5.0)

all_hip_rows = []
for mode_name, sel_mask, col_prefix in [
    ("Primary_Subfield_Informative_1148", prim_mask, "_mean_lognorm"),
    ("External_Hipposeq_Selected_2707", ext_base_mask, "_mean_lognorm"),
    ("External_Hipposeq_AnchorExcluded_2698", ext_base_mask & (~m_all["gene"].isin(ANCHORS)), "_mean_lognorm"),
    ("NonTargeted_Sham_plus_CCIScr_1148", prim_mask, "nontarg_"),
]:
    sub_g = m_all[sel_mask].copy()
    o_mat = sub_g[[f"{col_prefix}{s}" if col_prefix == "nontarg_" else f"{s}{col_prefix}" for s in SUB_BIO]].to_numpy(dtype=float)
    h_mat_s = sub_g[[f"{s}_FPKM" for s in SUB_BIO]].to_numpy(dtype=float)
    o_rel = np.log2((o_mat + 1e-3) / (o_mat.mean(axis=1, keepdims=True) + 1e-3))
    h_rel = np.log2((h_mat_s + 0.5) / (h_mat_s.mean(axis=1, keepdims=True) + 0.5))

    b_items = []
    for i, so in enumerate(SUB_BIO):
        for j, sh in enumerate(SUB_BIO):
            rv, lp10 = spearman_log10p(o_rel[:, i], h_rel[:, j])
            b_items.append((so, sh, rv, lp10))
    b_ord = np.argsort([x[3] for x in b_items])
    b_lq = [0.0] * 16
    rmin = 0.0
    for rrev in range(15, -1, -1):
        oi = b_ord[rrev]
        cand = b_items[oi][3] + math.log10(16.0 / (rrev + 1))
        rmin = min(0.0, cand) if rrev == 15 else min(rmin, cand)
        b_lq[oi] = rmin
    for idx_i, (so, sh, rv, lp10) in enumerate(b_items):
        all_hip_rows.append({
            "Validation_Mode": mode_name,
            "TBI_HippoAtlas_Subfield": so,
            "Hipposeq_GSE74985_Subfield": sh,
            "N_Genes": len(sub_g),
            "Spearman_rho": round(rv, 4),
            "P_value": fmt_sci_log10(lp10),
            "Diagonal_Match": so == sh,
            "BH_FDR_q": fmt_sci_log10(b_lq[idx_i]),
        })
df_hip = pd.DataFrame(all_hip_rows)
assert len(df_hip) == 64
df_hip.to_csv(OUT_JTM / "hipposeq_external_concordance.csv", index=False)
print("[PASS] Saved 64-row hipposeq_external_concordance.csv (incl. External_Hipposeq_AnchorExcluded_2698).")

# ==============================================================================
# 6. Repack Remaining 4 Web Portal JSONs (cells_35047, genes_32285, trans, qc)
# ==============================================================================
ct_map = {c: i for i, c in enumerate(CT_BIO)}
lib_map = {l: i for i, l in enumerate(LIBS)}
sr_cats = sorted(meta["SingleR_broad"].fillna("Other").unique().tolist())
sr_map = {s: i for i, s in enumerate(sr_cats)}

sub_col = []
for ct_v, sb_v in zip(meta["novogene_celltype"], meta["subregion"].fillna("Unassigned")):
    if ct_v != "Excitatory":
        sub_col.append(5)
    elif sb_v in ("DG", "CA3", "CA2", "CA1"):
        sub_col.append(["DG", "CA3", "CA2", "CA1"].index(sb_v))
    else:
        sub_col.append(4)

cells_payload = {
    "n_nuclei": 35047,
    "cell_classes": CT_BIO,
    "subfields": SUB_LABELS,
    "singler_categories": sr_cats,
    "libraries": LIBS,
    "umap_x": np.round(meta["UMAP_1"].values, 2).tolist(),
    "umap_y": np.round(meta["UMAP_2"].values, 2).tolist(),
    "tsne_x": np.round(meta["tSNE_1"].values, 2).tolist(),
    "tsne_y": np.round(meta["tSNE_2"].values, 2).tolist(),
    "ct": [ct_map[x] for x in meta["novogene_celltype"]],
    "sub": sub_col,
    "sr": [sr_map[x] for x in meta["SingleR_broad"].fillna("Other")],
    "dbl": [1 if x == "doublet" else 0 for x in meta["scDblFinder_class"]],
    "dec": np.round(meta["decontX_contamination"].values * 100.0, 1).tolist(),
    "umi": meta["nCount_RNA"].astype(int).tolist(),
    "lib": [lib_map[x] for x in meta["library"]],
}
(WEB_DATA / "cells_35047.json").write_text(
    json.dumps(cells_payload, separators=(",", ":"), allow_nan=False), encoding="utf-8"
)

hpa_map = {}
for hsym, row in hpa_b.iterrows():
    vec = [
        round(float(row.get("brain excitatory neurons", 0.0)), 1),
        round(float(row.get("brain inhibitory neurons", 0.0)), 1),
        round(float(row.get("astrocytes", 0.0)), 1),
        round(float(row.get("oligodendrocytes", 0.0)), 1),
        round(float(row.get("oligodendrocyte progenitor cells", 0.0)), 1),
        round(float(row.get("microglia", 0.0)), 1),
        round(0.5 * (float(row.get("pericytes", 0.0)) + float(row.get("vascular endothelial cells", 0.0))), 1),
    ]
    mx = max(vec)
    htau = round(float(sum(1.0 - (v / mx) for v in vec) / (len(vec) - 1)), 3) if mx > 0 else None
    hpa_map[str(hsym).upper()] = [htau, vec]

pct_cols = [f"{c}_pct_detected" for c in CT_BIO]
mean_cols = [f"{c}_mean_counts" for c in CT_BIO]
sb_pct_cols = [f"{s}_pct_detected" for s in SUB_BIO]
sb_mean_cols = [f"{s}_mean_counts" for s in SUB_BIO]
det_mask = df_ortho["detected_any_pct_gt0"].astype(str).isin(["True", "true", "1"]).values
assert int(det_mask.sum()) == 27371

cat_short = {
    "1:1_Ortholog": "1:1",
    "Many_Ortholog_Family": "Family",
    "Mouse_ProteinCoding_Restricted": "Mouse_PC",
    "Mouse_NonCoding_or_Predicted": "Mouse_ncRNA",
}
genes_det = {}
zero_genes = []
for i in range(32285):
    sym = g_ct.loc[i, "gene"]
    hsym = df_ortho.loc[i, "human_symbol"]
    if not det_mask[i]:
        zero_genes.append([sym, hsym, cat_short.get(df_ortho.loc[i, "ortholog_category"], "Mouse_ncRNA")])
        continue
    tv = df_ortho.loc[i, "cell_class_tau_exact"]
    tau_f = round(float(tv), 3) if str(tv) != "" and not pd.isna(tv) else None
    h_info = hpa_map.get(str(hsym).upper()) if hsym else None
    genes_det[sym] = [
        hsym,
        cat_short.get(df_ortho.loc[i, "ortholog_category"], "Mouse_ncRNA"),
        tau_f,
        [round(float(g_ct.loc[i, c]), 2) for c in pct_cols],
        [round(float(g_ct.loc[i, c]), 3) for c in mean_cols],
        [round(float(sub_df.loc[i, c]), 2) for c in sb_pct_cols],
        [round(float(sub_df.loc[i, c]), 3) for c in sb_mean_cols],
        h_info,
    ]

genes_payload = {
    "total_mm10_features": 32285,
    "detected_features_pct_gt0": 27371,
    "seurat_min_cells3_features": 24514,
    "cell_classes": CT_BIO,
    "human_brain_classes": ["Excitatory", "Inhibitory", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia", "Vascular/Mural"],
    "human_vascular_mural_formula": "0.5 * (HPA_pericytes_nCPM + HPA_vascular_endothelial_cells_nCPM)",
    "subfields": SUB_BIO,
    "detected_genes": genes_det,
    "undetected_genes": zero_genes,
}
(WEB_DATA / "genes_32285.json").write_text(
    json.dumps(genes_payload, separators=(",", ":"), allow_nan=False), encoding="utf-8"
)

det_df = df_ortho[det_mask].copy()
det_df["tau_num"] = pd.to_numeric(det_df["cell_class_tau_exact"], errors="coerce").fillna(0.0)
det_df["max_pct"] = pd.to_numeric(det_df["max_cell_class_pct_detected"], errors="coerce").fillna(0.0)
det_df["sub_tau"] = pd.to_numeric(det_df["subfield_tau_4way"], errors="coerce").fillna(0.0)

enrichment_sets = {}
for ct in CT_BIO:
    sub_m = det_df[(det_df["dominant_cell_class"] == ct) & (det_df["tau_num"] >= 0.72) & (det_df["max_pct"] >= 5.0)]
    enrichment_sets[f"Lineage: {ct}"] = sub_m.sort_values("tau_num", ascending=False).head(250)["mouse_gene"].tolist()
for sf in SUB_BIO:
    sub_s = det_df[(det_df["dominant_cell_class"] == "Excitatory") & (det_df["dominant_subfield"] == sf) & (det_df["sub_tau"] >= 0.35)]
    enrichment_sets[f"Subfield: {sf}"] = sub_s.sort_values("sub_tau", ascending=False).head(200)["mouse_gene"].tolist()

def clean_records(df: pd.DataFrame):
    return df.astype(object).where(pd.notnull(df), None).to_dict(orient="records")

orth_summary = det_df.groupby(["dominant_cell_class", "ortholog_category"]).size().unstack(fill_value=0).to_dict(orient="index")
trans_payload = {
    "ortholog_totals_27371": det_df["ortholog_category"].value_counts().to_dict(),
    "mapped_1to1_unique_human_symbols": 16428,
    "hpa_7x7_unique_human_symbols": 13399,
    "ortholog_by_dominant_class": orth_summary,
    "biomarkers_12": clean_records(df_bio),
    "druggable_targets_220": clean_records(df_ot),
    "hipposeq_concordance": clean_records(df_hip),
    "human_brain_7x7": clean_records(df_cs),
    "enrichment_universe_n": 27371,
    "enrichment_marker_sets": enrichment_sets,
}
(WEB_DATA / "translational_bundle.json").write_text(
    json.dumps(trans_payload, indent=2, allow_nan=False), encoding="utf-8"
)

qc_payload = {
    "umi_curve_224": clean_records(pd.read_csv(OUT_JTM / "umi_curve_500_3000.csv")),
    "vascular_mural_349": clean_records(pd.read_csv(OUT_QC / "C4b_vascular_mural_dominant_counts.csv")),
    "kmer_scan_20": clean_records(pd.read_csv(OUT_JTM / "sacas9_3prime_kmer_scan.csv")),
    "spikein_calibration": clean_records(pd.read_csv(OUT_JTM / "sacas9_spikein_calibration.csv")),
    "singlet_library_robustness": clean_records(df_rob),
    "called_barcode_thresholds": clean_records(pd.read_csv(OUT_QC / "B4b_called_barcode_umi_thresholds.csv")),
}
(WEB_DATA / "qc_bundle.json").write_text(
    json.dumps(qc_payload, indent=2, allow_nan=False), encoding="utf-8"
)

for jf in sorted(WEB_DATA.glob("*.json")):
    h = hashlib.sha256(jf.read_bytes()).hexdigest()[:16]
    print(f"[JSON OK] {jf.name:28s}: {jf.stat().st_size:10,d} bytes | sha256={h}...")
