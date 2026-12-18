# -*- coding: utf-8 -*-
"""
49_build_bmc_genomics_v6.py
-----------------------------------------------------------------
Portable, deterministic builder for the BMC Genomics Database article
(v6.2 - TBI-HippoAtlas, post-dual-audit) submission package:
  - manuscript_bmc_genomics_v6_CLEAN.docx (continuous line numbers + page numbers)
  - manuscript_bmc_genomics_v6_MARKED.docx (continuous line numbers + page numbers)
  - manuscript_bmc_genomics_v6_ZH_Review_HIGHLIGHTED.docx (1-to-1 paragraph & legend parity)
  - Cover_letter_BMC_Genomics.docx
  - UNSIGNED_DRAFT_Waiver_Support_Letter_Prof_Gang_Xin_BMC_Genomics.docx
    (SUMC bilingual red-header single-page A4 format, strictly unsigned, 0 embedded media)
  - Table1_tbi_atlas_comparison.docx (and byte-identical copy in tables/)
  - Additional_file_1_Supplementary_Figures_S1_to_S3.docx & .pdf
    (same-page figure + caption, lossless >= 300 DPI embedded raster images)
  - Additional_file_2_Supplementary_Tables_S1_to_S8.xlsx (and byte-identical copy in
    supplementary_tables/; all 13 worksheets built directly from primary 03_results CSVs)
  - figures/Figure1..5.{png,jpg,pdf} & supplementary_figures/FigureS1..S3.{png,pdf}
    calibrated strictly to <= 170.00 mm double-column print width (>= 618 DPI, 0 resampling)
  - Dynamically computed MANUSCRIPT_STATE.json & numbers_ledger.csv (N01-N28 + SHA-256)
  - 00_README_BMC_Genomics_v6.md
"""
from __future__ import annotations
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn


def _safe_exists(p: Path) -> bool:
    """Skips broken NTFS/POSIX symlinks safely without probing dead mount points."""
    try:
        if (os.path.islink(p) or getattr(os.path, 'isjunction', lambda x: False)(p)) and not os.path.exists(p):
            return False
        return p.exists()
    except OSError:
        return False


def _resolve_paths():
    """Portable relative path discovery without hardcoded personal or machine paths."""
    script_dir = Path(__file__).resolve().parent
    p1 = script_dir.parent
    p2 = p1.parent
    p3 = p2.parent

    env_base = os.environ.get("TBI_HIPPOATLAS_BASE")
    if env_base:
        base = Path(env_base).resolve()
    elif _safe_exists(p1 / "manuscript" / "bmc_genomics_v6_content.py"):
        base = p1
    elif _safe_exists(p1 / "manuscript_sources" / "bmc_genomics_v6_content.py"):
        base = p3 if (_safe_exists(p3 / "web_atlas") or _safe_exists(p2 / "03_results")) else p1
    else:
        base = p1

    ms_src = None
    for cand_ms in [
        base / "manuscript_sources",
        base / "manuscript",
        p1 / "manuscript_sources",
        p1 / "manuscript",
    ]:
        if not os.path.islink(cand_ms) and _safe_exists(cand_ms / "bmc_genomics_v6_content.py"):
            ms_src = cand_ms
            break
    if ms_src is None:
        for sub in sorted(base.glob("_cloud_handoff_*/02_code/manuscript_sources")):
            if _safe_exists(sub / "bmc_genomics_v6_content.py"):
                ms_src = sub
                break
    if ms_src is None:
        raise FileNotFoundError("Cannot locate bmc_genomics_v6_content.py relative to script directory.")

    res_dir = None
    env_res = os.environ.get("TBI_HIPPOATLAS_RESULTS_DIR")
    res_candidates = ([Path(env_res).resolve()] if env_res else []) + [
        p2 / "recomputed_results",
        base / "recomputed_results",
        p2 / "03_results",
        base / "03_results",
    ]
    for sub in sorted(base.glob("_cloud_handoff_*/03_results")):
        res_candidates.append(sub)
    for rc in res_candidates:
        if not os.path.islink(rc) and _safe_exists(rc / "qc_tables" / "B4_sequencing_metrics.csv"):
            res_dir = rc
            break
    if res_dir is None:
        raise FileNotFoundError("Cannot locate primary 03_results / recomputed_results CSV directory.")

    asset_roots = [
        p2 / "downloads",
        base / "downloads",
        base / "submission_cmn_v5",
        p2 / "01_submission_cmn_v5",
    ]
    for sub in sorted(base.glob("_cloud_handoff_*/01_submission_cmn_v5")):
        asset_roots.append(sub)

    v6_fig_roots = [base / "submission_bmc_genomics_v6"] + asset_roots

    def _find_first(rel_candidates, roots=None):
        for rt in (roots or asset_roots):
            if os.path.islink(rt) and not _safe_exists(rt):
                continue
            for rel in rel_candidates:
                cand = rt / rel
                if _safe_exists(cand):
                    return cand
        return Path(rel_candidates[0])

    ref_ms = _find_first(["manuscript_cmn_v5_CLEAN.docx"])
    ref_cl = _find_first(["Cover_letter_CMN.docx"])
    src_t1 = _find_first(["Table1_tbi_atlas_comparison.docx", "tables/Table1_tbi_atlas_comparison.docx"], roots=v6_fig_roots)
    src_fig = _find_first(["Figure1_workflow_architecture.png", "figures/Figure1_workflow_architecture.png"], roots=v6_fig_roots).parent
    src_sup = _find_first([
        "supplementary_figures/FigureS1_library_qc.png",
        "Supplementary_Figure_1_library_qc.png",
        "supplementary_figures/Supplementary_Figure_1_library_qc.png",
    ], roots=v6_fig_roots).parent
    return base, ms_src, res_dir, ref_ms, ref_cl, src_t1, src_fig, src_sup


BASE, MS_SRC_DIR, RES_DIR, REF_DOC_MS, REF_DOC_CL, SRC_TABLE1, SRC_FIG_DIR, SRC_SUPP_DIR = _resolve_paths()
sys.path.insert(0, str(MS_SRC_DIR))
import bmc_genomics_v6_content as C  # noqa: E402

try:
    import bmc_genomics_v6_zh_review_content as ZH_C  # type: ignore # noqa: E402
except ImportError:
    ZH_C = None

SUB_DIR = BASE / "submission_bmc_genomics_v6"
for d in (
    SUB_DIR,
    SUB_DIR / "figures",
    SUB_DIR / "supplementary_figures",
    SUB_DIR / "tables",
    SUB_DIR / "supplementary_tables",
):
    d.mkdir(parents=True, exist_ok=True)

# Note: "et al." is upright per BioMed Central Vancouver style.
# Murine/human gene symbols and Latin species/phrases are italicized.
ITALIC_TOKENS = sorted([
    "Tgfbr1", "Slc17a7", "Satb2", "Gad1", "Gad2", "Aqp4", "Gfap", "Slc1a3",
    "Plp1", "Mbp", "Mog", "Pdgfra", "Csf1r", "Hexb", "Pdgfrb", "Rgs5", "Vtn",
    "Kcnj8", "Abcc9", "Notch3", "Anpep", "Col1a1", "Col1a2", "Dcn", "Lum",
    "Flt1", "Cldn5", "Pecam1", "Slco1a4", "Ly6c1", "Acta2", "Myh11", "Tagln",
    "Prox1", "C1ql2", "Gabra6", "Grik4", "Car12", "Amigo2", "Rgs14", "Wfs1",
    "Fibcd1", "Pou3f1", "Uchl1", "Nefl", "Mapt", "S100b", "Eno2", "Aldoc",
    "Fabp7", "Chil1", "Trem2", "Nefh", "Grin2a", "Grin2b", "Gabrb3", "Cacna2d1",
    "Gabrg3", "Pde10a", "Erbb4", "Pde4b", "S1pr1", "Fgfr3", "Pla2g7", "Itgb5",
    "Cspg4", "Grm5", "Sv2a", "Gabra5", "Slc1a2", "Gabbr2", "Ednra", "NeuroD1",
    "Staphylococcus aureus", "Angelica sinensis",
    "in vitro", "in vivo", "ex vivo", "de novo", "ad libitum", "BMC Genomics",
], key=len, reverse=True)

# Priority order:
# 1. URLs / domains & verbatim library IDs (upright, never split or mutated)
# 2. Explicit <i>...</i> italic spans (e.g. human <i>CHI3L1</i>, <i>S100B</i>, <i>MAPT</i>)
# 3. Scientific notation 10^exponent
# 4. Gene / species / Latin tokens (permitted adjacent to '-', '/', '+' such as non-Tgfbr1-targeted, Pdgfra+/Cspg4+)
TOKEN_RE = re.compile(
    r"(https?://[^\s)\]>]+|sjt503\.github\.io/TBI-HippoAtlas|hipposeq\.janelia\.org"
    r"|CCI_TGFbetaR1_KO|TBI-HippoAtlas"
    r"|<i>[^<]+</i>"
    r"|(?<![A-Za-z0-9])10\^[+-]?\d+"
    r"|(?<![A-Za-z0-9_])(?:"
    + "|".join(re.escape(t) for t in ITALIC_TOKENS)
    + r")(?![A-Za-z0-9_]))"
)

PROTECT_UNICODE_RE = re.compile(
    r"(https?://[^\s)\]>]+|sjt503\.github\.io/TBI-HippoAtlas|CCI_TGFbetaR1_KO"
    r"|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,})"
)

AVAIL_PREFIXES = (
    "Project name:",
    "Project home page:",
    "Archived version:",
    "Operating system(s):",
    "Programming language:",
    "Other requirements:",
    "License:",
    "Any restrictions to use by non-academics:",
)


def clean_unicode(s: str) -> str:
    """Applies typographic conversions while protecting CCI_TGFbetaR1_KO, URLs, and emails."""
    protected: list[str] = []

    def _stash(m: re.Match) -> str:
        idx = len(protected)
        protected.append(m.group(0))
        return f"\x00PROT{idx}\x00"

    s = PROTECT_UNICODE_RE.sub(_stash, s)
    s = re.sub(r"(?<=[/\s0-9~≈])uL\b", "μL", s)
    s = re.sub(r"(\d)-um\b", r"\1-μm", s)
    s = re.sub(r"(\d)\s*x\s*10\^", r"\1 × 10^", s)
    s = re.sub(r"\b7\s*x\s*7\b", "7 × 7", s)
    s = re.sub(r"\b7x7\b", "7 × 7", s)
    s = (
        s.replace(" <= ", " ≤ ")
        .replace(" >= ", " ≥ ")
        .replace("(<=", "(≤")
        .replace("(>=", "(≥")
        .replace("（<=", "（≤")
        .replace("（>=", "（≥")
        .replace("<= ", "≤ ")
        .replace(">= ", "≥ ")
        .replace("2 x 150 bp", "2 × 150 bp")
        .replace("sites x forward", "sites × forward")
        .replace("τ x ln", "τ × ln")
        .replace("PPARgamma", "PPARγ")
        .replace("TGF-beta", "TGF-β")
        .replace("TGFbeta", "TGFβ")
        .replace("NF-kappaB", "NF-κB")
        .replace("Massague", "Massagué")
        .replace("Ozturk", "Öztürk")
    )
    for idx, orig in enumerate(protected):
        s = s.replace(f"\x00PROT{idx}\x00", orig)
    return s


def add_rich_runs(
    p,
    text: str,
    highlight: bool = False,
    bold_all: bool = False,
    east_asia: str | None = None,
    font_size_pt: float | None = None,
) -> None:
    text = clean_unicode(text)
    pos = 0

    def _style_run(r, is_bold: bool, is_italic: bool = False, is_sup: bool = False):
        r.font.name = "Times New Roman"
        if font_size_pt is not None:
            r.font.size = Pt(font_size_pt)
        if east_asia:
            rPr = r._element.get_or_add_rPr()
            rFonts = rPr.find(qn("w:rFonts"))
            if rFonts is None:
                rFonts = OxmlElement("w:rFonts")
                rPr.insert(0, rFonts)
            rFonts.set(qn("w:eastAsia"), east_asia)
        r.bold = is_bold
        r.italic = is_italic
        r.font.superscript = is_sup
        if highlight:
            r.font.highlight_color = WD_COLOR_INDEX.YELLOW

    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            r0 = p.add_run(text[pos:m.start()])
            _style_run(r0, bold_all)
        tok = m.group(1)
        if (
            tok.startswith("http://")
            or tok.startswith("https://")
            or tok in ("CCI_TGFbetaR1_KO", "TBI-HippoAtlas", "sjt503.github.io/TBI-HippoAtlas", "hipposeq.janelia.org")
        ):
            ru = p.add_run(tok)
            _style_run(ru, bold_all, is_italic=False)
        elif tok.startswith("<i>") and tok.endswith("</i>"):
            ri = p.add_run(tok[3:-4])
            _style_run(ri, bold_all, is_italic=True)
        elif tok.startswith("10^"):
            exp_str = tok[3:].replace("-", "−")
            rb = p.add_run("10")
            _style_run(rb, bold_all)
            rexp = p.add_run(exp_str)
            _style_run(rexp, bold_all, is_sup=True)
        else:
            ri = p.add_run(tok)
            _style_run(ri, bold_all, is_italic=True)
        pos = m.end()
    if pos < len(text):
        rt = p.add_run(text[pos:])
        _style_run(rt, bold_all)


def lock_para(p, line_spacing: float = 2.0, align=WD_ALIGN_PARAGRAPH.JUSTIFY) -> None:
    p.paragraph_format.line_spacing = line_spacing
    p.paragraph_format.alignment = align
    for r in p.runs:
        r.font.name = "Times New Roman"


def new_clean_doc(ref_path: Path) -> Document:
    doc = Document(ref_path) if _safe_exists(ref_path) else Document()
    for p in list(doc.paragraphs):
        p._element.getparent().remove(p._element)
    for t in list(doc.tables):
        t._element.getparent().remove(t._element)
    return doc


def _apply_line_and_page_numbers(doc: Document) -> None:
    """Adds continuous line numbering and centered footer page numbers for peer review."""
    for section in doc.sections:
        sectPr = section._sectPr
        for old_ln in sectPr.findall(qn("w:lnNumType")):
            sectPr.remove(old_ln)
        ln_el = OxmlElement("w:lnNumType")
        ln_el.set(qn("w:countBy"), "1")
        ln_el.set(qn("w:restart"), "continuous")
        sectPr.append(ln_el)

        section.different_first_page_header_footer = False
        footer = section.footer
        footer.is_linked_to_previous = False
        for fp in list(footer.paragraphs):
            fp._element.getparent().remove(fp._element)
        p_f = footer.add_paragraph()
        p_f.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r_pre = p_f.add_run("Page ")
        r_pre.font.name = "Times New Roman"
        r_pre.font.size = Pt(10)
        fld = OxmlElement("w:fldSimple")
        fld.set(qn("w:instr"), "PAGE")
        p_f._p.append(fld)


def add_styled_para(
    doc: Document,
    style_candidates,
    text: str = "",
    highlight: bool = False,
    bold_prefix: str = "",
    line_spacing: float = 2.0,
    align=WD_ALIGN_PARAGRAPH.JUSTIFY,
) -> object:
    avail = {s.name for s in doc.styles}
    st = next((s for s in style_candidates if s in avail), None)
    p = doc.add_paragraph(style=st) if st else doc.add_paragraph()
    if bold_prefix:
        rb = p.add_run(clean_unicode(bold_prefix))
        rb.bold = True
        rb.font.name = "Times New Roman"
        if highlight:
            rb.font.highlight_color = WD_COLOR_INDEX.YELLOW
    if text:
        add_rich_runs(p, text, highlight=highlight)
    lock_para(p, line_spacing=line_spacing, align=align)
    return p


def format_vancouver_ref(doc: Document, ref_line: str, highlight: bool = False) -> None:
    p = add_styled_para(doc, ["Compact", "Body Text", "Normal"])
    cl = clean_unicode(ref_line)
    m = re.match(r"^(\d+\.\s+.+?\.\s+.+?\.\s+)([A-Za-z0-9 \(\)&]+?\.)(\s+(?:19|20)\d{2};.+)$", cl)
    if not m:
        add_rich_runs(p, cl, highlight=highlight)
        lock_para(p)
        return
    pre, jnl, post = m.group(1), m.group(2), m.group(3)
    add_rich_runs(p, pre, highlight=highlight)
    rj = p.add_run(jnl)
    rj.italic = True
    rj.font.name = "Times New Roman"
    if highlight:
        rj.font.highlight_color = WD_COLOR_INDEX.YELLOW
    rpost = p.add_run(post)
    rpost.font.name = "Times New Roman"
    if highlight:
        rpost.font.highlight_color = WD_COLOR_INDEX.YELLOW
    lock_para(p)


def build_main_manuscript(out_path: Path, is_marked: bool) -> None:
    doc = new_clean_doc(REF_DOC_MS)

    # 1. Title
    p_ttl = add_styled_para(doc, ["Heading 1"], align=WD_ALIGN_PARAGRAPH.LEFT)
    add_rich_runs(p_ttl, C.LOCKED_TITLE, highlight=is_marked, bold_all=True)
    lock_para(p_ttl, align=WD_ALIGN_PARAGRAPH.LEFT)

    # 2. Authors
    p_au = add_styled_para(doc, ["First Paragraph", "Body Text", "Normal"], align=WD_ALIGN_PARAGRAPH.LEFT)
    for name_part, aff_num, is_corr, is_bold in C.AUTHORS_LINE:
        rn = p_au.add_run(name_part)
        rn.bold = is_bold
        rn.font.name = "Times New Roman"
        rs = p_au.add_run(aff_num + ("*" if is_corr else ""))
        rs.bold = is_bold
        rs.font.superscript = True
        rs.font.name = "Times New Roman"
    lock_para(p_au, align=WD_ALIGN_PARAGRAPH.LEFT)

    # 3. Affiliations
    for aff in C.AFFILIATIONS:
        if aff[0] in ("1", "2") and aff[1] == " ":
            pa = add_styled_para(doc, ["Body Text", "Normal"], align=WD_ALIGN_PARAGRAPH.LEFT)
            rs = pa.add_run(aff[0])
            rs.font.superscript = True
            rs.font.name = "Times New Roman"
            add_rich_runs(pa, aff[2:], highlight=False)
            lock_para(pa, align=WD_ALIGN_PARAGRAPH.LEFT)
        else:
            add_styled_para(doc, ["Body Text", "Normal"], aff, highlight=False, align=WD_ALIGN_PARAGRAPH.LEFT)

    # 4. Structured BMC Abstract (<= 250w) + Keywords
    add_styled_para(doc, ["Heading 2"], "Abstract", highlight=False, align=WD_ALIGN_PARAGRAPH.LEFT)
    for b_pref, sec_txt in C.ABSTRACT_SECTIONS:
        add_styled_para(doc, ["Body Text", "Normal"], sec_txt, highlight=is_marked, bold_prefix=b_pref)
    add_styled_para(doc, ["Body Text", "Normal"], C.KEYWORDS[len("Keywords: "):], highlight=is_marked, bold_prefix="Keywords: ")

    # 5. BMC Genomics Database Article Body + Availability and requirements + Abbreviations + Declarations
    for kind, txt in C.BODY_BLOCKS:
        if kind == "H2":
            hl_h2 = is_marked and txt in ("Construction and content", "Utility and discussion", "Availability and requirements", "Abbreviations")
            add_styled_para(doc, ["Heading 2"], txt, highlight=hl_h2, align=WD_ALIGN_PARAGRAPH.LEFT)
        elif kind == "H3":
            hl_h3 = is_marked and any(k in txt for k in ("Database architecture", "UMI scaling", "reuse guidance"))
            add_styled_para(doc, ["Heading 3"], txt, highlight=hl_h3, align=WD_ALIGN_PARAGRAPH.LEFT)
        elif txt.startswith("Project name:"):
            for line in txt.split("\n"):
                pref_hit = next((pf for pf in AVAIL_PREFIXES if line.startswith(pf)), "")
                if pref_hit:
                    add_styled_para(doc, ["Body Text", "Normal"], line[len(pref_hit):], highlight=is_marked, bold_prefix=pref_hit, align=WD_ALIGN_PARAGRAPH.LEFT)
                else:
                    add_styled_para(doc, ["Body Text", "Normal"], line, highlight=is_marked, align=WD_ALIGN_PARAGRAPH.LEFT)
        else:
            hl = is_marked and any(k in txt for k in (
                "two-tier resource", "491,994,252", "anchor-excluded",
                "incomplete nonsense-mediated decay", "non-Tgfbr1-targeted",
                "pan-macroglial", "20.22% versus 6.62%",
            ))
            add_styled_para(doc, ["Body Text", "Normal"], txt, highlight=hl)

    # 6. Monotonic BMC Vancouver References [1..57]
    add_styled_para(doc, ["Heading 2"], "References", highlight=False, align=WD_ALIGN_PARAGRAPH.LEFT)
    for rline in C.REFERENCES_57:
        hl_ref = is_marked and ("s12864-" in rline)
        format_vancouver_ref(doc, rline, highlight=hl_ref)

    # 7. Figure Legends & Supplementary Information
    add_styled_para(doc, ["Heading 2"], "Figure Legends", highlight=False, align=WD_ALIGN_PARAGRAPH.LEFT)
    for leg in C.MAIN_FIGURE_LEGENDS:
        m_l = re.match(r"^(Figure \d+\.\s+[^.]+\.)\s*(.*)$", leg)
        hl_leg = is_marked and ("anchor-excluded" in leg or "dominant excitatory subfield" in leg or "486–517 million" in leg)
        if m_l:
            add_styled_para(doc, ["Compact", "Body Text", "Normal"], " " + m_l.group(2), highlight=hl_leg, bold_prefix=m_l.group(1))
        else:
            add_styled_para(doc, ["Compact", "Body Text", "Normal"], leg, highlight=hl_leg)

    add_styled_para(doc, ["Heading 2"], "Supplementary Information", highlight=False, align=WD_ALIGN_PARAGRAPH.LEFT)
    for sleg in C.SUPP_LEGENDS:
        m_s = re.match(r"^(Additional file \d+(?:\s*\([^)]+\))?:\s*(?:Figure S\d+\.|Table S\d+\.)?)\s*(.*)$", sleg)
        if m_s and m_s.group(1):
            add_styled_para(doc, ["Compact", "Body Text", "Normal"], " " + m_s.group(2), highlight=is_marked, bold_prefix=m_s.group(1))
        else:
            add_styled_para(doc, ["Compact", "Body Text", "Normal"], sleg, highlight=is_marked)

    _apply_line_and_page_numbers(doc)
    doc.save(out_path)
    print(f"[OK] Saved {out_path.name} ({out_path.stat().st_size:,} bytes)")


def build_chinese_review_manuscript(out_path: Path) -> None:
    if ZH_C is None:
        print("[SKIP] bmc_genomics_v6_zh_review_content.py not present; skipping internal Chinese review DOCX.")
        return
    doc = new_clean_doc(REF_DOC_MS)

    def _add_zh_para(style_candidates, segs, bold_prefix: str = "", prefix_hl: bool = False, bold_all: bool = False, align=WD_ALIGN_PARAGRAPH.JUSTIFY):
        avail = {s.name for s in doc.styles}
        st = next((s for s in style_candidates if s in avail), None)
        p = doc.add_paragraph(style=st) if st else doc.add_paragraph()
        if bold_prefix:
            rp = p.add_run(clean_unicode(bold_prefix))
            rp.font.name = "Times New Roman"
            rPr = rp._element.get_or_add_rPr()
            rFonts = rPr.find(qn("w:rFonts"))
            if rFonts is None:
                rFonts = OxmlElement("w:rFonts")
                rPr.insert(0, rFonts)
            rFonts.set(qn("w:eastAsia"), "SimSun")
            rp.bold = True
            if prefix_hl:
                rp.font.highlight_color = WD_COLOR_INDEX.YELLOW
        for txt, hl in segs:
            add_rich_runs(p, txt, highlight=hl, bold_all=bold_all, east_asia="SimSun")
        p.paragraph_format.line_spacing = 2.0
        p.paragraph_format.alignment = align
        return p

    _add_zh_para(["Heading 1"], ZH_C.ZH_TITLE_SEGS, bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)

    p_au = _add_zh_para(["First Paragraph", "Body Text", "Normal"], [], align=WD_ALIGN_PARAGRAPH.LEFT)
    for nm, aff, is_corr, is_b, hl in ZH_C.ZH_AUTHORS:
        rn = p_au.add_run(nm)
        rn.font.name = "Times New Roman"
        rn.bold = is_b
        if hl:
            rn.font.highlight_color = WD_COLOR_INDEX.YELLOW
        rs = p_au.add_run(aff + ("*" if is_corr else ""))
        rs.font.name = "Times New Roman"
        rs.bold = is_b
        rs.font.superscript = True

    for sup_id, segs in ZH_C.ZH_AFFILIATIONS:
        pa = _add_zh_para(["Body Text", "Normal"], [], align=WD_ALIGN_PARAGRAPH.LEFT)
        if sup_id:
            rs = pa.add_run(sup_id)
            rs.font.name = "Times New Roman"
            rs.font.superscript = True
        for txt, hl in segs:
            add_rich_runs(pa, txt, highlight=hl, east_asia="SimSun")

    _add_zh_para(["Heading 2"], [("摘要（Abstract）", True)], bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
    for pref, pref_hl, segs in ZH_C.ZH_ABSTRACT:
        _add_zh_para(["Body Text", "Normal"], segs, bold_prefix=pref, prefix_hl=pref_hl)
    kw_pref, kw_hl, kw_segs = ZH_C.ZH_KEYWORDS
    _add_zh_para(["Body Text", "Normal"], kw_segs, bold_prefix=kw_pref, prefix_hl=kw_hl)

    for kind, segs in ZH_C.ZH_BODY:
        if kind == "H2":
            _add_zh_para(["Heading 2"], segs, bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
        elif kind == "H3":
            _add_zh_para(["Heading 3"], segs, bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
        else:
            _add_zh_para(["Body Text", "Normal"], segs)

    _add_zh_para(["Heading 2"], [("参考文献（References 1–57，与英文稿逐号对应）", False)], bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
    for rline in C.REFERENCES_57:
        format_vancouver_ref(doc, rline, highlight=("s12864-" in rline))

    if hasattr(ZH_C, "ZH_MAIN_FIGURE_LEGENDS"):
        _add_zh_para(["Heading 2"], [("图注（Figure Legends）", False)], bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
        for pref, body_t, hl in ZH_C.ZH_MAIN_FIGURE_LEGENDS:
            _add_zh_para(["Compact", "Body Text", "Normal"], [(" " + body_t, hl)], bold_prefix=pref, prefix_hl=hl)

    if hasattr(ZH_C, "ZH_SUPP_LEGENDS"):
        _add_zh_para(["Heading 2"], [("补充材料（Supplementary Information）", True)], bold_all=True, align=WD_ALIGN_PARAGRAPH.LEFT)
        for pref, body_t, hl in ZH_C.ZH_SUPP_LEGENDS:
            _add_zh_para(["Compact", "Body Text", "Normal"], [(" " + body_t.lstrip(), hl)], bold_prefix=pref, prefix_hl=hl)

    doc.save(out_path)
    print(f"[OK] Saved Chinese Review DOCX -> {out_path.name} ({out_path.stat().st_size:,} bytes)")


def calibrate_figures_to_170mm() -> None:
    """Calibrates all 5 Main Figures and 3 Supplementary Figures strictly to <= 170.00 mm
    double-column physical print width (>= 618 DPI, 0 pixel resampling loss) and exports PNG, JPG, and PDF."""
    TARGET_W_MM = 170.0
    TARGET_W_IN = TARGET_W_MM / 25.4

    main_names = [
        "Figure1_workflow_architecture",
        "Figure2_hippocampal_atlas",
        "Figure3_translational_landscape",
        "Figure4_qc_and_capture_benchmarks",
        "Figure5_web_portal",
    ]
    for stem in main_names:
        src_png = SRC_FIG_DIR / f"{stem}.png"
        im = Image.open(src_png)
        dpi_int = int(math.ceil(im.width / TARGET_W_IN))
        out_png = SUB_DIR / "figures" / f"{stem}.png"
        out_jpg = SUB_DIR / "figures" / f"{stem}.jpg"
        out_pdf = SUB_DIR / "figures" / f"{stem}.pdf"
        im.save(out_png, dpi=(dpi_int, dpi_int))
        im_rgb = im.convert("RGB")
        im_rgb.save(out_jpg, quality=96, subsampling=0, dpi=(dpi_int, dpi_int))
        im_rgb.save(out_pdf, "PDF", resolution=float(dpi_int))
        w_mm = (im.width / dpi_int) * 25.4
        h_mm = (im.height / dpi_int) * 25.4
        print(f"  [FIG] {stem}: {im.width}x{im.height}px @ {dpi_int} DPI -> {w_mm:.2f} x {h_mm:.2f} mm")

    supp_pairs = [
        ("Supplementary_Figure_1_library_qc", "FigureS1_library_qc"),
        ("Supplementary_Figure_2_tsne_and_multiplets", "FigureS2_tsne_and_multiplets"),
        ("Supplementary_Figure_3_tgfbr1_and_vascular", "FigureS3_tgfbr1_and_vascular"),
    ]
    for src_stem, dst_stem in supp_pairs:
        src_png = SRC_SUPP_DIR / f"{src_stem}.png"
        if not src_png.exists():
            src_png = SRC_SUPP_DIR / f"{dst_stem}.png"
        im = Image.open(src_png)
        dpi_int = int(math.ceil(im.width / TARGET_W_IN))
        out_png = SUB_DIR / "supplementary_figures" / f"{dst_stem}.png"
        out_pdf = SUB_DIR / "supplementary_figures" / f"{dst_stem}.pdf"
        im.save(out_png, dpi=(dpi_int, dpi_int))
        im.convert("RGB").save(out_pdf, "PDF", resolution=float(dpi_int))
        w_mm = (im.width / dpi_int) * 25.4
        h_mm = (im.height / dpi_int) * 25.4
        print(f"  [SUPP] {dst_stem}: {im.width}x{im.height}px @ {dpi_int} DPI -> {w_mm:.2f} x {h_mm:.2f} mm")


def _set_row_xml_props(row, is_header: bool = False) -> None:
    trPr = row._tr.get_or_add_trPr()
    if trPr.find(qn("w:cantSplit")) is None:
        trPr.append(OxmlElement("w:cantSplit"))
    if is_header and trPr.find(qn("w:tblHeader")) is None:
        trPr.append(OxmlElement("w:tblHeader"))


def _build_all_13_supplementary_sheets_from_csvs(out_xlsx: Path) -> None:
    """Builds all 13 worksheets of Additional_file_2 directly from verified 03_results CSVs."""
    qc_dir = RES_DIR / "qc_tables"
    jtm_dir = RES_DIR / "jtm_v4"

    # Sheet 1: Table_S1_Seq_Library_QC (merging B4 + B1_per_group_qc + B4b + B1b)
    b4 = pd.read_csv(qc_dir / "B4_sequencing_metrics.csv")
    b1_qc = pd.read_csv(qc_dir / "B1_per_group_qc.csv")
    b4b = pd.read_csv(qc_dir / "B4b_called_barcode_umi_thresholds.csv")
    b1b = pd.read_csv(qc_dir / "B1b_postqc_distributional_and_stratified_decontx.csv")

    b4_all = pd.DataFrame([{
        "Group": "All",
        "Estimated_cells_preQC": int(b4["Estimated_cells_preQC"].sum()),
        "Number_of_reads": int(b4["Number_of_reads"].sum()),
        "Mean_reads_per_cell": round(float(b4["Number_of_reads"].sum() / b4["Estimated_cells_preQC"].sum()), 1),
        "Valid_barcodes_pct": np.nan,
        "Sequencing_saturation_pct": np.nan,
        "Q30_barcode_pct": np.nan,
        "Q30_RNA_read_pct": np.nan,
        "Q30_UMI_pct": np.nan,
        "Reads_mapped_genome_pct": np.nan,
        "Reads_conf_genome_pct": np.nan,
        "Reads_conf_intronic_pct": np.nan,
        "Reads_conf_exonic_pct": np.nan,
        "Reads_conf_transcriptome_pct": np.nan,
        "Fraction_reads_in_cells_pct": np.nan,
        "Total_genes_detected": 27371,
        "Median_genes_per_cell_CR": np.nan,
        "Median_UMI_per_cell_CR": np.nan,
    }])
    b4_full = pd.concat([b4, b4_all], ignore_index=True)
    min_umi_map = b4b.groupby("Library")["Called_Min_UMI"].first().to_dict()
    min_umi_map["All"] = int(b4b["Called_Min_UMI"].min())

    b1b_all = b1b[b1b["CellClass"] == "All_Nuclei"].set_index("Library")
    s1 = pd.merge(b4_full, b1_qc, on="Group", how="inner")
    s1["Called_Min_UMI"] = s1["Group"].map(min_umi_map)
    for col_add in ["Genes_Min", "Genes_Max", "Genes_SD", "Genes_IQR", "UMI_SD", "UMI_IQR", "Mt_LT5_Nuclei", "Mt_LT5_Pct"]:
        s1[col_add] = s1["Group"].map(b1b_all[col_add].to_dict())

    # Sheet 2: Table_S2_Lineage_Counts (from B1_celltype_composition.csv)
    b1_comp = pd.read_csv(qc_dir / "B1_celltype_composition.csv").rename(columns={"Pericyte": "Vascular/Mural"})
    ct_rows_order = ["Excitatory", "Oligodendrocytes", "Inhibitory", "Microglia", "Astrocytes", "OPCs", "Vascular/Mural"]
    comp_map = b1_comp.set_index("Group")
    s2_records = []
    for ct in ct_rows_order:
        v_sh = int(comp_map.loc["Sham", ct])
        v_sc = int(comp_map.loc["CCI_Scr", ct])
        v_ko = int(comp_map.loc["CCI_TGFbetaR1_KO", ct])
        s2_records.append({
            "Cell_Class": ct,
            "Sham": v_sh,
            "CCI_Scr": v_sc,
            "CCI_TGFbetaR1_KO": v_ko,
            "Total": v_sh + v_sc + v_ko,
        })
    s2_records.append({
        "Cell_Class": "Total",
        "Sham": sum(r["Sham"] for r in s2_records),
        "CCI_Scr": sum(r["CCI_Scr"] for r in s2_records),
        "CCI_TGFbetaR1_KO": sum(r["CCI_TGFbetaR1_KO"] for r in s2_records),
        "Total": sum(r["Total"] for r in s2_records),
    })
    s2 = pd.DataFrame(s2_records)

    # Sheet 3: Table_S2b_Vascular_349
    s2b = pd.read_csv(qc_dir / "C4b_vascular_mural_dominant_counts.csv")
    # Sheet 4: Table_S2c_SingleR_Confusion
    s2c = pd.read_csv(qc_dir / "B5b_SingleR_confusion_matrix.csv")
    # Sheet 5: Table_S3_Hipposeq_Rho (64 rows: Primary 1148, External 2707, AnchorExcluded 2698, NonTargeted 18223)
    s3 = pd.read_csv(jtm_dir / "hipposeq_external_concordance.csv")
    # Sheet 6: Table_S4_12_Biomarkers
    s4 = pd.read_csv(jtm_dir / "biomarker_transcriptional_origin_12genes.csv")
    # Sheet 7: Table_S5_220_OpenTargets
    s5 = pd.read_csv(jtm_dir / "hippocampal_druggable_targets_opentargets.csv")
    # Sheet 8: Table_S6_UMI_500_3000
    s6 = pd.read_csv(jtm_dir / "umi_curve_500_3000.csv")
    # Sheet 9: Table_S7a_SaCas9_23mer
    s7a = pd.read_csv(jtm_dir / "sacas9_3prime_kmer_scan.csv")
    # Sheet 10: Table_S7b_SpikeIn_Recall
    s7b = pd.read_csv(jtm_dir / "sacas9_spikein_calibration.csv")
    # Sheet 11: Table_S7c_CR_Realignment
    s7c = pd.read_csv(qc_dir / "C1c_construct_realignment_metrics.csv")
    # Sheet 12: Table_S8a_Human_Brain_7x7 (keep exact 50-dps scientific notation strings without float underflow!)
    s8a = pd.read_csv(jtm_dir / "human_brain_7x7_concordance.csv", dtype={"P_value": str, "BH_FDR_q": str})
    # Sheet 13: Table_S8b_Singlet_Lib_Robust (6 overlapping subsets)
    s8b = pd.read_csv(jtm_dir / "robustness_singlet_and_library_sensitivity.csv")

    sheets = [
        ("Table_S1_Seq_Library_QC", s1),
        ("Table_S2_Lineage_Counts", s2),
        ("Table_S2b_Vascular_349", s2b),
        ("Table_S2c_SingleR_Confusion", s2c),
        ("Table_S3_Hipposeq_Rho", s3),
        ("Table_S4_12_Biomarkers", s4),
        ("Table_S5_220_OpenTargets", s5),
        ("Table_S6_UMI_500_3000", s6),
        ("Table_S7a_SaCas9_23mer", s7a),
        ("Table_S7b_SpikeIn_Recall", s7b),
        ("Table_S7c_CR_Realignment", s7c),
        ("Table_S8a_Human_Brain_7x7", s8a),
        ("Table_S8b_Singlet_Lib_Robust", s8b),
    ]
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as xw:
        for sh_name, df_sh in sheets:
            df_sh.to_excel(xw, sheet_name=sh_name, index=False)


def build_table1_and_additional_files() -> None:
    # 1. Update Table 1 (.docx) with primary-paper verified facts (R09), BMC Vancouver [18]-[24],
    #    repeating header (<w:tblHeader/>), non-splitting rows (<w:cantSplit/>), and exact Abbreviations
    t1_doc = Document(SRC_TABLE1)
    TABLE1_ROWS = [
        [
            "Resource / Study",
            "Anatomical Region & Injury Model",
            "Post-Injury Stage",
            "Assay & Dissociation Modality",
            "Quality-Controlled Cells / Nuclei",
            "Adult Neuron Representation & Subfields",
            "Human Translational & QC Reference Layer",
            "Interactive Web Portal & Accession",
        ],
        [
            "TBI-HippoAtlas (Present study)",
            "Ipsilateral adult mouse hippocampus; moderate CCI (Sham [no AAV], CCI_Scr, and astrocytic AAV-CRISPR CCI_TGFbetaR1_KO)",
            "Chronic (30 dpi)",
            "10x Chromium 3' v3 snRNA-seq (iodixanol nuclear isolation; Cell Ranger v7.1.0)",
            "35,047 nuclei across 7 lineages (18,223 non-Tgfbr1-targeted Sham + CCI_Scr core + 16,824 CCI_TGFbetaR1_KO cohort; 32,241 scDblFinder singlets)",
            "65.3% neuronal nuclei (18,131 Excitatory: 11,679 assigned DG/CA3/CA2/CA1 + 6,452 unassigned; 4,739 Inhibitory)",
            "16,458 1:1 ortholog rows (16,428 HGNC symbols; 74.5% [164/220] human brain lineage match); 12 TBI biomarkers; 220 Open Targets v26.09 markers (35 clinical, 25 neurological); UMI & 5.17 x 10^8-read 3' viral-CRISPR benchmarks",
            "Yes (sjt503.github.io/TBI-HippoAtlas); GEO GSE333879; Zenodo 20508985 / 24588468",
        ],
        [
            "CEREBRI (Jha et al., 2024) [18]",
            "Ipsilateral pericontusional cerebral cortex + hippocampus; rCHI, CCI, CCI+HS",
            "Acute to chronic (24 h, 7 d, & 6 mo)",
            "10x Chromium whole-cell scRNA-seq (enzymatic dissociation)",
            "334,376 analyzed cells",
            "Enzymatic whole-cell capture (glia/immune-enriched; hippocampal DG and CA1–CA3 subfields not resolved separately)",
            "Cross-model gene-program & cell-specific target prioritization",
            "CEREBRI explorer; GEO GSE269748",
        ],
        [
            "Dong et al. (2026) [19]",
            "Mouse TBI datasets centered on hippocampal microglia (multi-dataset integration)",
            "Multi-stage post-TBI re-analysis",
            "Integrated public scRNA-seq re-analysis (microglia-focused)",
            "Integrated microglial focus across public TBI datasets",
            "Focused on microglial heterogeneity and crosstalk (no 7-lineage trisynaptic DG/CA3/CA2/CA1 nuclear reference)",
            "Microglial subpopulation & ligand-receptor signatures",
            "No interactive multi-lineage portal",
        ],
        [
            "Zhang et al. (2023) [20]",
            "Adult mouse hippocampus; blast-induced TBI",
            "Acute (48 h post-blast)",
            "10x Chromium snRNA-seq",
            "17,278 post-QC hippocampal nuclei",
            "Acute 48-h non-focal blast hippocampal nuclei (no chronic 30-dpi focal CCI or AAV-CRISPR benchmark)",
            "Acute blast cell-type descriptor (no human fluid-biomarker / Open Targets layer or viral-CRISPR benchmark)",
            "No interactive web portal; GEO GSE230253",
        ],
        [
            "Chen et al. (2026) [21]",
            "Mouse cerebral cortex; cortical stab-wound TBI + NeuroD1 AAV at 3 dpi",
            "Subacute (7 & 14 d post-AAV injection)",
            "10x Chromium whole-cell scRNA-seq",
            "Cortical stab-wound & reprogramming single cells",
            "Whole-cell cortical profiling (no hippocampal DG/CA3/CA2/CA1 subfields or chronic 30-dpi nuclear atlas)",
            "NeuroD1 gene-therapy cortical dataset descriptor",
            "No interactive hippocampal database",
        ],
        [
            "Hipposeq (Cembrowski et al., 2016) [22]",
            "Uninjured transgenic mouse hippocampus (dorsal/ventral DG, CA3, CA2, CA1)",
            "Uninjured baseline only",
            "Purified population bulk RNA-seq",
            "Bulk sorted principal neuron populations",
            "Principal excitatory subfields only (no inhibitory, glial, or vascular single-nucleus resolution)",
            "Baseline mouse subfield lookup (used here for cross-platform validation: ρ = 0.41–0.72 primary; ρ = 0.33–0.62 external)",
            "Yes (hipposeq.janelia.org; GEO GSE74985)",
        ],
        [
            "Thompson et al. (2025) [23]",
            "Post-mortem adult human anterior hippocampus (10 neurotypical adult donors)",
            "Non-traumatic post-mortem baseline",
            "10x Chromium snRNA-seq + Visium spatial transcriptomics",
            "Adult human anterior hippocampal nuclei & spatial domains",
            "Human anterior hippocampal subfields (lacks controlled post-traumatic staging or viral-CRISPR benchmarking)",
            "Human baseline spatial & nuclear reference",
            "Human hippocampal web portal",
        ],
        [
            "Garza et al. (2023) [24]",
            "Resected human pericontusional cerebral cortex (severe acute TBI)",
            "Acute neurosurgical resection",
            "10x Chromium snRNA-seq",
            "Human cortical TBI single nuclei",
            "Cortical neurons & oligodendroglia (no hippocampal DG/CA3/CA2/CA1 subfields or chronic staging)",
            "Human cortical ERV & neuroinflammation signatures",
            "GEO GSE209552",
        ],
    ]

    if t1_doc.tables:
        tbl = t1_doc.tables[0]
        for r_idx, row in enumerate(tbl.rows):
            _set_row_xml_props(row, is_header=(r_idx == 0))
            if r_idx < len(TABLE1_ROWS):
                for c_idx, cell in enumerate(row.cells):
                    for p in list(cell.paragraphs)[1:]:
                        p._element.getparent().remove(p._element)
                    p0 = cell.paragraphs[0]
                    for r in list(p0.runs):
                        p0._p.remove(r._r)
                    p0.paragraph_format.line_spacing = 1.15
                    p0.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
                    add_rich_runs(
                        p0,
                        TABLE1_ROWS[r_idx][c_idx],
                        bold_all=(r_idx == 0 or (r_idx == 1 and c_idx == 0)),
                        font_size_pt=8.5,
                    )

    for p in t1_doc.paragraphs:
        if p.text.strip().startswith("Abbreviations:"):
            for r in list(p.runs):
                p._p.remove(r._r)
            rb = p.add_run("Abbreviations: ")
            rb.bold = True
            rb.font.name = "Times New Roman"
            rb.font.size = Pt(8.5)
            add_rich_runs(
                p,
                "AAV, adeno-associated virus; CA1–CA3, cornu ammonis subfields 1–3; CCI, controlled cortical impact; "
                "DG, dentate gyrus; dpi, days post-injury; ERV, endogenous retrovirus; GEO, Gene Expression Omnibus; "
                "HGNC, HUGO Gene Nomenclature Committee; HS, hemorrhagic shock; QC, quality control; rCHI, repetitive "
                "closed head injury; scRNA-seq, single-cell RNA sequencing; snRNA-seq, single-nucleus RNA sequencing; "
                "TBI, traumatic brain injury; UMI, unique molecular identifier.",
                font_size_pt=8.5,
            )
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT

    out_t1 = SUB_DIR / "tables" / "Table1_tbi_atlas_comparison.docx"
    t1_doc.save(out_t1)
    shutil.copy2(out_t1, SUB_DIR / "Table1_tbi_atlas_comparison.docx")
    print(f"[OK] Saved {out_t1.name} ({out_t1.stat().st_size:,} bytes; mirrored to root)")

    # 2. Build Additional_file_2_Supplementary_Tables_S1_to_S8.xlsx (13 worksheets directly from primary CSVs)
    out_xlsx = SUB_DIR / "supplementary_tables" / "Additional_file_2_Supplementary_Tables_S1_to_S8.xlsx"
    _build_all_13_supplementary_sheets_from_csvs(out_xlsx)
    shutil.copy2(out_xlsx, SUB_DIR / "Additional_file_2_Supplementary_Tables_S1_to_S8.xlsx")
    print(f"[OK] Saved {out_xlsx.name} ({out_xlsx.stat().st_size:,} bytes; 13 sheets from primary CSVs; mirrored to root)")

    # 3. Build Additional_file_1_Supplementary_Figures_S1_to_S3.docx & lossless >=300 DPI .pdf
    doc = new_clean_doc(REF_DOC_MS)
    p_ttl = add_styled_para(doc, ["Heading 1"], line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT)
    add_rich_runs(p_ttl, C.LOCKED_TITLE, highlight=False, bold_all=True)
    lock_para(p_ttl, line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT)

    add_styled_para(
        doc, ["Body Text", "Normal"],
        "BMC Genomics: Electronic Supplementary Material (Additional file 1, PDF .pdf)",
        highlight=False, line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT,
    )
    add_styled_para(
        doc, ["Body Text", "Normal"],
        "Authors: Jiangtao Sheng*, Lihong Zhu, Xueer Liu, Runmin Lin, Kangsheng Li*, Weiqiang Chen* (Corresponding author: jtsheng@stu.edu.cn)",
        highlight=False, line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT,
    )
    add_styled_para(
        doc, ["Heading 2"], "Supplementary Figures S1–S3",
        highlight=False, line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT,
    )

    fig_caps = [s for s in C.SUPP_LEGENDS if "Figure S" in s and not s.startswith("Additional file 1 (PDF")]
    tbl_caps = [s for s in C.SUPP_LEGENDS if "Table S" in s and not s.startswith("Additional file 2 (Microsoft")]

    s_imgs = [
        (SUB_DIR / "supplementary_figures" / "FigureS1_library_qc.png", fig_caps[0]),
        (SUB_DIR / "supplementary_figures" / "FigureS2_tsne_and_multiplets.png", fig_caps[1]),
        (SUB_DIR / "supplementary_figures" / "FigureS3_tgfbr1_and_vascular.png", fig_caps[2]),
    ]
    for idx_img, (img_p, cap) in enumerate(s_imgs):
        p_im = doc.add_paragraph()
        p_im.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_im.paragraph_format.line_spacing = 1.15
        p_im.paragraph_format.keep_with_next = True
        if idx_img > 0:
            p_im.paragraph_format.page_break_before = True
        p_im.add_run().add_picture(str(img_p), width=Inches(6.2))
        m_c = re.match(r"^(Additional file 1:\s+Figure S\d+\.)\s*(.*)$", cap)
        if m_c:
            p_cap = add_styled_para(doc, ["Body Text", "Normal"], " " + m_c.group(2), bold_prefix=m_c.group(1), line_spacing=1.2)
        else:
            p_cap = add_styled_para(doc, ["Body Text", "Normal"], cap, line_spacing=1.2)
        p_cap.paragraph_format.keep_together = True

    p_ov = add_styled_para(
        doc, ["Heading 2"],
        "Overview of Additional file 2 (Microsoft Excel workbook, .xlsx: Supplementary Tables S1–S8, 13 worksheets)",
        highlight=False, line_spacing=1.2, align=WD_ALIGN_PARAGRAPH.LEFT,
    )
    p_ov.paragraph_format.page_break_before = True
    for st_cap in tbl_caps:
        m_t = re.match(r"^(Additional file 2:\s+Table S\d+\.)\s*(.*)$", st_cap)
        if m_t:
            add_styled_para(doc, ["Body Text", "Normal"], " " + m_t.group(2), bold_prefix=m_t.group(1), line_spacing=1.2)
        else:
            add_styled_para(doc, ["Body Text", "Normal"], st_cap, line_spacing=1.2)

    out_af1_docx = SUB_DIR / "Additional_file_1_Supplementary_Figures_S1_to_S3.docx"
    out_af1_pdf = SUB_DIR / "Additional_file_1_Supplementary_Figures_S1_to_S3.pdf"
    doc.save(out_af1_docx)
    print(f"[OK] Saved {out_af1_docx.name} ({out_af1_docx.stat().st_size:,} bytes)")

    if shutil.which("libreoffice"):
        filter_spec = 'pdf:writer_pdf_Export:{"UseLosslessCompression":{"type":"boolean","value":"true"},"ReduceImageResolution":{"type":"boolean","value":"false"}}'
        subprocess.run(
            ["libreoffice", "--headless", "--convert-to", filter_spec, "--outdir", str(SUB_DIR), str(out_af1_docx)],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        print(f"[OK] Exported lossless {out_af1_pdf.name} via LibreOffice ({out_af1_pdf.stat().st_size:,} bytes)")
    else:
        keep_lossless = False
        if out_af1_pdf.exists():
            try:
                import pypdf  # type: ignore
                rdr = pypdf.PdfReader(str(out_af1_pdf))
                if len(rdr.pages) >= 4:
                    p012 = " ".join((rdr.pages[i].extract_text() or "") for i in range(3))
                    if all(tag in p012 for tag in ("Figure S1.", "Figure S2.", "Figure S3.")):
                        keep_lossless = True
            except Exception:
                keep_lossless = False
        if keep_lossless:
            print(f"[OK] Preserved existing lossless {out_af1_pdf.name} ({out_af1_pdf.stat().st_size:,} bytes; LibreOffice absent, skipping lossy Word COM re-export)")
        else:
            try:
                import win32com.client  # type: ignore
                word = win32com.client.DispatchEx("Word.Application")
                word.Visible = False
                try:
                    wdoc = word.Documents.Open(str(out_af1_docx))
                    wdoc.ExportAsFixedFormat(str(out_af1_pdf), 17)
                    wdoc.Close(False)
                finally:
                    word.Quit()
                print(f"[OK] Exported {out_af1_pdf.name} via Word COM ({out_af1_pdf.stat().st_size:,} bytes)")
            except Exception as exc:
                print(f"[WARN] Neither LibreOffice nor Word COM available for PDF regeneration ({exc}); keeping existing PDF if present.")


def _add_crimson_double_bottom_rule(p) -> None:
    pPr = p._p.get_or_add_pPr()
    pBdr = OxmlElement("w:pBdr")
    bottom = OxmlElement("w:bottom")
    bottom.set(qn("w:val"), "double")
    bottom.set(qn("w:sz"), "12")
    bottom.set(qn("w:space"), "4")
    bottom.set(qn("w:color"), "8B1E24")
    pBdr.append(bottom)
    pPr.append(pBdr)


def build_cover_letter_and_waiver() -> None:
    # 1. Cover Letter (with Weiqiang Chen Affil 2 & left-aligned multi-line signature block)
    doc = new_clean_doc(REF_DOC_CL)
    n_cl = len(C.COVER_LETTER_PARAS)
    for idx, para_txt in enumerate(C.COVER_LETTER_PARAS):
        is_re = para_txt.startswith("Re: ")
        is_header_or_sig = (idx <= 2) or (idx >= n_cl - 2) or ("\n" in para_txt) or is_re
        st_list = ["Body Text", "Normal"]
        if "\n" in para_txt:
            for sub_line in para_txt.split("\n"):
                if not sub_line.strip():
                    continue
                p_sub = add_styled_para(
                    doc, st_list, sub_line.strip(), highlight=False,
                    line_spacing=1.25, align=WD_ALIGN_PARAGRAPH.LEFT,
                )
                p_sub.paragraph_format.space_after = Pt(2)
        elif is_re:
            add_styled_para(
                doc, st_list, para_txt[4:], highlight=False, bold_prefix="Re: ",
                line_spacing=1.3, align=WD_ALIGN_PARAGRAPH.LEFT,
            )
        else:
            add_styled_para(
                doc, st_list, para_txt, highlight=False,
                line_spacing=1.18 if not is_header_or_sig else 1.15,
                align=WD_ALIGN_PARAGRAPH.LEFT if is_header_or_sig else WD_ALIGN_PARAGRAPH.JUSTIFY,
            )
    out_cl = SUB_DIR / "Cover_letter_BMC_Genomics.docx"
    doc.save(out_cl)
    print(f"[OK] Saved {out_cl.name} ({out_cl.stat().st_size:,} bytes)")

    # 2. SUMC Bilingual Red-Header Single-Page A4 Institutional Waiver Support Letter (strictly UNSIGNED, 0 images)
    CRIMSON = RGBColor(0x8B, 0x1E, 0x24)
    SLATE = RGBColor(0x50, 0x50, 0x50)

    wdoc = Document()
    sec = wdoc.sections[0]
    sec.page_width = Cm(21.0)
    sec.page_height = Cm(29.7)
    sec.top_margin = Cm(1.45)
    sec.bottom_margin = Cm(1.35)
    sec.left_margin = Cm(1.85)
    sec.right_margin = Cm(1.85)

    def _set_ea_font(run, font_zh: str = "SimSun"):
        rPr = run._element.get_or_add_rPr()
        rFonts = rPr.find(qn("w:rFonts"))
        if rFonts is None:
            rFonts = OxmlElement("w:rFonts")
            rPr.insert(0, rFonts)
        rFonts.set(qn("w:eastAsia"), font_zh)

    # Bilingual SUMC Departmental Red Letterhead (text-only, 0 embedded media)
    p_h0 = wdoc.add_paragraph()
    p_h0.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_h0.paragraph_format.space_before = Pt(0)
    p_h0.paragraph_format.space_after = Pt(2)
    p_h0.paragraph_format.line_spacing = 1.05
    r_h0 = p_h0.add_run("汕头大学医学院 · 微生物学与免疫学教研室")
    r_h0.bold = True
    r_h0.font.name = "Times New Roman"
    r_h0.font.size = Pt(14.5)
    r_h0.font.color.rgb = CRIMSON
    _set_ea_font(r_h0, "SimSun")

    p_h1 = wdoc.add_paragraph()
    p_h1.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_h1.paragraph_format.space_before = Pt(0)
    p_h1.paragraph_format.space_after = Pt(1)
    p_h1.paragraph_format.line_spacing = 1.05
    r_h1 = p_h1.add_run("DEPARTMENT OF MICROBIOLOGY AND IMMUNOLOGY · SHANTOU UNIVERSITY MEDICAL COLLEGE")
    r_h1.bold = True
    r_h1.font.name = "Times New Roman"
    r_h1.font.size = Pt(8.5)
    r_h1.font.color.rgb = SLATE

    p_h2 = wdoc.add_paragraph()
    p_h2.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_h2.paragraph_format.space_before = Pt(0)
    p_h2.paragraph_format.space_after = Pt(6)
    p_h2.paragraph_format.line_spacing = 1.05
    r_h2 = p_h2.add_run("22 Xinling Road, Shantou 515041, Guangdong, P. R. China")
    r_h2.bold = True
    r_h2.font.name = "Times New Roman"
    r_h2.font.size = Pt(8.5)
    r_h2.font.color.rgb = SLATE
    _add_crimson_double_bottom_rule(p_h2)

    def _add_kv_line(k: str, v: str, bold_val: bool = False):
        p = wdoc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.line_spacing = 1.12
        rk = p.add_run(k)
        rk.bold = True
        rk.font.name = "Times New Roman"
        rk.font.size = Pt(9.5)
        rv = p.add_run(v)
        rv.bold = bold_val
        rv.font.name = "Times New Roman"
        rv.font.size = Pt(9.5)

    _add_kv_line("Date: ", "December 18, 2026")
    _add_kv_line("To: ", "Open Access APC Waivers & Discounts Assessment Team, Springer Nature (BMC Genomics)")
    _add_kv_line("SNAPP Manuscript ID: ", "[PENDING_BMC_GENOMICS_SNAPP_ID] (Springer Nature Transfer from 49d3027c-82fd-4abe-9c8c-53bb85421cc0)", bold_val=True)
    _add_kv_line("Manuscript Title: ", C.LOCKED_TITLE)
    _add_kv_line("Article Type: ", "Database article")
    _add_kv_line("Primary Corresponding Author: ", "Dr. Jiangtao Sheng (Associate Researcher; jtsheng@stu.edu.cn)")

    p_sal = wdoc.add_paragraph()
    p_sal.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_sal.paragraph_format.space_before = Pt(3)
    p_sal.paragraph_format.space_after = Pt(3)
    p_sal.paragraph_format.line_spacing = 1.12
    r_sal = p_sal.add_run("Dear Springer Nature Open Access Waivers & Discounts Committee,")
    r_sal.bold = True
    r_sal.font.name = "Times New Roman"
    r_sal.font.size = Pt(9.5)

    p_intro = wdoc.add_paragraph()
    p_intro.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p_intro.paragraph_format.space_before = Pt(0)
    p_intro.paragraph_format.space_after = Pt(3)
    p_intro.paragraph_format.line_spacing = 1.13
    for seg_txt, seg_b in [
        ("I am writing in my official capacity as Professor and Head (Director) of the Department of Microbiology and Immunology at Shantou University Medical College. I hereby confirm that ", False),
        ("I am not an author", True),
        (" on the above-referenced manuscript submitted by Dr. Jiangtao Sheng and colleagues, and that I have independently audited our institutional grant ledgers and departmental budgets regarding this submission:", False),
    ]:
        rr = p_intro.add_run(seg_txt)
        rr.bold = seg_b
        rr.font.name = "Times New Roman"
        rr.font.size = Pt(9.5)

    body_points = [
        (
            "1. Confirmed Unfunded Research Status ($0.00 Project Grant Support): ",
            "This single-nucleus bioinformatics, cross-species translational database, and web-platform study (TBI-HippoAtlas) received no specific external or internal research grant from any funding agency in the public, commercial, or not-for-profit sectors, consistent with the Funding declaration in the manuscript. All historical grants previously held by the authors have either reached financial closure with RMB 0.00 ($0.00 USD) remaining for publication charges or are strictly restricted to unrelated projects.",
        ),
        (
            "2. Absence of Institutional Open Access Agreement or Departmental APC Funds: ",
            "Neither Shantou University Medical College nor its First Affiliated Hospital participates in a Springer Nature Open Access Read-and-Publish agreement covering BMC Genomics, and neither our College nor our Department maintains a central Open Access publication fund or discretionary budget able to cover the standard BMC Genomics Article Processing Charge (GBP 2,390.00 / USD 3,190.00 / EUR 2,790.00).",
        ),
        (
            "3. Official Departmental Endorsement: ",
            "On behalf of the Department of Microbiology and Immunology at Shantou University Medical College, I formally confirm that zero grant or institutional funds are available to pay the APC for this BMC Genomics submission (SNAPP Manuscript ID: [PENDING_BMC_GENOMICS_SNAPP_ID]), and I respectfully support Dr. Jiangtao Sheng's request for a 100% full discretionary Open Access APC waiver.",
        ),
    ]
    for b_hd, b_tx in body_points:
        p_pt = wdoc.add_paragraph()
        p_pt.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p_pt.paragraph_format.space_before = Pt(0)
        p_pt.paragraph_format.space_after = Pt(3)
        p_pt.paragraph_format.line_spacing = 1.13
        r1 = p_pt.add_run(b_hd)
        r1.bold = True
        r1.font.name = "Times New Roman"
        r1.font.size = Pt(9.5)
        r2 = p_pt.add_run(b_tx)
        r2.font.name = "Times New Roman"
        r2.font.size = Pt(9.5)

    p_zh = wdoc.add_paragraph()
    p_zh.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p_zh.paragraph_format.space_before = Pt(1)
    p_zh.paragraph_format.space_after = Pt(3)
    p_zh.paragraph_format.line_spacing = 1.13
    r_zh_hd = p_zh.add_run("【中文证明核实摘要 / Key Information in Chinese】")
    r_zh_hd.bold = True
    r_zh_hd.font.name = "Times New Roman"
    r_zh_hd.font.size = Pt(9.0)
    _set_ea_font(r_zh_hd, "SimSun")
    r_zh_bd = p_zh.add_run(
        "本人辛岗系汕头大学医学院微生物学与免疫学教研室主任（非上述论文作者）。经独立核查学院及教研室科研经费台账，"
        "兹证明本教研室盛江涛副研究员作为主通讯作者向 BMC Genomics 转投之数据库论文（Database article；SNAPP 稿件编号："
        "[PENDING_BMC_GENOMICS_SNAPP_ID]，转投自 49d3027c-82fd-4abe-9c8c-53bb85421cc0）无任何在研科研基金资助，"
        "作者既往历史课题均已结题且可用于支付版面费的结余经费为人民币 0 元（$0.00 USD）；同时汕头大学医学院及第一附属医院"
        "未签署覆盖该刊的 Springer Nature 开放获取协议，学院及本教研室均无可用于承担该刊标准开放获取版面费"
        "（GBP 2,390.00 / USD 3,190.00 / EUR 2,790.00）的经费渠道。特以非作者部门负责人身份出具正式核实证明，"
        "支持其申请 100% 全额版面费减免。"
    )
    r_zh_bd.font.name = "Times New Roman"
    r_zh_bd.font.size = Pt(9.0)
    _set_ea_font(r_zh_bd, "SimSun")

    p_cl = wdoc.add_paragraph()
    p_cl.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_cl.paragraph_format.space_before = Pt(0)
    p_cl.paragraph_format.space_after = Pt(4)
    p_cl.paragraph_format.line_spacing = 1.12
    r_cl = p_cl.add_run("Please do not hesitate to contact me at the email address below should any further verification be required.")
    r_cl.font.name = "Times New Roman"
    r_cl.font.size = Pt(9.0)

    # Separate LEFT-aligned signature lines (zero soft-return JUSTIFY stretch!)
    sig_lines = [
        ("Sincerely,", False, None, 8),
        ("Handwritten Signature: ________________________________________  (To be signed personally by Prof. Gang Xin)", True, CRIMSON, 2),
        ("Prof. Gang Xin, M.D., Ph.D.", True, None, 1),
        ("Professor and Head (Chair), Department of Microbiology and Immunology", False, None, 1),
        ("Shantou University Medical College, 22 Xinling Road, Shantou 515041, Guangdong, China", False, None, 1),
        ("Email: xg202611@yeah.net  |  ORCID: 0000-0002-3669-3959", False, None, 0),
    ]
    for s_txt, s_bold, s_col, sp_after in sig_lines:
        ps = wdoc.add_paragraph()
        ps.alignment = WD_ALIGN_PARAGRAPH.LEFT
        ps.paragraph_format.space_before = Pt(0)
        ps.paragraph_format.space_after = Pt(sp_after)
        ps.paragraph_format.line_spacing = 1.10
        rs = ps.add_run(s_txt)
        rs.bold = s_bold
        rs.font.name = "Times New Roman"
        rs.font.size = Pt(9.5 if s_bold else 9.0)
        if s_col is not None:
            rs.font.color.rgb = s_col

    out_wv = SUB_DIR / "UNSIGNED_DRAFT_Waiver_Support_Letter_Prof_Gang_Xin_BMC_Genomics.docx"
    wdoc.save(out_wv)
    print(f"[OK] Saved single-page red-header {out_wv.name} ({out_wv.stat().st_size:,} bytes)")


def _sha12(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12]


def write_state_and_ledger() -> None:
    MS_SRC_DIR.mkdir(parents=True, exist_ok=True)
    state_obj = {
        "version": "v6.2",
        "track": "database_article",
        "target_journal": "BMC Genomics",
        "story_contract": {
            "locked_title": C.LOCKED_TITLE,
            "conflict": "Hippocampal circuit remodeling drives chronic cognitive disability after TBI, yet enzymatic whole-cell dissociation shears fragile adult pyramidal neurons and existing neurotrauma resources lack an interactive, human-validated nuclear database and empirical lineage-aware QC/transgene capture bounds for the chronically injured hippocampus.",
            "discovery": "TBI-HippoAtlas integrates 35,047 nuclei across 32,285 features (18,223-nucleus non-Tgfbr1-targeted Sham + CCI_Scr core and 16,824-nucleus CCI_TGFbetaR1_KO targeted cohort) preserving 65.3% adult trisynaptic neurons validated against Hipposeq (1,148 primary, 2,707 externally selected, and 2,698 anchor-excluded panels), mapping parenchymal origins of 12 TBI biomarkers (higher OPC vs astrocyte nuclear S100b alongside pan-macroglial human S100B, and oligodendrocyte-highest Mapt replicated in adult human MAPT) and 220 Open Targets markers (74.5% human brain lineage match; 35 clinical-stage, 25 neurological), and establishing lineage-aware UMI retention and 516.6M-read 3' AAV-CRISPR bounds.",
            "significance": "Freely accessible at https://sjt503.github.io/TBI-HippoAtlas/ (portal repository SJT503/TBI-HippoAtlas; GEO GSE333879; analysis pipeline SJT503/TBI_hippocampus_snRNAseq_descriptor archived under Zenodo concept record 20508985), TBI-HippoAtlas delivers an open cross-species cellular, biomarker, and quality-control database for chronic neurotrauma research."
        },
        "journal_style_contract": {
            "journal_name": "BMC Genomics",
            "article_type": "Database article",
            "citation_style": "vancouver_bracketed",
            "supp_prefix": "Additional_file_",
            "declarations_in_body": True,
            "abstract_max_words": 250,
            "figure_max_width_mm": 170.0
        }
    }
    (MS_SRC_DIR / "MANUSCRIPT_STATE.json").write_text(json.dumps(state_obj, indent=2, ensure_ascii=False), encoding="utf-8")

    # Dynamically compute all N01-N28 values directly from verified primary CSVs in RES_DIR!
    qc_d = RES_DIR / "qc_tables"
    jtm_d = RES_DIR / "jtm_v4"

    b1_qc = pd.read_csv(qc_d / "B1_per_group_qc.csv").set_index("Group")
    b1_comp = pd.read_csv(qc_d / "B1_celltype_composition.csv").rename(columns={"Pericyte": "Vascular/Mural"})
    b1c = pd.read_csv(qc_d / "B1c_seurat_min_cells3_feature_audit.csv").set_index("Scope")
    b4 = pd.read_csv(qc_d / "B4_sequencing_metrics.csv").set_index("Group")
    c4b = pd.read_csv(qc_d / "C4b_vascular_mural_dominant_counts.csv")
    c1b = pd.read_csv(qc_d / "C1b_Tgfbr1_raw_counts_and_depth_band.csv")
    orth = pd.read_csv(jtm_d / "mouse_human_orthologs_all32285.csv")
    hippo = pd.read_csv(jtm_d / "hipposeq_external_concordance.csv")
    ot220 = pd.read_csv(jtm_d / "hippocampal_druggable_targets_opentargets.csv")
    rob = pd.read_csv(jtm_d / "robustness_singlet_and_library_sensitivity.csv").set_index("Subset_ID")
    umi = pd.read_csv(jtm_d / "umi_curve_500_3000.csv")

    n01_val = int(b1_qc.loc["All", "Nuclei_postQC"])
    n02_val = int(b1_qc.loc["All", "Nuclei_preQC"])
    ct_sums = {c: int(b1_comp[c].sum()) for c in ["Excitatory", "Inhibitory", "Oligodendrocytes", "Microglia", "Astrocytes", "OPCs", "Vascular/Mural"]}
    n03_pct = 100.0 * (ct_sums["Excitatory"] + ct_sums["Inhibitory"]) / n01_val
    n10_val = int(c4b["Nuclei"].sum())
    n11_val = len(orth)
    det_mask = orth["detected_any_pct_gt0"].astype(str).str.lower().isin(["true", "yes", "1"])
    n12_val = int(det_mask.sum())
    n13_val = int(b1c.loc["Integrated_3Library_Union_postQC_35047", "Feature_Count"])
    det_orth = orth[det_mask]
    n14_rows = int((det_orth["ortholog_category"] == '1:1_Ortholog').sum())
    n14_uniq = int(det_orth.loc[det_orth["ortholog_category"] == '1:1_Ortholog', "human_symbol"].nunique())

    hp_prim = hippo[(hippo["Validation_Mode"] == 'Primary_Subfield_Informative_1148') & (hippo["TBI_HippoAtlas_Subfield"] == hippo["Hipposeq_GSE74985_Subfield"])].set_index("TBI_HippoAtlas_Subfield")
    n15_ca1 = float(hp_prim.loc["CA1", "Spearman_rho"])
    n16_dg = float(hp_prim.loc["DG", "Spearman_rho"])
    hp_ext = hippo[hippo["Validation_Mode"].str.contains("2707")]
    n17_genes = int(hp_ext["N_Genes"].iloc[0])
    n18_val = len(ot220)
    n19_val = int(rob.loc["NonTargeted_Sham_plus_CCIScr_18223", "Total_Nuclei"])
    n20_val = int(b1_qc.loc["CCI_TGFbetaR1_KO", "Nuclei_postQC"])
    n21_val = int(b4.loc["Sham", "Number_of_reads"])
    n22_val = int(b4.loc["CCI_Scr", "Number_of_reads"])
    n23_val = int(b4.loc["CCI_TGFbetaR1_KO", "Number_of_reads"])
    n24_pct = 100.0 * (max(n21_val, n22_val, n23_val) - min(n21_val, n22_val, n23_val)) / min(n21_val, n22_val, n23_val)
    n25_val = int(umi[(umi["Library"] == "CCI_TGFbetaR1_KO") & (umi["Threshold_UMI"] == 1000) & (umi["CellClass"] == "All_Nuclei")]["Retained_Nuclei"].iloc[0])
    n26_val = int(rob.loc["Singlets_scDblFinder_32241", "Total_Nuclei"])
    n27_same = int(ot220["cross_species_same_dominant_lineage"].astype(str).str.lower().isin(["true", "yes", "1"]).sum())
    n27_pct = 100.0 * n27_same / n18_val
    tg_pool_ast = c1b[(c1b["Group_Scope"] == "All_3Libraries") & (c1b["Depth_Window"] == "All_PostQC_GE500_UMI") & (c1b["Cell_Class"] == "Astrocytes")].iloc[0]
    n28_pct = 100.0 * int(tg_pool_ast["Tgfbr1_Positive_Nuclei"]) / int(tg_pool_ast["N_Nuclei"])

    raw_rows = [
        ("N01", f"{n01_val:,}", str(n01_val), "Figure 2a / Table S1 / Table S2", qc_d / "B1_per_group_qc.csv", "03_results/qc_tables/B1_per_group_qc.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py:L156", "Post-QC nuclei (>200 & <6,000 genes [observed 261-5,994]; >=500 UMIs; DoubletFinder)", n02_val, "Total quality-controlled hippocampal nuclei across 3 pooled libraries (86.3%-92.0% retention)"),
        ("N02", f"{n02_val:,}", str(n02_val), "Figure 4a / Table S1", qc_d / "B4b_called_barcode_umi_thresholds.csv", "03_results/qc_tables/B4b_called_barcode_umi_thresholds.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py:L123", "Cell Ranger v7.1.0 EmptyDrops-called barcodes (all >=500 UMIs: min 503, 506, 500)", n02_val, "Total primary Cell Ranger-called barcodes across 3 libraries (12,539 + 7,442 + 19,484)"),
        ("N03", f"{n03_pct:.1f}%", f"{n03_pct:.4f}", "Table 1 / Figure 2a", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/49_build_bmc_genomics_v6.py", "Post-QC Excitatory + Inhibitory neuronal nuclei", n01_val, f"Combined adult neuronal fraction (({ct_sums['Excitatory']} + {ct_sums['Inhibitory']}) / {n01_val})"),
        ("N04", f"{ct_sums['Excitatory']:,}", str(ct_sums["Excitatory"]), "Figure 2d / Table S2", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated Excitatory glutamatergic class", n01_val, "Post-QC excitatory hippocampal neurons (11,679 assigned DG/CA3/CA2/CA1 + 6,452 unassigned)"),
        ("N05", f"{ct_sums['Inhibitory']:,}", str(ct_sums["Inhibitory"]), "Figure 2a / Table S2", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated Inhibitory GABAergic class", n01_val, "Post-QC inhibitory hippocampal interneurons"),
        ("N06", f"{ct_sums['Oligodendrocytes']:,}", str(ct_sums["Oligodendrocytes"]), "Figure 2a / Table S2", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated Oligodendrocytes class", n01_val, "Post-QC mature oligodendrocyte nuclei"),
        ("N07", f"{ct_sums['Microglia']:,}", str(ct_sums["Microglia"]), "Figure 2a / Table S2", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated Microglia class", n01_val, "Post-QC hippocampal microglial nuclei"),
        ("N08", f"{ct_sums['Astrocytes']:,}", str(ct_sums["Astrocytes"]), "Figure 2a / Table S2", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated Astrocytes class", n01_val, "Post-QC hippocampal astrocyte nuclei (2.96% -> 3.0% of whole-hippocampus atlas)"),
        ("N09", f"{ct_sums['OPCs']:,}", str(ct_sums["OPCs"]), "Figure 2a / Table S2 / Table S2c", qc_d / "B1_celltype_composition.csv", "03_results/qc_tables/B1_celltype_composition.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Curated OPCs class (Pdgfra+/Cspg4+)", n01_val, "Post-QC oligodendrocyte precursor cell nuclei"),
        ("N10", f"{n10_val:,}", str(n10_val), "Figure S3b / Table S2b", qc_d / "C4b_vascular_mural_dominant_counts.csv", "03_results/qc_tables/C4b_vascular_mural_dominant_counts.csv", "scripts/38_technical_benchmarks_v4.py:L25", "Curated Vascular/Mural composite class", n01_val, "Composite cerebrovascular/mural nuclei (171 pericyte [49.0%], 114 VLMC [32.7%], 63 endothelial [18.1%], 1 SMC [0.3%])"),
        ("N11", f"{n11_val:,}", str(n11_val), "Figure 5b / Construction", jtm_d / "mouse_human_orthologs_all32285.csv", "03_results/jtm_v4/mouse_human_orthologs_all32285.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "All annotated reference features in mm10-2020-A", n11_val, "Complete Cell Ranger GRCm38 Ensembl v98 gene universe"),
        ("N12", f"{n12_val:,}", str(n12_val), "Figure 3a / Utility", jtm_d / "mouse_human_orthologs_all32285.csv", "03_results/jtm_v4/mouse_human_orthologs_all32285.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Features with any(pct_detected > 0) across 35,047 nuclei", n11_val, "Detected hippocampal nuclear gene features"),
        ("N13", f"{n13_val:,}", str(n13_val), "Construction / Utility", qc_d / "B1c_seurat_min_cells3_feature_audit.csv", "03_results/qc_tables/B1c_seurat_min_cells3_feature_audit.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py:L181", "Exact union of per-library post-QC features with >=3 positive nuclei (23,206 / 23,221 / 23,666)", n11_val, "Genes retained in integrated Seurat object under per-library min.cells >= 3"),
        ("N14", f"{n14_rows:,}", str(n14_rows), "Figure 3a / Table 1", jtm_d / "mouse_human_orthologs_all32285.csv", "03_results/jtm_v4/mouse_human_orthologs_all32285.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", f"Detected mouse feature rows with 1:1 human ortholog ({n14_uniq:,} unique HGNC symbols)", n12_val, f"Conserved 1:1 human ortholog rows ({100.0*n14_rows/n12_val:.1f}% of detected; 16,387/19,153 = 85.6% of detected protein-coding)"),
        ("N15", f"{n15_ca1:.2f}", f"{n15_ca1:.4f}", "Figure 2e / Table S3", jtm_d / "hipposeq_external_concordance.csv", "03_results/jtm_v4/hipposeq_external_concordance.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Primary subfield-informative genes vs Hipposeq GSE74985", 1148, "CA1 Spearman rank correlation rho (2,707 external CA1 rho=0.56; 2,698 anchor-excluded CA1 rho=0.56)"),
        ("N16", f"{n16_dg:.2f}", f"{n16_dg:.4f}", "Figure 2e / Table S3", jtm_d / "hipposeq_external_concordance.csv", "03_results/jtm_v4/hipposeq_external_concordance.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Primary subfield-informative genes vs Hipposeq GSE74985", 1148, "DG Spearman rank correlation rho (2,707 external DG rho=0.62; 2,698 anchor-excluded DG rho=0.62)"),
        ("N17", f"{n17_genes:,}", str(n17_genes), "Figure 2e legend / Table S3", jtm_d / "hipposeq_external_concordance.csv", "03_results/jtm_v4/hipposeq_external_concordance.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Externally Hipposeq-selected tau>=0.45 & max FPKM>=5.0 genes (2,698 after removing all 10 anchors)", n17_genes, "External Hipposeq benchmark (2,707 incl. 9 anchors and 2,698 strictly anchor-excluded: DG 0.62, CA1 0.56, CA3 0.44, CA2 0.33)"),
        ("N18", f"{n18_val:,}", str(n18_val), "Figure 3d / Table S5", jtm_d / "hippocampal_druggable_targets_opentargets.csv", "03_results/jtm_v4/hippocampal_druggable_targets_opentargets.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Top-30 1:1 orthologs per class (tau>=0.72; pct>=15%; excl. Tgfbr1) union 12 biomarkers", n14_rows, "Hippocampal markers in Open Targets v26.09 (32 excitatory, 188 non-excitatory; median tau=0.933; 35 clinical; 25 neurological)"),
        ("N19", f"{n19_val:,}", str(n19_val), "Abstract / Table 1 / Table S8b", jtm_d / "robustness_singlet_and_library_sensitivity.csv", "03_results/jtm_v4/robustness_singlet_and_library_sensitivity.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Non-Tgfbr1-targeted Sham (11,378) + CCI_Scr (6,845) post-QC nuclei", n01_val, "Non-Tgfbr1-targeted chronic TBI hippocampal reference core (tau Spearman rho=0.985 vs full atlas; singlet intersection n=16,504)"),
        ("N20", f"{n20_val:,}", str(n20_val), "Abstract / Figure 4b / Table S1", qc_d / "B1_per_group_qc.csv", "03_results/qc_tables/B1_per_group_qc.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "Post-QC CCI_TGFbetaR1_KO nuclei from 19,484 called barcodes (86.35% -> 86.3%)", n01_val, "Astrocytic Tgfbr1-targeted & low-depth QC benchmark cohort"),
        ("N21", f"{n21_val:,}", str(n21_val), "Construction / Utility / Table S1", qc_d / "B4_sequencing_metrics.csv", "03_results/qc_tables/B4_sequencing_metrics.csv", "scripts/05_B4_seq_metrics.R:L22", "Total paired-end reads in Sham library", n21_val, "Sham total NovaSeq read pairs (39,237 mean reads/called barcode across 12,539 barcodes; 52.5% saturation)"),
        ("N22", f"{n22_val:,}", str(n22_val), "Construction / Utility / Table S1", qc_d / "B4_sequencing_metrics.csv", "03_results/qc_tables/B4_sequencing_metrics.csv", "scripts/05_B4_seq_metrics.R:L23", "Total paired-end reads in CCI_Scr library", n22_val, "CCI_Scr total NovaSeq read pairs (65,292 mean reads/called barcode across 7,442 barcodes; 63.5% saturation)"),
        ("N23", f"{n23_val:,}", str(n23_val), "Figure 4d / Table S1 / Table S7", qc_d / "B4_sequencing_metrics.csv", "03_results/qc_tables/B4_sequencing_metrics.csv", "scripts/38_technical_benchmarks_v4.py:L134", "Total paired-end / Read-2 sequences in CCI_TGFbetaR1_KO", n23_val, "CCI_TGFbetaR1_KO total read pairs (26,512 mean reads/called barcode across 19,484 barcodes; 0 SaCas9 hits vs 10,902 mtRNA)"),
        ("N24", f"{n24_pct:.1f}%", f"{n24_pct:.4f}", "Construction / Utility", qc_d / "B4_sequencing_metrics.csv", "03_results/qc_tables/B4_sequencing_metrics.csv", "scripts/49_build_bmc_genomics_v6.py", "(max_reads - min_reads) / min_reads across 3 libraries", n22_val, "Total inter-library NovaSeq read-pair spread (6.31% -> 6.3%)"),
        ("N25", f"{n25_val:,}", str(n25_val), "Figure 4b / Table S6", jtm_d / "umi_curve_500_3000.csv", "03_results/jtm_v4/umi_curve_500_3000.csv", "scripts/38_technical_benchmarks_v4.py:L62", "CCI_TGFbetaR1_KO nuclei with nCount_RNA > 1,000", n20_val, "Nuclei retained in CCI_TGFbetaR1_KO under >1,000 UMI cutoff (79.8%; 82.2% [2,790/3,395] of excluded are oligo+microglia)"),
        ("N26", f"{n26_val:,}", str(n26_val), "Table 1 / Table S8b", jtm_d / "robustness_singlet_and_library_sensitivity.csv", "03_results/jtm_v4/robustness_singlet_and_library_sensitivity.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", "scDblFinder singlet nuclei across all 3 libraries", n01_val, "High-confidence singlets confirming S100b OPC>Astro (17.5% vs 11.4%) and Mapt Oligo>Exc (81.7% vs 72.0%)"),
        ("N27", f"{n27_pct:.1f}%", f"{n27_pct:.4f}", "Abstract / Table 1 / Table S5", jtm_d / "hippocampal_druggable_targets_opentargets.csv", "03_results/jtm_v4/hippocampal_druggable_targets_opentargets.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py", f"220 markers matching exact dominant human brain lineage ({n27_same}/220)", n18_val, "Cross-species adult human brain single-cell dominant-lineage conservation (164 / 220; HPA v24)"),
        ("N28", f"{n28_pct:.1f}%", f"{n28_pct:.4f}", "Figure S3a / Utility / Table S7c", qc_d / "C1b_Tgfbr1_raw_counts_and_depth_band.csv", "03_results/qc_tables/C1b_Tgfbr1_raw_counts_and_depth_band.csv", "scripts/51_recompute_upstream_and_pack_portal_v6.py:L309", "Pooled 3-library astrocytes with >=1 Tgfbr1 UMI (97/1,038; non-targeted 48/357 = 13.4%)", int(tg_pool_ast["N_Nuclei"]), "Pooled 3-library nuclear Tgfbr1 detection in hippocampal astrocytes (Sham 25/210=11.9%, CCI_Scr 23/147=15.6%, KO 49/681=7.2%)"),
    ]

    df_led = pd.DataFrame([
        {
            "metric_id": r[0],
            "value_str": r[1],
            "value": r[2],
            "figure_or_table": r[3],
            "source_csv": r[5],
            "source_sha256_12": _sha12(r[4]),
            "script_line": r[6],
            "filter_condition": r[7],
            "denominator_n": r[8],
            "variable_def": r[9],
        }
        for r in raw_rows
    ])
    df_led.to_csv(MS_SRC_DIR / "numbers_ledger.csv", index=False, encoding="utf-8")
    print(f"[OK] Updated MANUSCRIPT_STATE.json & dynamically verified numbers_ledger.csv ({len(df_led)} rows, SHA-256 bound)")


def write_readme() -> None:
    n_tw = len(C.LOCKED_TITLE.split())
    readme = f"""# BMC Genomics Database Article Submission Package (v6.2 - TBI-HippoAtlas)

- **Target Journal**: *BMC Genomics* (Springer Nature / BioMed Central; SNAPP Transfer from CMN `49d3027c-82fd-4abe-9c8c-53bb85421cc0`)
- **Article Type**: **`Database article`** (`Background` / `Construction and content` / `Utility and discussion` / `Conclusions` / `Availability and requirements` / `Abbreviations` / `Declarations`)
- **Locked Title ({n_tw} words)**: `{C.LOCKED_TITLE}`
- **Authors (6, exact match with public GEO `GSE333879`)**: Jiangtao Sheng*, Lihong Zhu, Xueer Liu, Runmin Lin, Kangsheng Li*, Weiqiang Chen*
- **Live Zero-Backend WebGL Database**: https://sjt503.github.io/TBI-HippoAtlas/ (portal repository: `https://github.com/SJT503/TBI-HippoAtlas`)
- **Public Data & Code**: NCBI GEO `GSE333879` (`PRJNA1473151`) · Analysis Pipeline GitHub `SJT503/TBI_hippocampus_snRNAseq_descriptor` · Zenodo Concept Record `https://zenodo.org/records/20508985` (v2.1.0 full release archive `https://zenodo.org/records/25389770`; initial v2.0.0 script snapshot `https://zenodo.org/records/24588468`)

## 1. Dual-Audit Closure Summary (Cloud Carbon-high + Local Codex gpt-6.3)

1. **Multi-Library Portal FeaturePlot Bijection (`R01`) & Live UI Acceptance (`Y01`)**:
   - Rebuilt `featureplot_44genes.json` directly from the 3 official GEO `GSE333879` 10x matrices (`GSM9776429` Sham, `GSM9776430` CCI_Scr, `GSM9776431` CCI_TGFbetaR1_KO) via strict 1-to-1 `(library, stripped_barcode)` bijection across all `35,047` post-QC nuclei (`11,378 + 6,845 + 16,824`), restoring full 3-library non-zero coverage (`89,379` Sham / `60,725` CCI_Scr / `117,122` CCI_TGFbetaR1_KO) with `0.00%` discrepancy against `Table S4` (*Mapt* Oligo `82.16%`) and `Table S8b` (`CCI_Scr` Exc `91.00%`).
   - Hardened `web_atlas` (`index.html` + `app.js`): full URL state round-trip, XSS-safe DOM rendering, zero-match clearing, working multi-library R/Python assembly starter code, pre-publication `@misc` BibTeX, and unclipped `Figure 5` + relabeled `Figure S3a` (`Pooled 3-library Tgfbr1 lineage expression`).
2. **Repository Scope Transparency (`R02`) & Whitelisted Clean Release (`R03`)**:
   - Distinguished GEO `GSE333879` (18-column metadata + raw FASTQs/10x matrices), `SJT503/TBI-HippoAtlas` (live portal + 5 JSON bundles), and `SJT503/TBI_hippocampus_snRNAseq_descriptor` / Zenodo `24588468` (initial v2.0.0 script snapshot under concept record `20508985`), and prepared a whitelisted `code_repo_v2_1_clean/` stripping legacy companion scripts/comments (`10, 11, 12, 13, 17` excluded; `00_gates.R`, `29`, `30`, `40a` sanitized; `SHA256SUMS.txt` generated).
3. **Experimental, Statistical & Cross-Species Precision (`R04–R10, R12, Y02–Y05`)**:
   - Aligned cohort/timeline strictly with GEO `GSE333879` (`6 wk` at purchase, `8–10 wk` at surgery; `Sham` received craniotomy only and **no AAV**; Cell Ranger `v7.1.0`; `LogNormalize + CCA`; `99.65%` `mt < 5%`; uniform `< 6,000` gene ceiling [observed `261–5,994`]; exact `24,514` per-library post-QC `min.cells >= 3` union).
   - Reported both pooled (`5.73% vs 5.86%`) and neuronal-stratified (`20.22% vs 6.62%` Exc; `26.47% vs 13.51%` Inh) `decontX` medians in the `500–1,000 UMI` band, exact integer *Tgfbr1* numerators/denominators (`25/210`, `23/147`, `49/681`; non-targeted `48/357 = 13.4%`), `SingleR` adult-OPC reference gap (`859/988 = 86.9%` mapped to neuronal labels; `Table S2c`), pan-macroglial human *S100B* (`524.4 > 262.5 > 207.5 nCPM`) alongside oligodendrocyte-highest human *MAPT* (`387.2 > 327.6 nCPM`), anchor-excluded `2,698`-gene Hipposeq concordance (`ρ = 0.33–0.62`), 50-dps `mpmath` `Table S8a` `P/q` strings, primary-paper verified `Table 1` (`[18]–[24]`), continuous line/page numbers in `CLEAN`/`MARKED` `.docx`, and single-page SUMC bilingual red-header unsigned waiver draft.

## 2. SNAPP Upload Slot Map (`submission_bmc_genomics_v6/`)

| SNAPP Slot | File | Notes |
| :--- | :--- | :--- |
| **Main Manuscript** | `manuscript_bmc_genomics_v6_CLEAN.docx` | Continuous line numbers + page numbers, 0 highlights, 57 BMC Vancouver refs |
| **Main Table 1** | `tables/Table1_tbi_atlas_comparison.docx` | Primary-verified `[18]–[24]`, repeating header, byte-identical to root copy |
| **Main Figures 1–5** | `figures/Figure1..5.png` (or `.pdf` / `.jpg`) | Strictly `<= 170.00 mm` width @ `>= 618 DPI` |
| **Additional file 1** | `Additional_file_1_Supplementary_Figures_S1_to_S3.pdf` | Same-page figure + caption, lossless `>= 300 DPI` embedded raster images |
| **Additional file 2** | `supplementary_tables/Additional_file_2_Supplementary_Tables_S1_to_S8.xlsx` | 13 worksheets generated directly from primary `03_results` CSVs |
| **Cover Letter** | `Cover_letter_BMC_Genomics.docx` | Addresses SNAPP transfer & dual-audit refinements (incl. Weiqiang Chen Affil 2) |
| **Internal Audit Copies** | `manuscript_bmc_genomics_v6_MARKED.docx`, `manuscript_bmc_genomics_v6_ZH_Review_HIGHLIGHTED.docx`, & `UNSIGNED_DRAFT_Waiver_Support_Letter_Prof_Gang_Xin_BMC_Genomics.docx` | Local PI review / Department Chair signature prep (do NOT upload unsigned draft) |
"""
    (SUB_DIR / "00_README_BMC_Genomics_v6.md").write_text(readme, encoding="utf-8")
    print("[OK] Saved 00_README_BMC_Genomics_v6.md")


if __name__ == "__main__":
    calibrate_figures_to_170mm()
    build_table1_and_additional_files()
    build_main_manuscript(SUB_DIR / "manuscript_bmc_genomics_v6_CLEAN.docx", is_marked=False)
    build_main_manuscript(SUB_DIR / "manuscript_bmc_genomics_v6_MARKED.docx", is_marked=True)
    build_chinese_review_manuscript(SUB_DIR / "manuscript_bmc_genomics_v6_ZH_Review_HIGHLIGHTED.docx")
    build_cover_letter_and_waiver()
    write_state_and_ledger()
    write_readme()
    print("[PASS] Complete submission_bmc_genomics_v6 (v6.2) package generated.")
