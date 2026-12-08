# -*- coding: utf-8 -*-
"""
40_make_fig_composites.py —— 把逐面板 PNG 拼成整张 Fig 1–7

用途
    把 results/ 下按面板命名的图按原文的阅读顺序排成整图，标上 A/B/C… 面板字母，
    输出 PNG 与 PDF 各一份，便于交付与长图之外的整图查看。

输入
    results/02_fig1/*.png、05_fig2/*.png、03_fig3/*.png、04_AIScore/*.png、
    05_scRNA/*.png、06_ST/*.png、07_pathomics/*.png

输出
    results/figures/Fig1.png … Fig7.png（同名 .pdf）

说明
    - 只做排版，不改任何数据与图内内容；
    - 面板字母取文件名里的编号（如 fig1B → B）；合并面板写成 "B–C"；
    - 原文未复现的面板（流程图、网页工具面板）不占位、不伪造。
"""
import os
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

PROJ = Path(os.environ.get("ACETYLOMICS_ROOT", Path(__file__).resolve().parents[2]))
RES = PROJ / "results" / "legacy"
OUT = RES / "figures"
OUT.mkdir(parents=True, exist_ok=True)

W_TARGET = 2600          # 整图目标宽度（px）
PAD = 40
GAP = 26
LETTER_H = 56
BG = "white"

try:
    FONT = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 44)
    FONT_T = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 56)
except Exception:
    FONT = ImageFont.load_default()
    FONT_T = FONT


def load(rel):
    p = RES / rel
    if not p.exists():
        print("MISSING:", rel)
        return None
    im = Image.open(p).convert("RGBA")
    # 透明底必须先压到白底：直接 convert("RGB") 会把透明像素变成黑色
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")


def compose(name, title, rows):
    """rows: list of list of (letter, relpath)"""
    blocks = []
    for row in rows:
        items = []
        for letter, rel in row:
            im = load(rel)
            if im is not None:
                items.append((letter, im))
        if not items:
            continue
        # 行高：以目标宽度反推，保证整行刚好铺满
        aspects = [im.width / im.height for _, im in items]
        h = int((W_TARGET - 2 * PAD - GAP * (len(items) - 1)) / sum(aspects))
        h = min(h, 1500)
        imgs = [(l, im.resize((max(1, int(a * h)), h), Image.LANCZOS)) for (l, im), a in zip(items, aspects)]
        blocks.append(imgs)

    if not blocks:
        print("SKIP: no available panels for", name)
        return
    total_h = PAD + LETTER_H + 30 + sum(max(i.height for _, i in b) + LETTER_H + GAP for b in blocks) + PAD
    canvas = Image.new("RGB", (W_TARGET, total_h), BG)
    d = ImageDraw.Draw(canvas)
    d.text((PAD, PAD), title, fill="black", font=FONT_T)
    y = PAD + LETTER_H + 30
    for row in blocks:
        rh = max(i.height for _, i in row)
        total_w = sum(i.width for _, i in row) + GAP * (len(row) - 1)
        x = PAD + max(0, (W_TARGET - 2 * PAD - total_w) // 2)
        for letter, im in row:
            d.text((x, y), letter, fill="#333333", font=FONT)
            canvas.paste(im, (x, y + LETTER_H))
            x += im.width + GAP
        y += rh + LETTER_H + GAP

    png = OUT / f"{name}.png"
    canvas.save(png, dpi=(300, 300))
    canvas.save(OUT / f"{name}.pdf", "PDF", resolution=300)
    print(name, canvas.size, png.stat().st_size // 1024, "KB")


SPECS = [
    ("Fig1", "Fig. 1 | Pan-cancer multi-omics of acetylation-related enzymes", [
        [("B", "02_fig1/fig1B_oncoplot.png")],
        [("C", "02_fig1/fig1C_mutation_freq.png")],
        [("D", "02_fig1/fig1D_pancancer_dotplot.png"), ("E", "02_fig1/fig1E_mrna_protein.png")],
        [("F", "02_fig1/fig1F_protein_tn.png")],
    ]),
    ("Fig2", "Fig. 2 | Computational ASI candidate prediction models", [
        [("B-C", "05_fig2/fig2BC_feature_boxplots.png")],
        [("D-E", "05_fig2/fig2DE_roc.png"), ("F", "05_fig2/fig2F_score_density_AT.png")],
        [("G", "05_fig2/fig2G_score_density_KDAC.png"), ("H-I", "05_fig2/fig2HI_ratio_family.png")],
        [("J-K", "05_fig2/fig2JK_substrate_count.png"), ("L-M", "05_fig2/fig2L_venn_reported.png")],
    ]),
    ("Fig3", "Fig. 3 | Subtypes based on acetylation substrate-related profiles", [
        [("A", "03_fig3/fig3A_km.png")],
        [("B", "03_fig3/fig3B_enzyme_direction.png"), ("C", "03_fig3/fig3C_kegg_heatmap.png")],
        [("D", "03_fig3/fig3D_venn.png")],
    ]),
    ("Fig4", "Fig. 4 | AIScore construction and validation", [
        [("A", "04_AIScore/fig4A_forest.png"), ("B", "04_AIScore/fig4B_cindex.png")],
        [("C", "04_AIScore/fig4C_lasso_rsf.png")],
        [("D-G", "04_AIScore/fig4D_G_km.png")],
        [("H-J", "04_AIScore/fig4H_J_rings.png"), ("K", "04_AIScore/fig4K_reactome.png")],
        [("L", "04_AIScore/fig4L_tide.png"), ("M", "04_AIScore/fig4M_mdsc.png")],
    ]),
    ("Fig5", "Fig. 5 | Single-cell landscape in COAD", [
        [("A", "05_scRNA/fig5A_umap_major.png"), ("B", "05_scRNA/fig5B_dotplot_markers.png"),
         ("C", "05_scRNA/fig5C_proportion.png")],
        [("D", "05_scRNA/fig5D_infercnv.png"), ("E", "05_scRNA/fig5E_umap_malignant.png"),
         ("F", "05_scRNA/fig5F_bubble_aiscore.png")],
        [("G", "05_scRNA/fig5G_interaction_heatmap.png"), ("H", "05_scRNA/fig5H_lr_bubble.png"),
         ("I", "05_scRNA/fig5I_umap_myeloid.png")],
        [("J", "05_scRNA/fig5J_dotplot_myeloid.png"), ("K", "05_scRNA/fig5K_MK_heatmap.png"),
         ("L", "05_scRNA/fig5L_MK_contribution.png")],
        [("M", "05_scRNA/fig5M_MDK_NCL_network.png"), ("N", "05_scRNA/fig5N_SPP1_heatmap.png"),
         ("O", "05_scRNA/fig5O_SPP1_contribution.png")],
        [("P", "05_scRNA/fig5P_SPP1_CD44_network.png")],
        [("Q", "05_scRNA/fig5Q_gse236581_proportion.png"),
         ("R", "05_scRNA/fig5R_gse236581_pathway.png")],
    ]),
    ("Fig6", "Fig. 6 | Spatial co-localization of Epi_AIScoreH and Macro_SPP1", [
        [("A-D", "06_ST/fig6A_D_spatial.png")],
        [("E-H", "06_ST/fig6E_H_correlation.png"), ("I", "06_ST/fig6I_reactome.png")],
        [("J", "06_ST/fig6J_MK_direction.png"), ("K", "06_ST/fig6K_SPP1_direction.png")],
    ]),
    ("Fig7", "Fig. 7 | Digital pathology (10-slide pipeline test)", [
        [("B", "07_pathomics/fig7B_tsne.png")],
        [("C", "07_pathomics/fig7C_tiles.png")],
        [("D-E", "07_pathomics/fig7DE_maps.png")],
        [("F-G", "07_pathomics/fig7FG_gradcam.png")],
    ]),
]

for name, title, rows in SPECS:
    compose(name, title, rows)
print("done")
