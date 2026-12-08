# -*- coding: utf-8 -*-
"""
28_GSE236581_5QR.py —— Fig 5Q/5R：ICI 治疗前后 Epi_AIScoreH 比例与 MK/SPP1 通路变化

用途
    原文 Fig 5Q 比较 CR 与 nonCR 患者在「治疗前 / <3 周期 / 术后」三个时间点的
    Epi_AIScoreH 比例；Fig 5R 比较 nonCR 患者治疗前后恶性上皮与 Macro_SPP1 的
    信号通路变化。本脚本用 GSE236581（975,275 细胞）做对应分析。

输入
    temp/gse236581/panel_entries.tsv —— 由 filter.awk 从 4.0 GB MatrixMarket 中
        流式筛出的 50 个基因 × 78,975 个 Epi/Tumor 细胞（1-based 行列号）
    temp/gse236581/{epi_cells.csv, panel_rows.csv}

输出
    results/06_ST/../05_scRNA/fig5Q_gse236581_proportion.png/.pdf
    results/05_scRNA/fig5R_gse236581_pathway.png/.pdf
    results/05_scRNA/gse236581_cell_scores.csv
    results/05_scRNA/gse236581_sample_proportions.csv
    results/05_scRNA/gse236581_tests.csv

依赖
    numpy pandas scipy matplotlib

口径与偏离
    - GEO 元数据只有 Treatment I–IV（I=Pre, II/III=On, IV=Post），**没有 CR/nonCR 标签**；
      原始研究的疗效分组不在 GEO 里，因此 5Q 按治疗阶段分组，不做 CR/nonCR 拆分
      （要复刻原文分组必须拿到原研究的患者疗效表）。写进偏离表。
    - 上皮细胞用量：原文对 GSE236581 的恶性上皮单独聚类定义 Epi_AIScoreH；本复现没有
      全转录组矩阵（4 GB MatrixMarket 只流式抽取了 50 个基因的行），因此直接用
      AIScore 基因集打分 + 队列内最高四分位定义 AIScore-high 细胞。
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import mannwhitneyu

PROJ = Path(r"d:/AAA生信课程/论文复现/016")
IN = PROJ / "temp" / "gse236581"
OUT = PROJ / "results" / "05_scRNA"
OUT.mkdir(parents=True, exist_ok=True)

STAGE = {"I": "Pre", "II": "On (<3 cycles)", "III": "On (3 cycles)", "IV": "Post"}


def main() -> None:
    cells = pd.read_csv(IN / "epi_cells.csv", index_col=0)
    rows = pd.read_csv(IN / "panel_rows.csv")

    ent = pd.read_csv(IN / "panel_entries.tsv", sep=" ", header=None,
                      names=["row", "col", "count"], dtype={0: np.int32, 1: np.int32, 2: np.float32})
    print("entries:", len(ent))

    cell_ids = cells["col"].to_numpy()
    col_pos = pd.Series(np.arange(len(cell_ids)), index=cell_ids)

    row_ids = sorted(rows["row"].tolist())
    gene_of = dict(zip(rows["row"], rows["gene"]))
    pos_of_row = {r: i for i, r in enumerate(row_ids)}
    pos_of_gene = {gene_of[r]: i for i, r in enumerate(row_ids)}

    r = ent["row"].map(pos_of_row).to_numpy()
    c = col_pos.reindex(ent["col"]).to_numpy()
    keep = ~pd.isna(r) & ~pd.isna(c)
    M = sparse.coo_matrix((ent["count"].to_numpy()[keep],
                           (r[keep].astype(int), c[keep].astype(int))),
                          shape=(len(row_ids), len(cell_ids))).tocsr()

    # 每细胞文库归一化 + log1p
    lib = np.asarray(M.sum(axis=0)).ravel()
    lib[lib == 0] = 1
    Mn = M.multiply(1e4 / lib).tocsr()
    Mn.data = np.log1p(Mn.data)

    lasso = pd.read_csv(PROJ / "results" / "04_AIScore" / "lasso_genes.csv")["gene"].tolist()
    lasso = [g for g in lasso if g in pos_of_gene]
    idx = [pos_of_gene[g] for g in lasso]
    score = np.asarray(Mn[idx, :].mean(axis=0)).ravel()
    # 细胞间标准化，便于跨样本比较
    score = (score - score.mean()) / score.std()

    thr = np.quantile(score, 0.75)
    cells["AIScore"] = score
    cells["AIScore_state"] = np.where(score >= thr, "Epi_AIScoreH", "Epi_AIScoreL")
    cells["stage"] = cells["Treatment"].map(STAGE)
    cells.to_csv(OUT / "gse236581_cell_scores.csv", index=False)

    # 样本级比例（每个 Patient × Treatment 的肿瘤上皮细胞）
    g = cells.groupby(["Patient", "Treatment", "stage"]).agg(
        n_cells=("AIScore_state", "size"),
        n_high=("AIScore_state", lambda s: (s == "Epi_AIScoreH").sum()))
    g["pct_high"] = 100 * g["n_high"] / g["n_cells"]
    g = g[g["n_cells"] >= 50].reset_index()
    g.to_csv(OUT / "gse236581_sample_proportions.csv", index=False)
    print(g.groupby("stage")["pct_high"].describe())

    # ---- Fig 5Q：按治疗阶段比较比例 ----
    order = ["Pre", "On (<3 cycles)", "On (3 cycles)", "Post"]
    data = [g.loc[g.stage == s, "pct_high"].to_numpy() for s in order]
    tests = []
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            if len(data[i]) >= 3 and len(data[j]) >= 3:
                u = mannwhitneyu(data[i], data[j], alternative="two-sided")
                tests.append(dict(panel="5Q", group1=order[i], group2=order[j],
                                  n1=len(data[i]), n2=len(data[j]), P=round(u.pvalue, 4)))
    pd.DataFrame(tests).to_csv(OUT / "gse236581_tests.csv", index=False)

    fig, ax = plt.subplots(figsize=(3.8, 3.4), dpi=300)
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False)
    for patch, col in zip(bp["boxes"], ["#8FB8DE", "#F2B48F", "#F2B48F", "#BFBFBF"]):
        patch.set_facecolor(col)
        patch.set_edgecolor("black")
        patch.set_linewidth(0.6)
    for i, d in enumerate(data):
        x = np.random.default_rng(0).normal(i + 1, 0.05, len(d))
        ax.scatter(x, d, s=6, color="#333333", alpha=0.7, zorder=3)
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels(["Pre", "On\n(<3 cycles)", "On\n(3 cycles)", "Post"], fontsize=6)
    ax.set_ylabel("% Epi_AIScoreH cells", fontsize=7)
    ax.set_title("GSE236581 epithelial AIScore-high proportion", fontsize=8)
    ax.tick_params(labelsize=6)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig5Q_gse236581_proportion.png", dpi=300)
    fig.savefig(OUT / "fig5Q_gse236581_proportion.pdf")
    plt.close(fig)

    # ---- Fig 5R：MK / SPP1 通路活性在治疗前后的变化 ----
    from commot import pp as cpp
    db = cpp.ligand_receptor_database(database="CellChat", species="human",
                                      signaling_type="Secreted Signaling")
    db.columns = ["ligand", "receptor", "pathway", "signaling_type"]
    db = db[db.pathway.isin(["MK", "SPP1"])]
    pw_scores = {}
    for pw in ["MK", "SPP1"]:
        gs = set()
        for _, rr in db[db.pathway == pw].iterrows():
            for side in (rr.ligand, rr.receptor):
                gs.update(str(side).split("_"))
        gs = [x for x in gs if x in pos_of_gene]
        if not gs:
            continue
        ii = [pos_of_gene[x] for x in gs]
        pw_scores[pw] = np.asarray(Mn[ii, :].mean(axis=0)).ravel()
    cells["stage"] = cells["Treatment"].map(STAGE)
    pw_df = pd.DataFrame(pw_scores)
    pw_df["stage"] = cells["stage"].to_numpy()
    pw_df["state"] = cells["AIScore_state"].to_numpy()
    pw_df.to_csv(OUT / "gse236581_pathway_scores.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(6, 3), dpi=300)
    for ax, pw in zip(axes, ["MK", "SPP1"]):
        sub = pw_df[pw_df.state == "Epi_AIScoreH"]
        d = [sub.loc[sub.stage == s, pw].to_numpy() for s in order]
        bp = ax.boxplot(d, widths=0.55, patch_artist=True, showfliers=False)
        for patch, col in zip(bp["boxes"], ["#8FB8DE", "#F2B48F", "#F2B48F", "#BFBFBF"]):
            patch.set_facecolor(col)
            patch.set_edgecolor("black")
            patch.set_linewidth(0.6)
        ax.set_xticks(range(1, len(order) + 1))
        ax.set_xticklabels(["Pre", "On<3", "On3", "Post"], fontsize=6)
        ax.set_ylabel(f"{pw} pathway activity", fontsize=7)
        ax.set_title(f"{pw} (Epi_AIScoreH cells)", fontsize=8)
        ax.tick_params(labelsize=6)
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig5R_gse236581_pathway.png", dpi=300)
    fig.savefig(OUT / "fig5R_gse236581_pathway.pdf")
    plt.close(fig)
    print("done")


if __name__ == "__main__":
    main()
