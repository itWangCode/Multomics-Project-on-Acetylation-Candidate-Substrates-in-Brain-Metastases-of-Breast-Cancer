# -*- coding: utf-8 -*-
"""
27_ST_commot.py —— Fig 6J/6K：MDK-NCL 与 SPP1-CD44 的空间通讯方向性（COMMOT）

用途
    原文 Fig 6J/6K 用 COMMOT 展示两个配受体对在空间上的方向性（谁向谁发信号）。
    这里对 4 张 Visium 切片逐张跑 COMMOT 的空间通讯 + 组间通讯汇总，
    组别由 spot 级签名分数定义（Epi_AIScoreH 高 / Macro_SPP1 高），
    输出 MK 与 SPP1 通路的组间信号强度与方向。

输入
    temp/commot/<sample>/{matrix.mtx, genes.tsv, barcodes.tsv, coords.csv}
    （由 scripts/26_ST_export_commot.R 从 data/processed/st_objects.qs2 导出）

输出
    results/06_ST/fig6J_MK_direction.png/.pdf
    results/06_ST/fig6K_SPP1_direction.png/.pdf
    results/06_ST/commot_cluster_signaling.csv
    results/06_ST/commot_settings.csv

依赖
    commot、scanpy、anndata、scipy、matplotlib

口径与偏离
    - 原文按细胞类型（上皮/巨噬）定义发送者-接收者；本复现的 Visium 没有 spot 级细胞类型
      参考，改用两个签名分数（Epi_AIScoreH、Macro_SPP1）的队列内最高四分位定义 spot 组，
      属口径替代，写进偏离表；结论按“签名富集 spot 之间”的通讯方向解读，不宣称细胞类型。
    - dis_thr 取该切片 spot 最近邻距离中位数的 3 倍（各切片坐标单位不同，不能写死）。
"""
import os
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
from scipy.spatial import cKDTree

import commot as ct

PROJ = Path(os.environ.get("BCMC_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
IN = PROJ / "results" / "legacy" / "_cache" / "commot"
OUT = PROJ / "results" / "legacy" / "06_ST"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["Wang_P1", "Wang_P2", "GSE225857_P1", "GSE225857_P3"]
PATHWAYS = {"MK": "MDK-NCL", "SPP1": "SPP1-CD44"}


def load_sample(name: str) -> ad.AnnData:
    d = IN / name
    # 用文件句柄读：scipy 的 fast_matrix_market 直接吃含中文的路径会报 “Missing banner”
    with open(d / "matrix.mtx", "rb") as fh:
        X = scipy.io.mmread(fh).T.tocsr()
    genes = [l.strip() for l in open(d / "genes.tsv")]
    barcodes = [l.strip() for l in open(d / "barcodes.tsv")]
    coords = pd.read_csv(d / "coords.csv", index_col=0)
    coords = coords.loc[barcodes]
    a = ad.AnnData(X=X.astype(np.float32),
                   obs=pd.DataFrame(index=barcodes),
                   var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = coords[["x", "y"]].to_numpy()
    if not np.isfinite(a.obsm["spatial"]).all() or pd.DataFrame(a.obsm["spatial"]).duplicated().any():
        raise ValueError("Spatial coordinates must be finite, unique tissue coordinates")
    a.obs["Epi_AIScoreH"] = coords["Epi_AIScoreH"].to_numpy()
    a.obs["Macro_SPP1"] = coords["Macro_SPP1"].to_numpy()
    a.obs["tumor_stroma"] = coords["tumor_stroma"].to_numpy()
    return a


def assign_groups(a: ad.AnnData) -> None:
    qe = np.nanquantile(a.obs["Epi_AIScoreH"], 0.75)
    qm = np.nanquantile(a.obs["Macro_SPP1"], 0.75)
    hi_e = a.obs["Epi_AIScoreH"] >= qe
    hi_m = a.obs["Macro_SPP1"] >= qm
    grp = np.where(hi_e & hi_m, "EpiH_MacroH",
                   np.where(hi_e, "Epi_high",
                            np.where(hi_m, "Macro_high", "Other")))
    a.obs["spot_group"] = pd.Categorical(grp, categories=["Epi_high", "Macro_high", "EpiH_MacroH", "Other"])


def nn_median(a: ad.AnnData) -> float:
    xy = a.obsm["spatial"]
    t = cKDTree(xy)
    d, _ = t.query(xy, k=2)
    return float(np.median(d[:, 1]))


def main() -> None:
    df_ligrec = ct.pp.ligand_receptor_database(database="CellChat", species="human",
                                               signaling_type="Secreted Signaling")
    # 只保留本图要展示的两条通路：全库 ~1000 对配受体在 1500–3300 spot 上逐对算会拖到数小时，
    # 而 Fig 6J/6K 只需要 MK 与 SPP1（原文也只画这两条）。
    # 该函数返回的列名是字符串 '0','1','2','3'（配体、受体、通路、信号类型），先改成可读列名
    df_ligrec.columns = ["ligand", "receptor", "pathway", "signaling_type"]
    df_ligrec = df_ligrec[df_ligrec["pathway"].isin(PATHWAYS.keys())].copy()
    print(f"[db] restricted to {sorted(df_ligrec['pathway'].unique())}: {len(df_ligrec)} LR pairs")
    rows, settings = [], []

    for name in SAMPLES:
        a = load_sample(name)
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        assign_groups(a)
        dis = nn_median(a) * 3
        settings.append(dict(sample=name, n_spots=a.n_obs, nn_dist=round(nn_median(a), 1),
                             dis_thr=round(dis, 1),
                             n_EpiHigh=int((a.obs.spot_group == "Epi_high").sum()),
                             n_MacroHigh=int((a.obs.spot_group == "Macro_high").sum()),
                             n_Both=int((a.obs.spot_group == "EpiH_MacroH").sum())))
        print(f"[{name}] spots={a.n_obs} dis_thr={dis:.0f}")

        # 空间通讯矩阵每张切片算一次（约 10 分钟），缓存成 npz，重跑直接复用
        cache = IN / f"cache_{name}.npz"
        if cache.exists():
            z = np.load(cache, allow_pickle=True)
            for pw in PATHWAYS:
                obj = z[pw]
                # savez 会把稀疏矩阵存成 0 维 object 数组，需要 item() 取回
                a.obsp[f"commot-cellchat-{pw}"] = sp.csr_matrix(obj.item() if obj.dtype == object else obj)
            print(f"[{name}] spatial communication loaded from cache")
        else:
            ct.tl.spatial_communication(a, database_name="cellchat", df_ligrec=df_ligrec,
                                        dis_thr=dis, heteromeric=True, pathway_sum=True)
            np.savez_compressed(cache, **{pw: a.obsp[f"commot-cellchat-{pw}"] for pw in PATHWAYS})

        for pw in PATHWAYS:
            if f"commot-cellchat-{pw}" not in a.obsp:
                print(f"[warn] {name}: no commot-cellchat-{pw}")
                continue
            ct.tl.cluster_communication(a, database_name="cellchat", pathway_name=pw,
                                        clustering="spot_group", n_permutations=100)
            key = f"commot_cluster-spot_group-cellchat-{pw}"
            if key not in a.uns:
                print(f"[warn] {name}: missing {key}; have {[k for k in a.uns if k.startswith('commot_cluster')]}")
                continue
            mat = a.uns[key]["communication_matrix"]
            pv = a.uns[key]["communication_pvalue"]
            for s in mat.index:
                for t in mat.columns:
                    rows.append(dict(sample=name, pathway=pw, lr="PATHWAY_SUM",
                                     source=s, target=t,
                                     mean_signal=float(mat.loc[s, t]),
                                     pvalue=float(pv.loc[s, t])))

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "commot_cluster_signaling.csv", index=False)
    pd.DataFrame(settings).to_csv(OUT / "commot_settings.csv", index=False)
    print(res.head(20))

    # ---- 出图：通路级 4×4 组间通讯热图（每张切片先按总信号归一化，再跨切片平均）----
    groups = ["Epi_high", "Macro_high", "EpiH_MacroH", "Other"]
    short = {"Epi_high": "Epi-high", "Macro_high": "Macro-high",
             "EpiH_MacroH": "Epi+Macro high", "Other": "Other"}
    summ = []

    def panel(pw: str, fname: str, title: str) -> None:
        sub = res[res.pathway == pw]
        mats = []
        for smp in SAMPLES:
            s = sub[sub["sample"] == smp]
            M = np.zeros((len(groups), len(groups)))
            for i, g1 in enumerate(groups):
                for j, g2 in enumerate(groups):
                    q = s[(s.source == g1) & (s.target == g2)]
                    if len(q):
                        M[i, j] = q.mean_signal.iloc[0]
            tot = M.sum()
            if tot > 0:
                M = M / tot * 100
            mats.append(M)
            summ.append(dict(sample=smp, pathway=pw,
                             EpiHigh_to_MacroHigh_pct=round(M[0, 1], 3),
                             MacroHigh_to_EpiHigh_pct=round(M[1, 0], 3),
                             EpiHigh_to_Both_pct=round(M[0, 2], 3),
                             Both_to_EpiHigh_pct=round(M[2, 0], 3)))
        A = np.mean(mats, axis=0)

        # 对角线是自我通讯，量级远高于跨组（十几到四十个百分点），会把跨组差异压成一片白；
        # 这里把对角线遮掉、色标只按跨组最大值定，跨组方向才看得见。
        Ad = A.astype(float).copy()
        np.fill_diagonal(Ad, np.nan)
        vmax = np.nanmax(Ad) if np.isfinite(np.nanmax(Ad)) else 1.0
        cmap = plt.get_cmap("Reds").copy()
        cmap.set_bad("#D9D9D9")

        fig, ax = plt.subplots(figsize=(3.6, 3.2), dpi=300)
        im = ax.imshow(np.ma.masked_invalid(Ad), cmap=cmap, vmin=0, vmax=vmax)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels([short[g] for g in groups], rotation=30, ha="right", fontsize=6)
        ax.set_yticks(range(len(groups)))
        ax.set_yticklabels([short[g] for g in groups], fontsize=6)
        ax.set_xlabel("Receiver", fontsize=7)
        ax.set_ylabel("Sender", fontsize=7)
        for i in range(len(groups)):
            for j in range(len(groups)):
                if i == j:
                    ax.text(j, i, "self", ha="center", va="center", fontsize=5.5, color="#333333")
                    continue
                v = A[i, j]
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.5,
                        color="white" if v > vmax * 0.6 else "black")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("% of total signaling", fontsize=6)
        cb.ax.tick_params(labelsize=5)
        ax.set_title(title, fontsize=8)
        fig.tight_layout()
        fig.savefig(OUT / f"{fname}.png", dpi=300)
        fig.savefig(OUT / f"{fname}.pdf")
        plt.close(fig)

    panel("MK", "fig6J_MK_direction", "MK pathway spatial signaling (all inferred LR pairs)")
    panel("SPP1", "fig6K_SPP1_direction", "SPP1 pathway spatial signaling (all inferred LR pairs)")
    pd.DataFrame(summ).to_csv(OUT / "commot_direction_summary.csv", index=False)
    print(pd.DataFrame(summ).to_string())
    print("done")


if __name__ == "__main__":
    main()
