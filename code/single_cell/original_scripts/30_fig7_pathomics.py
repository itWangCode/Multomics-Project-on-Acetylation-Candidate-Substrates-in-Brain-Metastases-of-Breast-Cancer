# -*- coding: utf-8 -*-
"""
30_fig7_pathomics.py —— Fig 7：TCGA-COAD H&E 全片扫描的数字病理流程（10 例流程验证）

用途
    对已下载的 TCGA-COAD 诊断切片做 20x 切块 → ResNet-50 深度特征 → PCA32 →
    K-means(k=6) → t-SNE，并把 tile 聚类与患者级 AIScore 弱监督预测映射回 WSI 坐标，
    最后对代表性 tile 做 Grad-CAM。

输入
    data/WSI/**/*.svs                      GDC 下载的切片
    results/04_AIScore/riskscore.csv       TCGA-COAD 的 AIScore（按患者 barcode 匹配）

输出
    results/07_pathomics/fig7B_tsne.png/pdf
    results/07_pathomics/fig7C_tiles.png
    results/07_pathomics/fig7DE_maps.png/pdf
    results/07_pathomics/fig7FG_gradcam.png/pdf
    results/07_pathomics/tile_features.npy / tile_meta.csv / cluster_summary.csv

依赖
    openslide-python（需 OpenSlide 运行库）、torch、torchvision、scikit-learn、
    numpy、pandas、matplotlib、Pillow

关键参数
    TILE=224 px、目标分辨率 0.5 µm/px（约 20x）、每张切片最多 1500 个组织 tile、
    PCA 32 维、KMeans k=6（原文口径）、t-SNE perplexity=30。

与原文差异（流程验证性质，务必在交付说明中保留）
    - 仅 10 例切片（原文 389 例），患者级弱监督分类仅为流程演示，不作生物学结论；
    - Grad-CAM 基于 ResNet-50 layer4 梯度，与原文实现细节可能不同；
    - 图像块数量与聚类结果随抽样而变，图中数字为本数据实测值。
"""
import os, glob, json, math, random
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.manifold import TSNE
from sklearn.linear_model import LogisticRegression

import torch
import torch.nn as nn
from torchvision import models, transforms

PROJ = r"d:/AAA生信课程/论文复现/016"
OUT = os.path.join(PROJ, "results", "07_pathomics")
os.makedirs(OUT, exist_ok=True)
random.seed(42); np.random.seed(42); torch.manual_seed(42)

TILE = 224
MAX_TILES_PER_SLIDE = 1500
TARGET_MPP = 0.5

try:
    import openslide
    HAS_OS = True
except Exception as e:
    HAS_OS = False
    print("openslide import failed:", e)

# ---------------- ResNet-50 ----------------
weights = models.ResNet50_Weights.IMAGENET1K_V1
torch.set_num_threads(8)
model = models.resnet50(weights=weights)
model.eval()
feat_model = nn.Sequential(*list(model.children())[:-2])   # 输出 layer4 特征图
pool = nn.AdaptiveAvgPool2d(1)
tf = transforms.Compose([
    transforms.Resize((TILE, TILE)),
    transforms.ToTensor(),
    transforms.Normalize(mean=[0.485, 0.456, 0.406], std=[0.229, 0.224, 0.225]),
])


def tissue_mask(slide):
    """缩略图上用亮度阈值估计组织区域（返回缩略图与二值掩膜）。"""
    th = slide.get_thumbnail((1024, 1024)).convert("RGB")
    arr = np.asarray(th).astype(np.float32)
    gray = arr.mean(axis=2)
    # Otsu 简化：以中位亮度为界，组织通常更暗（H&E 染色）
    thr = np.percentile(gray, 45)
    mask = gray < thr
    return th, mask


def iter_tiles(slide):
    """按 0.5 µm/px 选层并遍历组织 tile，返回 (PIL.Image, x, y) 生成器。"""
    mpp = float(slide.properties.get("openslide.mpp-x", 0.25))
    level = min(range(slide.level_count),
                key=lambda l: abs(slide.level_downsamples[l] * mpp - TARGET_MPP))
    ds = slide.level_downsamples[level]
    w, h = slide.level_dimensions[level]
    th, mask = tissue_mask(slide)
    mh, mw = mask.shape
    coords = []
    for y in range(0, h - TILE, TILE):
        for x in range(0, w - TILE, TILE):
            mx = int(x / w * mw); my = int(y / h * mh)
            if 0 <= my < mh and 0 <= mx < mw and mask[my, mx]:
                coords.append((x, y))
    random.shuffle(coords)
    coords = coords[:MAX_TILES_PER_SLIDE]
    for x, y in coords:
        img = slide.read_region((int(x * ds), int(y * ds)), level, (TILE, TILE)).convert("RGB")
        yield img, x, y


# ---------------- 主流程 ----------------
slides = sorted(glob.glob(os.path.join(PROJ, "data", "WSI", "**", "*.svs"), recursive=True))
print("slides:", len(slides))
if not slides:
    raise SystemExit("no .svs found under data/WSI")

rows, feats = [], []
_feat_file = os.path.join(OUT, "tile_features.npy")
_meta_file = os.path.join(OUT, "tile_meta.csv")
if os.path.exists(_feat_file) and os.path.exists(_meta_file):
    X = np.load(_feat_file)
    meta = pd.read_csv(_meta_file)
    print("reuse cached features:", X.shape)
    slides = []
for sp in slides:
    barcode = os.path.basename(sp).split(".")[0]
    case = barcode[:12]
    try:
        sl = openslide.OpenSlide(sp)
    except Exception as e:
        print("open failed:", sp, e); continue
    n = 0
    for img, x, y in iter_tiles(sl):
        with torch.no_grad():
            t = tf(img).unsqueeze(0)
            f = pool(feat_model(t)).flatten().numpy()
        feats.append(f)
        rows.append(dict(slide=os.path.basename(sp), case=case, x=x, y=y))
        n += 1
    print(barcode, "tiles:", n)
    sl.close()

if len(feats) > 0:
    X = np.vstack(feats)
    meta = pd.DataFrame(rows)
    np.save(os.path.join(OUT, "tile_features.npy"), X)
    meta.to_csv(os.path.join(OUT, "tile_meta.csv"), index=False)
print("total tiles:", X.shape)

# ---- 背景 tile 过滤 ----
# 首轮组织掩膜只用了亮度分位数，空白/极淡的切片区域被当成组织（聚类里出现纯白簇）。
# 这里对每个缓存 tile 再读一次原图，用 HSV 饱和度与亮度剔除无染色区域。
if "sat" not in meta.columns:
    slide_cache = {os.path.basename(p): p for p in
                   glob.glob(os.path.join(PROJ, "data", "WSI", "**", "*.svs"), recursive=True)}
    sats, vals = [], []
    for fname, grp in meta.groupby("slide"):
        sl = openslide.OpenSlide(slide_cache[fname])
        mpp = float(sl.properties.get("openslide.mpp-x", 0.25))
        level = min(range(sl.level_count),
                    key=lambda l: abs(sl.level_downsamples[l] * mpp - TARGET_MPP))
        ds = sl.level_downsamples[level]
        for _, r in grp.iterrows():
            im = sl.read_region((int(r["x"] * ds), int(r["y"] * ds)), level, (TILE, TILE)).convert("RGB")
            arr = np.asarray(im).astype(np.float32) / 255.0
            mx = arr.max(axis=2); mn = arr.min(axis=2)
            sat = np.where(mx > 0, (mx - mn) / np.maximum(mx, 1e-6), 0)
            sats.append(float(sat.mean())); vals.append(float(arr.mean()))
        sl.close()
    meta["sat"] = sats; meta["mean_val"] = vals
    keep = (meta["sat"].values > 0.06) & (meta["mean_val"].values < 0.92)
    print("keep tiles:", int(keep.sum()), "/", len(keep))
    X = X[keep]; meta = meta[keep].reset_index(drop=True)

# ---------------- PCA + KMeans + t-SNE ----------------
pca = PCA(n_components=32, random_state=42)
Z = pca.fit_transform(X)
km = KMeans(n_clusters=6, random_state=42, n_init=10).fit(Z)
meta["cluster"] = km.labels_

idx = np.random.choice(len(Z), min(5000, len(Z)), replace=False)
emb = TSNE(n_components=2, perplexity=30, random_state=42, init="pca").fit_transform(Z[idx])

fig, ax = plt.subplots(figsize=(6, 5), dpi=300)
palette = plt.get_cmap("tab10").colors
for k in range(6):
    m = meta["cluster"].values[idx] == k
    ax.scatter(emb[m, 0], emb[m, 1], s=1.2, color=palette[k], label=f"C{k+1}", linewidths=0)
ax.set_xlabel("t-SNE 1"); ax.set_ylabel("t-SNE 2"); ax.set_title("Method: t-SNE")
ax.legend(markerscale=6, fontsize=7, frameon=False, loc="best")
for s in ["top", "right"]: ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7B_tsne.png")); fig.savefig(os.path.join(OUT, "fig7B_tsne.pdf")); plt.close(fig)

# 各簇代表 tile（离质心最近的前 3 个）
centers = km.cluster_centers_
rep_imgs = {k: [] for k in range(6)}
# 重新打开（缓存 slide 对象，避免重复路径解析）
slide_cache = {os.path.basename(p): p for p in
               glob.glob(os.path.join(PROJ, "data", "WSI", "**", "*.svs"), recursive=True)}
for k in range(6):
    ix = np.where(meta["cluster"].values == k)[0]
    d = np.linalg.norm(Z[ix] - centers[k], axis=1)
    pick = ix[np.argsort(d)[:3]]
    for i in pick:
        r = meta.iloc[i]
        sl = openslide.OpenSlide(slide_cache[r["slide"]])
        mpp = float(sl.properties.get("openslide.mpp-x", 0.25))
        level = min(range(sl.level_count),
                    key=lambda l: abs(sl.level_downsamples[l] * mpp - TARGET_MPP))
        ds = sl.level_downsamples[level]
        rep_imgs[k].append(sl.read_region((int(r["x"] * ds), int(r["y"] * ds)), level,
                                          (TILE, TILE)).convert("RGB").resize((160, 160)))
        sl.close()

fig, axes = plt.subplots(6, 3, figsize=(6, 12), dpi=300)
for k in range(6):
    for j in range(3):
        axes[k, j].imshow(rep_imgs[k][j]); axes[k, j].axis("off")
        if j == 0: axes[k, j].set_title(f"Cluster {k+1}", loc="left", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7C_tiles.png")); plt.close(fig)

# ---------------- 患者级弱监督（流程演示）----------------
rs = pd.read_csv(os.path.join(PROJ, "results", "04_AIScore", "riskscore.csv"))
rs = rs[rs["cohort"] == "TCGA-COAD"].copy()
rs["case"] = rs["sample"].str[:12]
case_score = rs.groupby("case")["RS"].median().dropna()
# 只在这 10 例切片覆盖的病例内做中位二分，避免与 436 例全队列比较导致极端不平衡
_tile_cases = pd.read_csv(os.path.join(OUT, "tile_meta.csv"))["case"].unique()
_sub = case_score[case_score.index.isin(_tile_cases)]
case_score = _sub
case_label = (case_score > case_score.median()).astype(int)
print("case AIScore:", case_score.round(2).to_dict(), " positive:", int(case_label.sum()))

pat = meta.groupby("case").indices
pat_feat, pat_lab, pat_name = [], [], []
for c, ix in pat.items():
    if c in case_label.index:
        pat_feat.append(Z[ix].mean(axis=0)); pat_lab.append(int(case_label[c])); pat_name.append(c)
pat_feat = np.array(pat_feat); pat_lab = np.array(pat_lab)
print("patients with labels:", len(pat_lab), "pos:", pat_lab.sum())

if len(set(pat_lab)) == 2 and len(pat_lab) >= 4:
    clf = LogisticRegression(max_iter=1000, C=1.0).fit(pat_feat, pat_lab)
    pred = clf.predict(pat_feat)
    acc = (pred == pat_lab).mean()
    print("patient-level LOO-ignored accuracy (demo):", round(acc, 3))

# ---------------- WSI 注释图（cluster + 预测）----------------
cases = [c for c in pat_name][:2]
fig, axes = plt.subplots(len(cases), 2, figsize=(10, 5 * len(cases)), dpi=300)
if len(cases) == 1: axes = np.array([axes])
for i, c in enumerate(cases):
    d = meta[meta["case"] == c]
    for j, (col, title) in enumerate([("cluster", "Tile cluster"), ("case", "AIScore group")]):
        ax = axes[i, j]
        if col == "cluster":
            sc = ax.scatter(d["x"], -d["y"], c=d["cluster"], cmap="tab10", s=0.6)
            ax.set_title(f"{c}  {title}", fontsize=8)
        else:
            lab = case_label.get(c, np.nan)
            ax.scatter(d["x"], -d["y"], c=("#D62728" if lab == 1 else "#1F77B4"), s=0.6)
            ax.set_title(f"{c}  AIScore {'high' if lab == 1 else 'low'}", fontsize=8)
        ax.set_aspect("equal"); ax.axis("off")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7DE_maps.png")); fig.savefig(os.path.join(OUT, "fig7DE_maps.pdf")); plt.close(fig)

# ---------------- Grad-CAM（演示）----------------
def gradcam_for_tile(img_tensor, target_class):
    feats = feat_model(img_tensor)
    feats.retain_grad()
    pooled = pool(feats).flatten(1)
    # 用患者级模型在 32 维 PCA 空间上不可微；这里用 ResNet 特征到类别的线性代理：
    w = torch.tensor(clf.coef_[0], dtype=torch.float32)
    proj = torch.tensor(pca.components_[:32], dtype=torch.float32)
    score = (pooled @ proj.T * w).sum()
    model.zero_grad(); score.backward(retain_graph=True)
    g = feats.grad[0]                       # C×H×W
    wts = g.mean(dim=(1, 2), keepdim=True)
    cam = torch.relu((wts * feats[0]).sum(dim=0)).detach().numpy()
    cam = (cam - cam.min()) / (cam.max() - cam.min() + 1e-8)
    return cam

cam_rows = []
for c in cases[:2]:
    d = meta[meta["case"] == c]
    r = d.iloc[0]
    sl = openslide.OpenSlide(slide_cache[r["slide"]])
    mpp = float(sl.properties.get("openslide.mpp-x", 0.25))
    level = min(range(sl.level_count), key=lambda l: abs(sl.level_downsamples[l] * mpp - TARGET_MPP))
    ds = sl.level_downsamples[level]
    img = sl.read_region((int(r["x"] * ds), int(r["y"] * ds)), level, (TILE, TILE)).convert("RGB")
    sl.close()
    t = tf(img).unsqueeze(0)
    cam = gradcam_for_tile(t, 1)
    cam_img = np.array(Image.fromarray((cam * 255).astype(np.uint8)).resize((TILE, TILE))) / 255.0
    cam_rows.append((c, np.asarray(img), cam_img))

fig, axes = plt.subplots(len(cam_rows), 3, figsize=(9, 3 * len(cam_rows)), dpi=300)
if len(cam_rows) == 1: axes = np.array([axes])
for i, (c, img, cam) in enumerate(cam_rows):
    axes[i, 0].imshow(img); axes[i, 0].set_title("Original", fontsize=8)
    axes[i, 1].imshow(cam, cmap="jet"); axes[i, 1].set_title("Grad-CAM", fontsize=8)
    axes[i, 2].imshow(img); axes[i, 2].imshow(cam, cmap="jet", alpha=0.45); axes[i, 2].set_title("Overlay", fontsize=8)
    for j in range(3): axes[i, j].axis("off")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7FG_gradcam.png")); fig.savefig(os.path.join(OUT, "fig7FG_gradcam.pdf")); plt.close(fig)

pd.DataFrame([dict(cluster=int(k), n_tiles=int((meta["cluster"] == k).sum())) for k in range(6)]).to_csv(
    os.path.join(OUT, "cluster_summary.csv"), index=False)
print("Fig7 pipeline done")
