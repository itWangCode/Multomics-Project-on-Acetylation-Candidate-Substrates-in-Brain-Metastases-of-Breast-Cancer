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
from pathlib import Path
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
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

PROJ = str(Path(os.environ.get("BCMC_PROJECT_ROOT", Path(__file__).resolve().parents[2])).resolve())
LEGACY_DATA = str(Path(os.environ.get("BCMC_LEGACY_DATA", Path(PROJ) / "data/pathology/coad/raw")))
if not Path(LEGACY_DATA).exists(): LEGACY_DATA = str(Path(PROJ) / "data/pathology/coad/raw")
SLIDE_ROOT = Path(os.environ.get("BCMC_WSI_DIR", Path(LEGACY_DATA) / "WSI"))
SCORE_FILE = Path(os.environ.get("BCMC_RISKSCORE_FILE", Path(PROJ) / "results/legacy/04_AIScore/riskscore.csv"))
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
    mpp = float(slide.properties["openslide.mpp-x"])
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
slides = sorted(glob.glob(str(SLIDE_ROOT / "**/*.svs"), recursive=True))
print("slides:", len(slides))
if not slides:
    raise SystemExit("no .svs found under data/WSI")

rows, feats = [], []
_feat_file = os.path.join(OUT, "tile_features.npy")
_meta_file = os.path.join(OUT, "tile_meta.csv")
_cache_manifest = os.path.join(OUT, "feature_cache_manifest.json")
_spec = {"slides": [{"path":str(Path(s).resolve()),"bytes":os.path.getsize(s),"mtime_ns":os.stat(s).st_mtime_ns} for s in slides],
         "TILE":TILE,"TARGET_MPP":TARGET_MPP,"MAX_TILES_PER_SLIDE":MAX_TILES_PER_SLIDE,"weights":str(weights)}
if os.path.exists(_feat_file) and os.path.exists(_meta_file) and os.path.exists(_cache_manifest) and json.load(open(_cache_manifest))==_spec:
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
    Path(_cache_manifest).write_text(json.dumps(_spec,indent=2),encoding="utf-8")
print("total tiles:", X.shape)

# ---- 背景 tile 过滤 ----
# 首轮组织掩膜只用了亮度分位数，空白/极淡的切片区域被当成组织（聚类里出现纯白簇）。
# 这里对每个缓存 tile 再读一次原图，用 HSV 饱和度与亮度剔除无染色区域。
if "sat" not in meta.columns:
    slide_cache = {os.path.basename(p): p for p in
                   glob.glob(str(SLIDE_ROOT / "**/*.svs"), recursive=True)}
    sats, vals = np.zeros(len(meta)), np.zeros(len(meta))
    for fname, grp in meta.groupby("slide"):
        sl = openslide.OpenSlide(slide_cache[fname])
        mpp = float(sl.properties["openslide.mpp-x"])
        level = min(range(sl.level_count),
                    key=lambda l: abs(sl.level_downsamples[l] * mpp - TARGET_MPP))
        ds = sl.level_downsamples[level]
        for row_i, r in grp.iterrows():
            im = sl.read_region((int(r["x"] * ds), int(r["y"] * ds)), level, (TILE, TILE)).convert("RGB")
            arr = np.asarray(im).astype(np.float32) / 255.0
            mx = arr.max(axis=2); mn = arr.min(axis=2)
            sat = np.where(mx > 0, (mx - mn) / np.maximum(mx, 1e-6), 0)
            sats[row_i] = float(sat.mean()); vals[row_i] = float(arr.mean())
        sl.close()
    meta["sat"] = sats; meta["mean_val"] = vals
    keep = (meta["sat"].values > 0.06) & (meta["mean_val"].values < 0.92)
    print("keep tiles:", int(keep.sum()), "/", len(keep))
    X = X[keep]; meta = meta[keep].reset_index(drop=True)

# ---------------- PCA + KMeans + t-SNE ----------------
if len(X) < 10: raise SystemExit("Need at least 10 valid tissue tiles")
pca = PCA(n_components=min(32,len(X)-1,X.shape[1]), random_state=42)
Z = pca.fit_transform(X)
km = KMeans(n_clusters=6, random_state=42, n_init=10).fit(Z)
meta["cluster"] = km.labels_

idx = np.random.choice(len(Z), min(5000, len(Z)), replace=False)
emb = TSNE(n_components=2, perplexity=min(30,max(2,(len(idx)-1)//3)), random_state=42, init="pca").fit_transform(Z[idx])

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
               glob.glob(str(SLIDE_ROOT / "**/*.svs"), recursive=True)}
for k in range(6):
    ix = np.where(meta["cluster"].values == k)[0]
    d = np.linalg.norm(Z[ix] - centers[k], axis=1)
    pick = ix[np.argsort(d)[:3]]
    for i in pick:
        r = meta.iloc[i]
        sl = openslide.OpenSlide(slide_cache[r["slide"]])
        mpp = float(sl.properties["openslide.mpp-x"])
        level = min(range(sl.level_count),
                    key=lambda l: abs(sl.level_downsamples[l] * mpp - TARGET_MPP))
        ds = sl.level_downsamples[level]
        rep_imgs[k].append(sl.read_region((int(r["x"] * ds), int(r["y"] * ds)), level,
                                          (TILE, TILE)).convert("RGB").resize((160, 160)))
        sl.close()

fig, axes = plt.subplots(6, 3, figsize=(6, 12), dpi=300)
for k in range(6):
    for j in range(3):
        axes[k, j].axis("off")
        if j < len(rep_imgs[k]): axes[k, j].imshow(rep_imgs[k][j])
        if j == 0: axes[k, j].set_title(f"Cluster {k+1}", loc="left", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7C_tiles.png")); plt.close(fig)

# ---------------- Patient-separated exploratory weak supervision ----------------
# Unsupervised tile clustering above is descriptive. All supervised PCA and the
# classifier below are fitted separately inside each leave-one-patient-out fold.
if not SCORE_FILE.exists():
    raise SystemExit(f"Unsupervised clustering completed; no matched patient risk scores: {SCORE_FILE}")
rs = pd.read_csv(SCORE_FILE)
if "cohort" in rs: rs = rs[rs["cohort"] == "TCGA-COAD"].copy()
rs["case"] = rs["sample"].str[:12]
case_score = rs.groupby("case")["RS"].median().dropna()
# A threshold must come from the full training bulk cohort, not the selected WSI
# subset. It is a transcriptional risk-group label, never a measured tile label.
cutoff = float(os.environ.get("BCMC_AISCORE_THRESHOLD", case_score.median()))
case_label = (case_score > cutoff).astype(int)
pat = meta.groupby("case").indices
pat_name = [c for c in pat if c in case_label]
pat_feat = np.array([X[pat[c]].mean(axis=0) for c in pat_name])
pat_lab = np.array([int(case_label[c]) for c in pat_name])
if len(pat_name) < 8 or min(np.bincount(pat_lab,minlength=2)) < 3:
    raise SystemExit("Clustering complete. Patient-separated classification/Grad-CAM require >=8 matched patients and >=3 per risk group")
folds, cv_rows = {}, []
tile_prob = np.full(len(meta), np.nan)
for held, c in enumerate(pat_name):
    train = np.arange(len(pat_name)) != held
    fold_pca = PCA(n_components=min(8,int(train.sum())-1,pat_feat.shape[1]), random_state=42)
    tr = fold_pca.fit_transform(pat_feat[train])
    clf = LogisticRegression(max_iter=1000,C=1.0,class_weight="balanced",random_state=42).fit(tr,pat_lab[train])
    prob = float(clf.predict_proba(fold_pca.transform(pat_feat[[held]]))[0,1])
    tile_prob[pat[c]] = clf.predict_proba(fold_pca.transform(X[pat[c]]))[:,1]
    folds[c]=(fold_pca,clf)
    cv_rows.append(dict(case=c,label=int(pat_lab[held]),heldout_probability=prob,
                        heldout_prediction=int(prob>=0.5),n_tiles=len(pat[c])))
cv=pd.DataFrame(cv_rows)
cv.to_csv(os.path.join(OUT,"patient_leave_one_out_predictions.csv"),index=False)
metrics=dict(n_patients=len(cv),n_positive=int(cv.label.sum()),
             balanced_accuracy=float(balanced_accuracy_score(cv.label,cv.heldout_prediction)),
             auc=float(roc_auc_score(cv.label,cv.heldout_probability)),
             limitation="Exploratory LOPO in very small WSI sample; no independent validation. Tile probabilities are a patient-mean classifier projected onto individual tiles, not validated spatial AIScore.")
Path(OUT,"patient_leave_one_out_metrics.json").write_text(json.dumps(metrics,indent=2),encoding="utf-8")
meta["heldout_tile_projection_probability"]=tile_prob
meta.to_csv(os.path.join(OUT,"tile_predictions_exploratory.csv"),index=False)

# Map actual held-out tile projection probabilities, never a flat patient label.
cases = pat_name[:2]
fig,axes=plt.subplots(len(cases),2,figsize=(10,5*len(cases)),squeeze=False,layout="constrained")
for i,c in enumerate(cases):
    d=meta[meta.case==c]
    axes[i,0].scatter(d.x,-d.y,c=d.cluster,cmap="tab10",s=0.6)
    axes[i,0].set_title(f"{c}: unsupervised morphology clusters",fontsize=8)
    im=axes[i,1].scatter(d.x,-d.y,c=d.heldout_tile_projection_probability,cmap="coolwarm",vmin=0,vmax=1,s=0.6)
    axes[i,1].set_title(f"{c}: held-out risk-associated tile projection",fontsize=8)
    fig.colorbar(im,ax=axes[i,1],label="Projected class probability (exploratory)")
    for ax in axes[i]: ax.set_aspect("equal");ax.axis("off")
fig.savefig(os.path.join(OUT,"fig7DE_maps.png"),dpi=200)
fig.savefig(os.path.join(OUT,"fig7DE_maps.pdf"))
plt.close(fig)

# Grad-CAM explains the held-out fold's differentiable PCA+logistic projection.
# Low-class explanations use the negative logit. PCA centering/intercept change
# the value but not the gradient; they are included for exact logit consistency.
def gradcam_for_tile(tensor, fold_pca, classifier, target_class):
    fmap=feat_model(tensor)
    fmap.retain_grad()
    pooled=pool(fmap).flatten(1)
    components=torch.tensor(fold_pca.components_,dtype=pooled.dtype)
    center=torch.tensor(fold_pca.mean_,dtype=pooled.dtype)
    coef=torch.tensor(classifier.coef_[0],dtype=pooled.dtype)
    intercept=torch.tensor(classifier.intercept_[0],dtype=pooled.dtype)
    logit=(((pooled-center) @ components.T)*coef).sum()+intercept
    score=logit if target_class==1 else -logit
    model.zero_grad()
    score.backward()
    cam=torch.relu((fmap.grad[0].mean(dim=(1,2),keepdim=True)*fmap[0]).sum(dim=0)).detach().numpy()
    return (cam-cam.min())/(np.ptp(cam)+1e-8)

correct=cv.loc[cv.label==cv.heldout_prediction,"case"].tolist()[:2]
cam_rows=[]
for c in correct:
    # Select deterministically by held-out score within the correctly predicted case.
    d=meta[meta.case==c]
    target=int(case_label[c])
    row=d.loc[d.heldout_tile_projection_probability.idxmax() if target else d.heldout_tile_projection_probability.idxmin()]
    slide=openslide.OpenSlide(slide_cache[row.slide])
    mpp_text=slide.properties.get("openslide.mpp-x")
    if mpp_text is None: raise ValueError("Cannot infer physical magnification without slide MPP")
    mpp=float(mpp_text)
    level=min(range(slide.level_count),key=lambda l:abs(slide.level_downsamples[l]*mpp-TARGET_MPP))
    ds=slide.level_downsamples[level]
    image=slide.read_region((int(row.x*ds),int(row.y*ds)),level,(TILE,TILE)).convert("RGB")
    slide.close()
    fold_pca,clf=folds[c]
    cam=gradcam_for_tile(tf(image).unsqueeze(0),fold_pca,clf,target)
    cam=np.asarray(Image.fromarray((cam*255).astype(np.uint8)).resize((TILE,TILE)))/255
    cam_rows.append((c,np.asarray(image),cam,target))
if cam_rows:
    fig,axes=plt.subplots(len(cam_rows),3,figsize=(9,3*len(cam_rows)),squeeze=False,layout="constrained")
    for i,(case,image,cam,target) in enumerate(cam_rows):
        axes[i,0].imshow(image);axes[i,0].set_title(case,fontsize=8)
        axes[i,1].imshow(cam,cmap="jet");axes[i,1].set_title(f"Held-out class {target} Grad-CAM",fontsize=8)
        axes[i,2].imshow(image);axes[i,2].imshow(cam,cmap="jet",alpha=0.45);axes[i,2].set_title("Exploratory overlay",fontsize=8)
        for ax in axes[i]: ax.axis("off")
    fig.savefig(os.path.join(OUT,"fig7FG_gradcam.png"),dpi=200)
    fig.savefig(os.path.join(OUT,"fig7FG_gradcam.pdf"))
    plt.close(fig)
else:
    print("No correctly classified held-out case: Grad-CAM omitted")
meta.groupby("cluster").size().rename("n_tiles").to_csv(os.path.join(OUT,"cluster_summary.csv"))
print("Exploratory pathomics complete; patient-level held-out metrics saved")
