"""Remove false tile-level validation from the original exploratory pathomics."""
from pathlib import Path
import shutil

raise SystemExit("Historical pathomics patch already applied. Reviewed code is code/legacy/30_fig7_pathomics.py.")
root=Path(__file__).resolve().parents[2]
p=root/'scripts/30_fig7_pathomics.py'
backup=root/'audit_single_spatial/original_scripts'/p.name
if not backup.exists(): shutil.copy2(p,backup)
x=p.read_text(encoding='utf-8-sig')
x=x.replace('import os, glob, json, math, random','import os, glob, json, math, random\nfrom pathlib import Path\nfrom sklearn.metrics import balanced_accuracy_score, roc_auc_score')
x=x.replace('PROJ = r"d:/AAA生信课程/论文复现/016"',
'''PROJ = str(Path(os.environ.get("BCMC_PROJECT_ROOT", Path.cwd())).resolve())
LEGACY_DATA = str(Path(os.environ.get("BCMC_LEGACY_DATA", Path(PROJ) / "data/legacy")))
if not Path(LEGACY_DATA).exists(): LEGACY_DATA = str(Path(PROJ) / "data")
SLIDE_ROOT = Path(os.environ.get("BCMC_WSI_DIR", Path(LEGACY_DATA) / "WSI"))
SCORE_FILE = Path(os.environ.get("BCMC_RISKSCORE_FILE", Path(PROJ) / "results/legacy/04_AIScore/riskscore.csv"))''')
x=x.replace('os.path.join(PROJ, "data", "WSI", "**", "*.svs")', 'str(SLIDE_ROOT / "**/*.svs")')
# Cache validity must include source files and feature extraction settings.
x=x.replace('if os.path.exists(_feat_file) and os.path.exists(_meta_file):',
'''_cache_manifest = os.path.join(OUT, "feature_cache_manifest.json")
_spec = {"slides": [{"path":str(Path(s).resolve()),"bytes":os.path.getsize(s),"mtime_ns":os.stat(s).st_mtime_ns} for s in slides],
         "TILE":TILE,"TARGET_MPP":TARGET_MPP,"MAX_TILES_PER_SLIDE":MAX_TILES_PER_SLIDE,"weights":str(weights)}
if os.path.exists(_feat_file) and os.path.exists(_meta_file) and os.path.exists(_cache_manifest) and json.load(open(_cache_manifest))==_spec:''')
x=x.replace('meta.to_csv(os.path.join(OUT, "tile_meta.csv"), index=False)',
'''meta.to_csv(os.path.join(OUT, "tile_meta.csv"), index=False)
    Path(_cache_manifest).write_text(json.dumps(_spec,indent=2),encoding="utf-8")''')
x=x.replace('sats, vals = [], []', 'sats, vals = np.zeros(len(meta)), np.zeros(len(meta))')
x=x.replace('for _, r in grp.iterrows():','for row_i, r in grp.iterrows():')
x=x.replace('sats.append(float(sat.mean())); vals.append(float(arr.mean()))',
            'sats[row_i] = float(sat.mean()); vals[row_i] = float(arr.mean())')
x=x.replace('pca = PCA(n_components=32, random_state=42)',
            'if len(X) < 10: raise SystemExit("Need at least 10 valid tissue tiles")\npca = PCA(n_components=min(32,len(X)-1,X.shape[1]), random_state=42)')
x=x.replace('perplexity=30,', 'perplexity=min(30,max(2,(len(idx)-1)//3)),')
x=x.replace('for j in range(3):\n        axes[k, j].imshow(rep_imgs[k][j]); axes[k, j].axis("off")',
'''for j in range(3):
        axes[k, j].axis("off")
        if j < len(rep_imgs[k]): axes[k, j].imshow(rep_imgs[k][j])''')
a=x.index('# ---------------- 患者级弱监督')
x=x[:a]+'''# ---------------- Patient-separated exploratory weak supervision ----------------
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
'''
# Unknown MPP may not silently become 0.25 um/px.
x=x.replace('float(slide.properties.get("openslide.mpp-x", 0.25))','float(slide.properties["openslide.mpp-x"])')
x=x.replace('float(sl.properties.get("openslide.mpp-x", 0.25))','float(sl.properties["openslide.mpp-x"])')
p.write_text(x,encoding='utf-8')
print('REPAIRED',p.name)
