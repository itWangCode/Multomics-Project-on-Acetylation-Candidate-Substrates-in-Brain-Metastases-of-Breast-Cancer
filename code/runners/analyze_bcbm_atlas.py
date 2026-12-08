"""Describe the 100 public BCBM bulk libraries of GSE322943, offline.

This is an additional cohort of brain-metastasis samples, not a fabricated
primary-versus-metastasis comparison or a survival-model validation.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import importlib.metadata as metadata
import json
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/methodology/src"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from acetylomics.atlas import (read_count_workbook,read_geo_libraries,align_libraries,
    local_hpa_mapping,map_counts_to_symbols,describe_atlas)
from acetylomics.io import sha256,write_json
from acetylomics.plotting import apply_style,save_figure,SOFT_PALETTE,SOFT_SEQUENTIAL


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--counts",type=Path)
    parser.add_argument("--metadata",type=Path)
    parser.add_argument("--annotation",type=Path)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    apply_style()
    root=args.root.resolve()
    data=root/"data/bulk/bcbm/raw/GSE322943"
    workbook=args.counts or data/"GSE322943_counts.xlsx"
    geo=args.metadata or data/"GSE322943_series_matrix.txt.gz"
    annot=args.annotation or root/"data/references/resources/HPA/rna_tissue_consensus.tsv.zip"
    prior=root/"data/references/derived/substrates_110.csv"
    out=args.out or root/"results/bcbm/atlas"
    out.mkdir(parents=True,exist_ok=True)
    sources={"count_workbook":workbook,"official_sample_metadata":geo,
             "local_ensembl_symbol_annotation":annot,"published_110_gene_prior":prior}
    manifests=[]
    for role,p in sources.items():
        if not p.exists():raise FileNotFoundError(p)
        manifests.append(dict(role=role,path=str(p.relative_to(root)) if p.is_relative_to(root) else str(p),
                              sha256=sha256(p),bytes=p.stat().st_size))
    pd.DataFrame(manifests).to_csv(out/"input_provenance.tsv",sep="\t",index=False)
    # Validate archive member CRCs without editing workbook contents.
    with zipfile.ZipFile(workbook) as z:
        bad=z.testzip()
        if bad is not None:raise ValueError("Corrupt XLSX member: "+bad)
    print("Reading and validating complete count workbook ...",flush=True)
    counts,inspection=read_count_workbook(workbook)
    print(f"Validated {counts.shape[0]} gene rows x {counts.shape[1]} sample libraries",flush=True)
    samples,rawmeta=read_geo_libraries(geo,expected_samples=100)
    samples=align_libraries(counts,samples)
    samples.to_csv(out/"samples_aligned_to_workbook.tsv",sep="\t",index=False)
    annotation,conflicts,bad=local_hpa_mapping(annot)
    conflicts.to_csv(out/"excluded_ambiguous_annotation_mappings.tsv",sep="\t",index=False)
    bad.to_csv(out/"excluded_invalid_annotation_rows.tsv",sep="\t",index=False)
    mapped,mapping=map_counts_to_symbols(counts,annotation)
    mapping.to_csv(out/"ensembl_to_symbol_mapping.tsv.gz",sep="\t",index=False)
    signature=pd.read_csv(prior).iloc[:,0].dropna().astype(str).tolist()
    results,coverage,associations,logcpm=describe_atlas(counts,mapped,samples,signature,excluded=("TAZ",))
    results.to_csv(out/"sample_qc_and_module_scores.tsv",sep="\t",index=False)
    coverage.to_csv(out/"substrate_gene_coverage.tsv",sep="\t",index=False)
    associations.to_csv(out/"prespecified_correlations.tsv",sep="\t",index=False)
    used=coverage.loc[coverage.used_for_module,"prior_gene"].tolist()
    logcpm.loc[used+["SPP1"]].to_csv(out/"substrates_and_SPP1_log2CPM.tsv.gz",sep="\t")
    # Descriptive PCA of fixed high-variance mapped genes, not a classifier.
    variable=logcpm.var(axis=1).nlargest(min(2000,len(logcpm))).index
    model=PCA(n_components=2,random_state=20261115)
    embedding=model.fit_transform(logcpm.loc[variable].T)
    pca=pd.DataFrame(embedding,index=logcpm.columns,columns=["PC1","PC2"])
    pca.index.name="sample_id"
    pca.to_csv(out/"descriptive_PCA.tsv",sep="\t")
    batch_summary=None
    if "batch" in results:
        batch_summary=results.groupby("batch",dropna=False).agg(
            specimens=("sample_id","size"),library_counts_median=("full_library_counts","median"),
            mapped_count_fraction_median=("mapped_count_fraction","median"),
            module_rank_median=("substrate109_mean_rank_percentile","median"),
            SPP1_log2CPM_median=("SPP1_log2CPM","median"))
        batch_summary.to_csv(out/"reported_batch_QC_summary.tsv",sep="\t")
        fig_batch,ax=plt.subplots(figsize=(7,5),layout="constrained")
        for batch,part in results.groupby("batch",dropna=False):
            xy=pca.loc[part.index]
            ax.scatter(xy.PC1,xy.PC2,s=25,label=f"{batch} (n={len(part)})",alpha=.85)
        ax.set(title="GSE322943: PCA by reported library batch",
               xlabel=f"PC1 ({model.explained_variance_ratio_[0]:.1%})",
               ylabel=f"PC2 ({model.explained_variance_ratio_[1]:.1%})")
        ax.legend(title="Official metadata batch",frameon=False)
        save_figure(fig_batch,out/"PCA_by_reported_batch.png")
        plt.close(fig_batch)
    fig,axes=plt.subplots(2,2,figsize=(10,8),layout="constrained")
    axes[0,0].hist(results.full_library_counts/1e6,bins=18,color=SOFT_PALETTE[0],edgecolor="white")
    axes[0,0].set(title="BCBM library-size QC",xlabel="Assigned gene counts (millions)",ylabel="Libraries")
    color=axes[0,1].scatter(pca.PC1,pca.PC2,c=results.substrate109_mean_rank_percentile,cmap=SOFT_SEQUENTIAL,s=28)
    axes[0,1].set(title="Descriptive expression PCA",xlabel=f"PC1 ({model.explained_variance_ratio_[0]:.1%})",
                  ylabel=f"PC2 ({model.explained_variance_ratio_[1]:.1%})")
    bar=fig.colorbar(color,ax=axes[0,1],label="109-gene substrate-module rank score")
    # Matplotlib otherwise rasterizes a 256-level colorbar even in SVG/PDF.
    if bar.solids is not None:bar.solids.set_rasterized(False)
    axes[1,0].scatter(results.substrate109_mean_rank_percentile,results.SPP1_log2CPM,s=22,color=SOFT_PALETTE[1],alpha=.8)
    test=associations.loc[associations.variable=="SPP1_log2CPM"].iloc[0]
    axes[1,0].set(title=f"Prespecified SPP1 association: rho={test.spearman_rho:.2f}",
                  xlabel="109-gene substrate-module rank score",ylabel="SPP1 log2(CPM + 1)")
    axes[1,1].scatter(results.detected_count_rows,results.substrate109_mean_rank_percentile,s=22,color=SOFT_PALETTE[2],alpha=.8)
    axes[1,1].set(title="Technical sensitivity: detected genes",xlabel="Count rows with >0 reads",
                  ylabel="109-gene substrate-module rank score")
    fig.suptitle("GSE322943: 100 BCBM specimens; descriptive analysis",fontsize=13)
    save_figure(fig,out/"atlas_descriptive_overview.png")
    plt.close(fig)
    summary=dict(series="GSE322943",analysis="offline descriptive BCBM-only bulk counts",
        completed_utc=datetime.now(timezone.utc).isoformat(),workbook_inspection=inspection,
        analysis_code_sha256={str(p.relative_to(root)) if p.is_relative_to(root) else str(p):sha256(p) for p in [Path(__file__).resolve(),ROOT/"code/methodology/src/acetylomics/atlas.py",ROOT/"code/methodology/src/acetylomics/plotting.py"]},
        source_workbook_zip_CRC_passed=True,analysis_random_seed=20261115,
        official_samples=len(samples),sample_mapping="Exact Library name row from official series metadata, reordered by workbook IDs",
        exact_library_set_match=True,organism="Homo sapiens",tissue="BCBM",reference_assembly="GRCh38.p7 (official GEO processing description)",
        local_annotation="Existing HPA rna_tissue_consensus.tsv.zip Gene -> Gene name; Ensembl numeric versions stripped only",
        annotation_unique_stable_ids=len(annotation),annotation_conflicts_excluded=len(conflicts),
        mapped_symbols=len(mapped),mapped_count_rows=int(mapping.gene_symbol.notna().sum()),
        original_prior_genes=len(set(signature)),excluded_identifier_ambiguous_genes=["TAZ"],
        eligible_prior_genes=len(set(signature)-{"TAZ"}),measured_eligible_genes=len(used),
        missing_eligible_genes=coverage.loc[~coverage.excluded_by_identifier_policy & ~coverage.mapped_in_count_matrix,"prior_gene"].tolist(),
        full_library_count_min=int(results.full_library_counts.min()),full_library_count_max=int(results.full_library_counts.max()),
        normalization="CPM = 1e6 * mapped counts / full original count-row library total; log2(CPM+1)",
        rank_universe="All symbols unambiguously mapped by local HPA annotation, fixed across the 100 samples; within-sample ranks",
        prespecified_correlations=associations.replace({np.nan:None}).to_dict("records"),
        PCA=dict(features=len(variable),explained_variance_ratio=model.explained_variance_ratio_.tolist(),use="descriptive only"),
        reported_batches=None if batch_summary is None else batch_summary.reset_index().to_dict("records"),
        figures=dict(formats=["png","pdf","svg"],font_family="Times New Roman",pdf_fonttype=42,svg_text=True,palette="acetylomics.plotting.SOFT_PALETTE/SOFT_SEQUENTIAL"),
        software=dict(python=sys.version,packages={p:metadata.version(p) for p in ["numpy","pandas","scipy","openpyxl","matplotlib","scikit-learn"]}),
        limitations=["All 100 libraries are brain metastasis samples; no primary breast or normal controls in this count workbook",
            "GEO metadata has no survival time/event labels; no Cox/KM/prognostic model validation performed",
            "100 unique specimen/library IDs do not independently establish 100 distinct patients; linkage not supplied",
            "110 published prior genes retained as source; TAZ excluded without guessing WWTR1/TAFAZZIN alias",
            "Rank module is an unweighted transcriptional substrate module, not original 15-gene AIScore or measured acetylation",
            "Local HPA mapping does not identify the exact GENCODE release of the original STAR pipeline; unmapped rows retained in normalization denominators",
            "CPM is a transparent descriptive normalization; no TMM/DESeq2 between-group differential inference claimed",
            "Official metadata reports library batches; PCA and per-batch QC are descriptive, with no empirical batch correction or adjusted causal inference",
            "SPP1 may arise from several brain/tumor cell compartments; bulk association does not identify macrophage abundance or signaling direction",
            "Spearman P values assume independent specimens; repeated-patient linkage and clinical confounder adjustment unavailable"])
    write_json(out/"summary.json",summary)
    report=f'''# GSE322943：BCBM bulk counts 描述性分析

实际读取并校验 {counts.shape[0]:,} 个原始基因行 ×100个官方GEO匹配文库。工作簿为原始非负整数计数，完整XLSX zip CRC通过；全部样本用官方 `Library name:` 标识精确对齐，没有按列位置或模糊名字猜测。

使用已有本地HPA的Ensembl→gene symbol明确映射，得到{len(mapped):,}个symbol。仅去除Ensembl数字版本后缀；不隐含联网、不凭空补基因。映射全过程和输入SHA256另表保存。

共有{len(inspection['nonstandard_ids'])}个带 `_PAR_Y` 后缀的ID不符合本流程采用的严格Ensembl版本格式，没有猜测性折叠到X染色体同名基因；其计数仍保留在全库归一化分母中。{len(mapped):,}个映射symbol构成固定排名宇宙，未映射不等于表达为零。

保留论文原始110底物先验文件。因TAZ存在WWTR1/TAFAZZIN历史符号歧义而统一排除，冻结为109个可分析先验；本队列实测覆盖{len(used)}/109。没有将TAZ自动改为WWTR1或TAFAZZIN。

先用全部{counts.shape[0]:,}行计算每文库总量，再求CPM/log2(CPM+1)；未映射基因仍保留在分母。模块为固定映射基因宇宙中的样本内平均表达秩，未用结局筛选、拟合或定高低风险阈值。SPP1相关仅是预设的样本层面描述性关联。

本次SPP1与109基因模块的Spearman相关为 rho={test.spearman_rho:.3f}，P={test.p_value:.3f}（n=100）；在标本独立假设下未见统计支持的单调相关。两个技术QC关联另外组成检验家族并作BH校正；不把技术QC的多重校正与唯一预设生物关联任意混合。

官方元数据还报告文库batch。各批次QC和按批次着色的PCA分别保存为 `reported_batch_QC_summary.tsv` 与 `PCA_by_reported_batch.png`，用于检查技术分布；没有把PCA簇解释成生物亚型，也没有在缺乏设计信息时擅自校正批次。

本队列没有原发/正常对照，也没有可用生存时间和事件标签，因此不做病例对照差异、KM、Cox或预后模型独立验证。100个不同的文库/标本ID不单独证明100个独立患者；P值需在这一限制下解读。图中PCA只是表达分布描述，未训练分类器。

主要文件：`sample_qc_and_module_scores.tsv`、`substrate_gene_coverage.tsv`、`prespecified_correlations.tsv`、`ensembl_to_symbol_mapping.tsv.gz`、`summary.json`、`atlas_descriptive_overview.png`。

官方来源：[GSE322943](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE322943)。人类测序原始read在GHGA受控，本分析仅处理公开counts。完整限制与软件版本见summary.json。
'''
    (out/"README.md").write_text(report,encoding="utf-8")
    print(json.dumps({"samples":len(samples),"raw_genes":len(counts),"mapped_symbols":len(mapped),"eligible_coverage":len(used),
                     "SPP1_spearman_rho":float(test.spearman_rho),"out":str(out)},ensure_ascii=False),flush=True)


if __name__=="__main__":main()
