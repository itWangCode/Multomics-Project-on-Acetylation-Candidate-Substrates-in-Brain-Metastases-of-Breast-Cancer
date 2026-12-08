"""Create an offline-readable report from measured outputs, never invented values."""
from pathlib import Path
from datetime import datetime
import html
import json
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]


def table(df):
    return df.to_html(index=False,escape=True,float_format=lambda x:f"{x:.4g}",border=0,classes="data")


def read_json(path):
    return json.loads((ROOT/path).read_text(encoding="utf-8"))


def main():
    bulk=read_json("results/bcbm/bulk/summary.json")
    spatial=read_json("results/bcbm/spatial/summary.json")
    sc=read_json("results/bcbm/single_cell/run_metadata.json")
    sc_coverage=pd.read_csv(ROOT/"results/bcbm/single_cell/substrate_coverage.csv")
    sc_measured=int(sc_coverage.groupby("patient").used_in_signature.sum().min())
    coad=pd.read_csv(ROOT/"results/coad/validation/coad_validation_metrics.csv")
    modules=pd.read_csv(ROOT/"results/bcbm/bulk/tables/module_tests.tsv",sep="\t")
    external_brier=bulk['classifier']['GSE43837']['brier']
    classifiers=pd.DataFrame([{"队列":k,"评价":v['evaluation'],"样本数":v['n'],"AUC":v['auc'],
        "95%CI":f"{v['auc_ci95_cluster_bootstrap'][0]:.3f}–{v['auc_ci95_cluster_bootstrap'][1]:.3f}",
        "balanced accuracy":v['balanced_accuracy_at_0.5'],"Brier":v['brier']} for k,v in bulk['classifier'].items()])
    coverage=[
        ("论文与52份原流程源码","已审阅 / 修复或明确阻断不可靠入口","见逐文件审计；没有把被阻断模块称为已跑通"),
        ("配对与独立bulk表达","已实际运行","GSE125989 16对；GSE43837 19+19 HER2+"),
        ("模块/分型/Reactome/分类验证","已实际运行","嵌套患者CV、冻结外部验证，含全部检验结果"),
        ("COAD存量预后模型","已实际运行","436训练患者；两个外部队列；外部效能不足"),
        ("CPTAC背景RNA/蛋白关联","已实际运行","10癌种、277酶×癌种检验；非BCBM蛋白组"),
        ("人体BCBM单细胞","已实际运行",f"{sc['patients']}独立患者，{sc['included_cells']:,} cells；全counts QC及作者注释描述"),
        ("人体BCBM空间","已实际运行","1患者，4292 spots；H&E、真实坐标、Moran统计"),
        ("BCBM RNA-seq图谱","已实际运行","100份文库，109个无歧义先验可测；批次与SPP1描述"),
        ("乳腺癌远处复发生存方法","已实际运行","GSE2034 286患者/107事件；训练内调参与固定holdout，不是BCBM术后终点"),
        ("脑转移术后生存模型","临床终点未齐","BCBM公开counts不代表已取得可关联的术后time/event"),
        ("泛癌MAF/完整ASI重训练","未执行","缺泛癌原始矩阵/完整标签特征；当前复用文献候选先验"),
        ("SpaCET/COMMOT/CellChat完整推断","未执行新疾病完整推断","描述性表达不能冒充细胞比例、定向通讯或因果验证"),
        ("BCBM WSI深度学习/免疫治疗疗效","未执行","缺匹配WSI-转录组及真实疗效终点")]
    coverage=pd.DataFrame(coverage,columns=["模块","状态","解释"])
    links=[("论文方法映射","../knowledge_base/01_paper_to_workflow.md"),("统计契约","../knowledge_base/02_statistical_contract.md"),
        ("复用说明","../knowledge_base/03_reuse_in_another_project.md"),("bulk代码审计","bulk_code_audit.md"),
        ("新流程独立复核","new_workflow_review.md"),("单细胞/空间审计","single_spatial_code_audit.md"),
        ("基因ID规则","gene_identifier_policy.md"),("生存优化核查","survival_optimizer_review.md"),
        ("运行入口","../code/run_pipeline.py"),("配置","../configs/bcbm.json")]
    navigation=" · ".join(f'<a href="{u}">{html.escape(t)}</a>' for t,u in links)
    images=[(p.stem,"../"+p.relative_to(ROOT).as_posix()) for p in sorted((ROOT/"results").rglob("*.png"))]
    figure_cards=''.join(f'<div class="card"><h3>{html.escape(t)}</h3><p><a href="{u[:-4]}.pdf">可编辑PDF</a> · <a href="{u[:-4]}.svg">可编辑SVG</a></p><img src="{u}" alt="{html.escape(t)}"></div>' for t,u in images)
    extra=""
    for name,path in [("GSE12276 已知复发人群的冻结分数迁移","results/bcbm/relapse_transfer/summary.json"),
                      ("GSE2034 任意复发方法演示","results/background/GSE2034/summary.json"),
                      ("100份BCBM表达文库图谱","results/bcbm/atlas/summary.json")]:
        if (ROOT/path).exists():
            d=read_json(path);extra+=f"<h3>{html.escape(name)}</h3><pre>{html.escape(json.dumps(d,ensure_ascii=False,indent=2))}</pre>"
    refs=[("原论文","https://doi.org/10.1038/s41698-026-01629-1"),
          ("GSE125989","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125989"),
          ("GSE43837","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43837"),
          ("GSE186344","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186344"),
          ("空间病例原始诊断","https://www.ncbi.nlm.nih.gov/biosample/SAMN20082915"),
          ("GSE322943","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE322943")]
    source_links=" · ".join(f'<a href="{u}">{t}</a>' for t,u in refs)
    content=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>BCMC 分析交付报告</title>
<style>body{{margin:0;background:#eef3f6;color:#173144;font:16px/1.75 'Microsoft YaHei','Segoe UI',sans-serif}}main{{max-width:1180px;margin:auto;padding:36px}}h1{{font-size:32px;line-height:1.3}}h2{{margin-top:36px;border-top:1px solid #cbd8e0;padding-top:20px}}a{{color:#08678a}}.card{{background:white;padding:24px;border-radius:10px;margin:18px 0;box-shadow:0 3px 12px #00000006}}.warning{{border-left:5px solid #b47722;background:#fff9ed;padding:18px}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{padding:10px;border-bottom:1px solid #dce5eb;text-align:left;vertical-align:top}}th{{background:#e8f0f4}}img{{max-width:100%;height:auto;background:white}}pre{{white-space:pre-wrap;overflow-wrap:anywhere;background:#f4f7f9;padding:16px;font-size:12px}}.muted{{color:#536d7e}}nav{{font-size:14px}}@media(max-width:700px){{main{{padding:16px}}.card{{padding:14px}}table{{display:block;overflow:auto}}}}</style>
<main><p class="muted">BCMC · 可审计的疾病方法迁移</p><h1>乳腺癌脑转移<br>乙酰化候选底物相关转录研究</h1><nav>{navigation}</nav>
<div class="warning"><b>已运行的数据支持有限结论：</b>组织分类存在内部区分信号，但外部校准较差；底物总体模块未经多重校正显著验证。COAD旧方法的外部预后效能也未复现。所有阴性与不一致结果保留。本项目没有直接测量乙酰化活性，不能据此证明因果、临床疗效或脑转移术后预后。</div>
<h2>目录与复现</h2><div class="card"><p>全部输入位于data（bulk、single_cell、spatial、proteomics、references分类）；代码在code；结果在results；方法说明在knowledge_base；日志、环境和校验清单分别存放。</p><pre>cd BCMC\npython code/run_pipeline.py\npython -m unittest discover -s code/methodology/tests -v</pre><p>下载是单独明确的步骤。默认入口对本地数据执行验证与分析，任一执行失败会记录并返回非零退出码。未具备输入的高级模块明确列为未执行。</p></div>
<h2>BCBM bulk结果</h2><div class="card"><p>共同测量背景 {bulk['shared_rank_universe']} 个基因；文献110底物中 {bulk['signature_genes_available']} 个在排除歧义TAZ后纳入两平台评分。发现为16对同患者标本；外层整对留出，内层选择L2惩罚强度。验证为独立HER2+组织，未参与训练、选模或阈值选择。</p>{table(classifiers)}<p>外部Brier={external_brier:.3f}，高于本病例对照数据常数0.5预测的0.25基线。AUC不代表预测概率已校准。bootstrap区间基于固定预测，未完全包含内部CV重训依赖。</p>{table(modules)}</div>
<h2>存量COAD验证</h2><div class="card">{table(coad)}<p>两个外部队列的C-index区间包含0.5。未翻转验证风险方向，也未用外部成绩挑模型。GEO逐例OS与原始series matrix核验一致；TCGA时间单位源文件缺失，绝对时间结论受限。</p></div>
<h2>细胞与空间证据</h2><div class="card"><p>单细胞{sc['patients']}名患者共{sc['included_cells']:,}个保留细胞，按作者注释描述患者级细胞谱。原始110项候选中{sc_measured}项纳入评分（含TAZ歧义排除）；不将上皮或中位分数自动判为恶性。SPP1在星形胶质细胞和作者注释巨噬细胞中均广泛表达，不能当作巨噬细胞特异标签。空间病例为GSE179572/GSM5420753，原始诊断breast carcinoma。质控前{spatial['spots_before_qc']}、后{spatial['spots_after_qc']}个点，独立病人只有1名。</p><p>底物模块与SPP1表达描述性Spearman ρ={spatial['descriptive_spearman_module_SPP1']:.3f}；校正深度/复杂度后的残差ρ={spatial['descriptive_spearman_qc_residuals']:.3f}。该病例没有重复出原论文的正向关联；这不能反推为病人群体的反向机制。混合spot的SPP1表达不等于SPP1巨噬细胞数量。</p></div>
<h2>方法覆盖与未完成项</h2><div class="card">{table(coverage)}</div>
<h2>全部分析图形：PNG / PDF / SVG</h2><p>Times New Roman；柔和配色；SVG保留文字，PDF嵌入TrueType字体。H&E保留原始位图底图，分析叠加层为矢量。<a href="figure_quality.json">字体与渲染核验</a></p>{figure_cards}
<h2>补充队列与迁移检查</h2>{extra}<h2>原始来源</h2><p>{source_links}</p><p class="muted">完整统计表、模型、逐样本预测、软件版本与文件SHA256均随项目交付。报告只读取实际落盘的结果。</p></main></html>'''
    reports=ROOT/"reports";reports.mkdir(exist_ok=True)
    (reports/"analysis_report.html").write_text(content,encoding="utf-8")
    (reports/"figures.html").write_text('<!doctype html><meta charset="utf-8"><title>BCMC Editable Figures</title><style>body{max-width:1100px;margin:40px auto;font-family:Times New Roman,serif;color:#34454d;background:#f4f7f8}img{max-width:100%}.card{background:white;margin:20px 0;padding:24px}a{color:#648A9E}</style><h1>BCMC: editable PDF / SVG figures</h1><p>Times New Roman; soft palette. Original H&amp;E images remain raster backgrounds.</p>'+figure_cards,encoding="utf-8")
    coverage.to_csv(reports/"method_coverage.tsv",sep="\t",index=False)
    print("Created reports/analysis_report.html")


if __name__=="__main__":main()
