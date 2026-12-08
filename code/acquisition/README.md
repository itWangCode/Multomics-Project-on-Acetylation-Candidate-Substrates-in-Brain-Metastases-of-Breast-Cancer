# BCBM GEO 数据获取与样本合同

目标位置：`BCMC/code/acquisition/fetch_bcbm.py`；数据位置：`BCMC/data/bulk/bcbm/`。所有原始表达文件与平台注释均保留，分析不覆盖原始值。脚本只解析公开标准化表达，未重复下载 CEL 或受控测序reads。

```powershell
python BCMC/code/acquisition/fetch_bcbm.py --download
python BCMC/code/acquisition/fetch_bcbm.py
```

首条下载缺失文件并校验；第二条只做离线CRC/完整表格/样本对应校验和元数据生成。`--root` 可显式指定其它数据根目录。只有全流gzip CRC/EOF验证通过的SOFT临床源才允许构造生存结局；未通过会报错，不会用骨转移标志、脑转移标志或样本顺序生成事件时间。

|数据|核验后的设计和用途|量纲/关键限制|
|---|---|---|
|[GSE125989](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125989)|GPL571；32样本，16例原发/脑转移配对发现|官方`paired sample`字段1–16确认配对。MAS5并已log2，禁止再次log2。FFPE、治疗和亚型差异需讨论。|
|[GSE43837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43837)|GPL1352；19脑转移+19非转移原发；HER2+独立病例对照|没有同病人配对证据，按独立样本。MAS5线性值，所有值>0，分析需log2(x)。不可推广到所有亚型。|
|[GSE12276](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12276)|GPL570；204原发肿瘤；按已知复发部位选择|原始169 other、19 local、8 brain、8 brain+other。派生group将8+8合为brain_including_other，其余保留local/other。仅脑vs其他复发探索，不是前瞻风险队列。原始survival time含义和删失状态不充分，不构造OS。|
|[GSE2034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034)|GPL96；286淋巴结阴性原发乳腺癌；远处复发方法演示|matrix仅有骨复发标志，真实time/event必须来自官方family SOFT中明确命名的Patient clinical parameters表。结局是远处复发，不是脑转移特异生存。|
|[GSE322943](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE322943)|100真实BCBM bulk RNA-seq；156例多模态atlas中的bulk子集|公开counts.xlsx和GEO样本年龄/性别/部位/batch元数据；GEO无OS/event。原始reads受GHGA控制。论文官方页面HTTP403，尚未取得临床附表，不伪造生存。|

GSE43837实测61359×38；min=0.011253174、max=147691.6984，0个非正值、0个非有限值。GSE125989官方GSM处理说明标注log2 MAS5 signal。GSE12276保留原始复发字段`relapse_site_raw`，不把brain+other丢弃或误当other。

`metadata/*_raw_sample_metadata.tsv`保留GEO重复字段和全部原始值；`*_samples.tsv`为解析后合同。`manifests/download_manifest.json`记录SHA256、字节数、gzip校验、完整表格行列和原始URL；验证时间不假称最初下载时间。`dataset_registry.json`记录适用范围。官方平台注释为GEO 2016版快照，并非自动更新HGNC；多重映射探针应在下游明确排除或处理，不可直接取第一个symbol。

最终状态：四队列matrix和GPL571/1352/570/96完整通过CRC/表格校验；GSE322943 matrix完整、counts.xlsx(20,770,039字节)通过zip所有member CRC。GSE2034 family已重新完整下载65,256,217字节，全流gzip CRC通过，SHA256为1fa927dc72870434ba799041dcb6dcd292cbb77ab1eac203ea8e5d51272cd279。最终离线准备成功，临床表及endpoint合同已经生成，286例唯一病人、107远处复发事件、179删失，全部样本按GSM精确关联。该逐例原始表与GEO摘要106/180不一致，本项目保留逐例原始标签。旧截断family与reCAPTCHA网页仅作为失败下载记录，不能当作分析输入。

来源论文：GSE125989 PMID31527824；GSE43837 PMID24625110；GSE12276 PMID19421193；GSE2034 PMID15721472；新atlas PMID42049023、DOI10.1016/j.ccell.2026.03.016。GSE2034时间起点辅助核验：[Bos等原始研究的实验方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC2749247/)。
