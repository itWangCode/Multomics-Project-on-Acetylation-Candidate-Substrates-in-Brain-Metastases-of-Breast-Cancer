# 数据目录与推荐用途

原始文件保持来源内容；`processed` 保存可重建的预处理数据。完整文件大小与 SHA256 见 `../manifests/file_inventory.tsv`，下载 URL 和容器完整性见各下载清单。校验通过说明文件可完整读取，不保证临床信息完整或数据无生物学偏倚。

| 分类目录 | 数据与推荐角色 | 关键限制 |
|---|---|---|
| `bulk/bcbm/raw/GSE125989` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125989)，16例原发乳腺癌/脑转移配对，发现队列 | FFPE、小样本、治疗和采样时间混杂；已log2 |
| `bulk/bcbm/raw/GSE43837` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43837)，19脑转移+19原发，独立方向/分类验证 | HER2+、非配对；线性MAS5需log2 |
| `bulk/bcbm/raw/GSE12276` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12276)，204原发组织，已知复发部位；冻结组织分数的次要迁移检查 | 按复发选择，16例脑受累；不能估计一般人群脑转移绝对风险 |
| `bulk/bcbm/raw/GSE2034` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034)，286原发乳腺癌，真实远处复发time/event | 乳腺癌背景生存方法演示，终点不是脑转移术后生存；逐例表107事件与摘要106不一致 |
| `bulk/bcbm/raw/GSE322943` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE322943)，100脑转移RNA-seq counts | 适合BCBM图谱与模块描述；公开GEO未提供可关联OS/event；受控reads未下载 |
| `bulk/bcbm/raw/platforms` | GPL571/1352/570/96的官方芯片注释 | GEO注释为历史版本；多基因探针排除；TAZ另按歧义策略排除 |
| `bulk/bcbm/metadata` | 原始重复样本字段、规范样本表、GSE2034原始临床表和终点合同 | 保留raw和规范列，不擅自构造缺失终点 |
| `bulk/bcbm/manifests` | 公开bulk文件下载、SHA256、gzip/XLSX CRC与表格维度 | 记录验证时间，不能冒充最初下载时间 |
| `bulk/bcbm/processed` | gene×sample log2表达等中间数据 | 重新运行可生成，不能混入raw目录 |
| `single_cell/bcbm/GSE186344` | [GEO原始记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186344)，3名独立人体乳腺脑转移，counts/条形码/基因/作者注释12个文件 | 排除鼠、其他癌种及同病例重复；没有原发对照或患者临床终点 |
| `spatial/bcbm/GSE179572` | GSM5420753，1例breast carcinoma脑转移，Visium counts、真实坐标、H&E | [原始诊断](https://www.ncbi.nlm.nih.gov/biosample/SAMN20082915)；单病例，不把spot当患者重复 |
| `bulk/coad` | 用户已有TCGA与GSE17536/29621缓存、两个GEO原矩阵 | 验证方法用，不能视为BCBM；TCGA上游临床时间单位未独立证实 |
| `single_cell/coad` | 用户已有GSE236581大矩阵与单细胞缓存 | 原始全流gzip及975,275条形码已核对；旧缓存只有55,539细胞，非同一规模 |
| `spatial/coad` | 用户已有COAD空间缓存 | 原始切片/完整依赖不齐，高级模块没有全部重跑 |
| `proteomics/CPTAC` | 用户已有10癌种RNA/蛋白cct矩阵 | 乳腺癌背景RNA-蛋白关联，不是脑转移蛋白组；上游来源清单不完整 |
| `references/article_supp` | 原文全文提取、图像、原始补充表 | [论文DOI](https://doi.org/10.1038/s41698-026-01629-1) |
| `references/derived` | 补充表解析和原110候选先验 | 保留110原表；实际评分先排除歧义TAZ，再记录可测覆盖 |
| `references/resources` | STRING、Pfam、HPA、KEGG、Reactome等 | 并非完整ASI四类原始特征；不得称已完整重训原ASI |

失败下载（截断gzip、验证码HTML）只保存在 `../logs/failed_downloads`，不作为分析输入。
