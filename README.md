# BCMC：乳腺癌脑转移乙酰化候选底物多组学项目

所有数据、代码和结果均在本文件夹内部，目录迁移完成后无需依赖原作者D盘路径。

| 目录 | 内容 |
|---|---|
| `data/bulk/` | bulk表达、平台注释、逐队列样本表及预处理矩阵 |
| `data/single_cell/` | 人体脑转移单细胞counts/注释及原COAD单细胞数据 |
| `data/spatial/` | 空间counts、坐标、H&E及原COAD空间对象 |
| `data/proteomics/` | 已有CPTAC匹配RNA与蛋白矩阵 |
| `data/references/` | 论文全文提取件、补充表、底物先验、STRING/Pfam/Reactome等资源 |
| `code/` | 全部下载、预处理、分析、审计、测试及legacy代码 |
| `configs/` | 队列角色、文件路径、量纲、种子等配置 |
| `results/` | 计算产生的统计表、图、模型和阶段状态 |
| `reports/` | 科学审计、结果解读及未完成模块说明 |
| `knowledge_base/` | 可复用方法说明、接口和疾病迁移规范 |
| `environment/` | 实际软件版本和本地依赖信息 |
| `logs/` | 运行过程与检查记录 |
| `manifests/` | 文件目录迁移、大小、SHA256与来源校验 |

## 先看哪里

- `reports/analysis_report.html`：离线可读的结果、图形及科学边界总览。
- `data/README.md`：推荐数据集、具体目录、研究角色与限制。
- `reports/method_coverage.tsv`：实际运行与缺输入模块的逐项状态。
- `reports/bulk_code_audit.md`、`reports/single_spatial_code_audit.md`：原流程问题及修复。
- `knowledge_base/README.md`：可以供其它项目调用的方法库和输入输出契约。
- `reports/figure_quality.json`：三格式、字体嵌入、SVG文字与PDF渲染检查。

## 运行

在当前工作区执行：

```powershell
cd BCMC
python code/run_pipeline.py
```

默认使用已经下载的数据离线验证并计算。仅跑部分模块可用 `python code/run_pipeline.py --stages bulk spatial`。明确补下载缺失公开输入可加 `--download`；不会获取受控GHGA数据。原始输入不会被修改，重跑会重建对应结果。

Python实际版本和包锁在`environment`，R验证需Rscript及项目本地qs2/glmnet。方法包可在独立环境安装：`python -m pip install -e "./code/methodology[spatial,atlas,quality]"`。图形PDF核验还需Poppler的`pdftoppm`在PATH；本机使用已有Codex PDF运行时完成核验，未改系统环境。可用`BCMC_QA_PYTHON`指定含pypdf的核验解释器。真实Times New Roman字体是出图前提，缺失时明确失败，不能偷偷替换字体。跨平台需自行合法安装该字体。

所有本次分析图同时输出同名`.png`、`.pdf`、`.svg`，位于各模块结果目录；PNG作预览，PDF嵌入Times New Roman，SVG保留文字与矢量图元。统一柔和配色在`code/methodology/src/acetylomics/plotting.py`。空间H&E是原始位图，叠加分析层保持矢量，不能将位图宣称为可编辑组织结构。

## 已纳入的分析

配对发现16例、独立HER2+验证38组织、GSE12276冻结分数迁移、100例BCBM counts图谱、3例BCBM单细胞、1例BCBM空间、10癌种CPTAC背景及存量COAD嵌套/外部验证。GSE2034只作为有真实time/event的远处复发生存方法演示，不是脑转移术后预后。

本项目的表达模块不是直接乙酰化活性测定；组织分类不能自动解释成未来脑转移风险。原始110候选先验不改写，TAZ因历史符号歧义暂时排除，具体可测覆盖逐队列报告。单细胞和空间不以细胞/spot代替独立患者。

## 仍有的科学与环境限制

尚缺可关联的BCBM术后生存终点、匹配WSI-转录组、真实疗效，以及完整泛癌/ASI特征输入。因此没有声称完成原论文所有高级模块或获得“完美”临床数据。CellChat/SpaCET/COMMOT完整推断没有被表达乘积/相关性替代。

`legacy`中已识别的泄漏、风险翻转、错误恶性阈值等被修复或明确阻断，但不是所有历史依赖都已兼容：本机data.table原生DLL加载故障仍在，已提供按需加载和清楚失败保护。主BCBM与已验证COAD入口不依赖该故障包，详见`reports/datatable_compatibility.md`。
