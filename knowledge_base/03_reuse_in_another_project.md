# 在另一个项目调用

## 文件组织

`data/`只放输入/中间数据，`code/`只放代码，`results/`放分析结果，`configs/`放分析配置，`reports/`放审计和解读，`logs/`放运行日志，`manifests/`放校验清单。保留原始数据为不可变输入，预处理结果单独保存并可重建。

## 调用接口

将`code/methodology/src`加入PYTHONPATH，或在新项目虚拟环境执行 `python -m pip install -e <BCMC路径>/code/methodology`。后者只安装小型方法包，不要求安装整个单细胞生态。

```python
from acetylomics.io import read_series, read_annotation, gene_expression, pair_columns
from acetylomics.stats import differential, bh, rank_module, cindex, ora
from acetylomics.models import nested_paired_classifier
from acetylomics.pipeline import run

run("configs/my_disease.json")
```

`pipeline.run`目前是“配对发现 + 独立原发/脑转移组织验证”的执行器。通用IO、统计、模块和模型函数可独立调用；换其他疾病或标签时还需修改group定义/任务契约，不要只改疾病显示名。

## 新项目最短路径

1. 复制`configs/bcbm.json`，指定新的文件路径、角色、量纲、配对设计及先验集合；补全官方来源证据。
2. 准备GEO series matrix、匹配平台annotation、样本表。非GEO输入先转换成`gene × sample`表达DataFrame和同样规范的样本表，不要伪装为GEO。
3. 运行下载校验和metadata核对，先确认终点，再决定分类或生存任务。
4. 执行差异/模块/预设建模；冻结模型后只评价外部队列。
5. 单细胞先以counts总库作QC/归一化；空间必须同时提供原始坐标和图像缩放因子。
6. 阅读`run_status.json`及审计文档，不将未运行/缺输入模块默认为完成。

## 安装与兼容

主方法包最低Python3.10；本次锁定实际包版本在`environment/`。跨平台表达支持已log2或明确正值线性芯片强度；counts需先使用适合计数的标准差异分析（例如edgeR/DESeq2/voom），不能把raw counts塞进本执行器的t检验。

原COAD脚本需另行满足R依赖及缺失输入；校验通过的轻量COAD重运行有独立入口。缺qs2、Seurat或外部目录会清楚失败，不自动将未跑数据改成随机样本。

回归检查 `python -m unittest discover -s code/methodology/tests -v` 验证配对重排、固定风险方向、BH、多重metadata、歧义探针和患者分割。增加新输入适配器时请相应加入失败条件测试。
