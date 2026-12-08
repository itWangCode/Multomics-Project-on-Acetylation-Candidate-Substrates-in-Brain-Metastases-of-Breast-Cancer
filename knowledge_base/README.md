# 乙酰化候选底物多组学方法库

适用范围：把论文的“候选底物先验 → 转录组表型 → 临床/组织验证 → 细胞与空间解释”迁移到其他疾病。**不要求得到原论文相同方向、显著性或模型排名。**

## 阅读顺序

1. `01_paper_to_workflow.md`：论文逐模块输入、方法、输出、证据边界。
2. `02_statistical_contract.md`：配对、统计单位、泄漏、多重比较、终点。
3. `03_reuse_in_another_project.md`：配置与接口、执行命令、接入新疾病。
4. `04_evidence_gaps.md`：哪些输入缺失时必须停止，什么不能冒充替代。
5. `../reports/`：本项目审计、已运行结果与限制；`../manifests/`：文件与下载校验记录。
6. `05_input_output_contract.md`：输入输出契约、模型推理、生存终点和失败条件。
7. `06_figure_style.md`：Times New Roman、柔和配色、可编辑PDF/SVG及图形核验。

代码库在 `../code/methodology/src/acetylomics/`。这些 Markdown 记录方法决策，Python 包提供可调用函数。原论文 COAD 脚本作为经审计的 legacy 流程保存在 `../code/legacy/`，不得自动把 COAD 的模型权重、分组或临床定义用于乳腺癌。

## 最重要的语义区别

- **原文 AIScore**：在 COAD 中训练的15基因模型，不能把它的名称直接贴到110基因均值上。
- **substrate_rank_score**：本文迁移采用的候选底物相关样本内秩表达模块；不是乙酰化活性、酶活性或修饰化学计量。
- **tissue_classifier**：对已取到的原发/脑转移组织作分类；不等同于预测原发患者将来脑转移。
- **复发时间**、**脑转移时间**、**总生存时间**、**脑转移术后总生存**：各自有不同时间零点和事件，不能互换。

## 论文来源

Zhu et al., npj Precision Oncology 10:335 (2026), DOI `10.1038/s41698-026-01629-1`。全文本地提取件与图位于 `data/references/article_supp/pdf_md/`。原论文代码非完整公开，不能声称已取到作者原始全部模型。其 Methods 关于选模型既有“仅训练集内部验证”又有“最高平均C-index”措辞，本库采用更严格的训练集内部选模原则。
