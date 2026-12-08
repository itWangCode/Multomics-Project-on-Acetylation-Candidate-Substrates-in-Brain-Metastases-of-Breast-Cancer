# 输入输出接口与执行配方

## 分类/表达模块

表达矩阵为唯一gene×唯一sample、全有限数值，样本表至少有`sample_id, group, patient_id, pair_id`。现有执行器识别`primary_breast/primary/brain_metastasis`；其它标签需显式编写适配器。一个患者一个独立pair，非配对比较不接收重复患者。`scale`只能按原处理说明设定：`log2`不重复转换；`linear_positive`严格检查全正再log2。不同平台不直接合并强度。

`acetylomics.pipeline.run(config)`产生全基因DE、预设家族FDR、模块检验、富集、共识分型、逐样本患者外层预测和冻结模型。共同可测基因背景仅按平台ID确定，不看表型；推理必须匹配训练时背景文件的SHA256。`predict.predict(expression, model_path, universe_path)`不接收结局，平台缺基因会失败，不以0填补。

## 生存

`ridge_cox_holdout(features, clinical, definition)`要求特征行索引逐行匹配患者，clinical包括`patient_id,time,event`；definition必须有`endpoint,time_origin,time_unit,event_definition,source`。独立runner进一步保存原始字段映射和起点、单位、事件、删失证据。该接口不接受把任意复发time和脑部复发flag拼接成新的终点。

训练期内选择惩罚参数、拟合scaler与截点，测试集只评价。固定预测bootstrap区间不是完整建模不确定性；单队列holdout不是独立外部验证。临床协变量、PH假设、校准、竞争风险及独立队列验证仍是发表/部署前另外需要的分析。

## 单细胞与空间

原始counts、基因ID、条形码、作者注释必须可精确或有审计地关联。库大小分母使用全部基因counts。细胞层数据用于描述，患者才是疾病比较重复单位。未测基因、未注释细胞、冲突标签不能当零表达或自动判恶性。

空间必须提供counts、原坐标、组织内标志、H&E和尺度因子。重复symbol先聚合计数；坐标只缩放一次。当前`spatial.run`针对实际10x Visium格式。Moran只检验该切片的空间结构；无参考反卷积、无置换通讯模型时不能称细胞定量或CellChat/COMMOT结果。

## 原始ID与候选集合

`identifiers.active_prior`默认排除无稳定ID可消歧的TAZ，不猜WWTR1/TAFAZZIN。原始110、eligible109和各平台实际覆盖分开记录。新增别名必须有稳定ID和来源，不应为增加覆盖率而自动替换。

## 工作流与失败

从项目根运行`python code/run_pipeline.py`。`--stages bulk spatial`可指定模块；`--download`明确获取注册的缺失公开输入。默认离线验证、计算、报告和清单；任何阶段失败都返回非零并留下日志。入口重运行会重建相应结果，原始数据不被改写。不要同时启动两个向同一结果目录写入的运行。

环境锁定见`environment`，完整清单见`manifests`，科学覆盖见`reports/method_coverage.tsv`。legacy脚本保留审计历史，不等于默认可用流水线。当前data.table原生加载不兼容已明确阻断，见对应审计报告。
