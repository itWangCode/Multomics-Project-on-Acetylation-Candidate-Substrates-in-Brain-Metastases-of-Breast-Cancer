# -*- coding: utf-8 -*-
"""
12b_tide_score.py —— 用 TIDEpy（TIDE 官方 Python 实现）计算 TCGA-COAD 的 TIDE / MDSC 分数

用途
    原文 Fig 4L 的 TIDE 评分与 Fig 4M 的 MDSC 分数均由 TIDE 网页工具
    (http://tide.dfci.harvard.edu/) 给出；网页无法离线批量调用，这里改用同一作者
    发布的官方实现 TIDEpy（https://github.com/jingxinfu/TIDEpy，pip 包名 tidepy），
    其内置的 model.pkl 与网页工具同源，输出列包含 TIDE、Responder、Dysfunction、
    Exclusion、MDSC、CAF、TAM M2、CTL 等。

输入
    temp/tide_input_TCGA_COAD.tsv —— 行 = 基因符号，列 = 样本，值为 **原始 TPM**
    （TIDEpy 内部会做 log2(x+1) 与按基因去中心，等价于网页工具的归一化步骤）

输出
    results/04_AIScore/tide_scores.csv —— 每样本一行的 TIDE 全套指标

依赖
    pip install tidepy（已装 1.3.9）

口径与偏离
    - 原文用网页工具，这里用同源官方实现 TIDEpy，cancer 参数只能取
      Melanoma / NSCLC / Other，COAD 走 "Other"（与网页工具对非黑色素瘤/非 NSCLC
      的处理一致，内部按黑色素瘤的 SD 规则近似）。
    - 输入用本项目本地 TCGA-COAD TPM（Xena 口径），非原文下载版本。
"""
import sys
import os
from pathlib import Path

import numpy as np
import pandas as pd
from tidepy import pred

PROJ = Path(os.environ.get("BCMC_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
IN = PROJ / "results" / "legacy" / "_cache" / "tide_input_TCGA_COAD.tsv"
OUT = PROJ / "results" / "legacy" / "04_AIScore" / "tide_scores.csv"

def main() -> None:
    expr = pd.read_csv(IN, sep="\t", index_col=0)
    print(f"[input] {expr.shape[0]} genes x {expr.shape[1]} samples")
    # 显式做网页工具的归一化：log2(x+1) → 每基因减去跨样本均值，
    # 并置 ignore_norm=True，避免 TIDEpy 的自动判定因 TPM 大量 0 值而误判为“已归一化”。
    expr = np.log2(expr + 1)
    expr = expr.sub(expr.mean(axis=1), axis=0)
    res = pred.TIDE(expr, cancer="Other", pretreat=False, vthres=0, ignore_norm=True)
    res.index.name = "sample"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(OUT)
    print(f"[out] {OUT}  rows={res.shape[0]}")
    print("responders:", int(res["Responder"].sum()), "/", res.shape[0])

if __name__ == "__main__":
    main()
