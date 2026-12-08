# -*- coding: utf-8 -*-
"""
41_make_wechat_long.py —— 生成公众号复现长图

用途
    把 results/figures/Fig1–Fig7.png 竖排成一张适合公众号阅读的长图，
    每张整图缩放后居中、上下留白，输出 PNG（无损）与 JPG（体积小）。

输入
    results/figures/Fig1.png … Fig7.png（由 40_make_fig_composites.py 生成）

输出
    results/00_wechat/reproduction_figures_long.png
    results/00_wechat/reproduction_figures_long.jpg

说明
    只做排版，不改图内内容；每张整图自带标题，因此不再额外加文字。
"""
from pathlib import Path
import os

from PIL import Image

PROJ = Path(os.environ.get("ACETYLOMICS_ROOT", Path(__file__).resolve().parents[2]))
FIG = PROJ / "results" / "legacy" / "figures"
OUT = PROJ / "results" / "legacy" / "00_wechat"
OUT.mkdir(parents=True, exist_ok=True)

WIDTH = 1600          # 长图宽度（等比缩放，不压扁）
MAX_H = None          # 不限制单图高度：整图是竖长的，压高度会把面板挤成一条
GAP = 60              # 图与图之间的留白
MARGIN = 30           # 左右留白

names = [f"Fig{i}" for i in range(1, 8)]


def load(p: Path) -> Image.Image:
    im = Image.open(p).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")


blocks = []
for n in names:
    p = FIG / f"{n}.png"
    if not p.exists():
        print("MISSING:", p)
        continue
    im = load(p)
    scale = (WIDTH - 2 * MARGIN) / im.width
    if MAX_H is not None:
        scale = min(scale, MAX_H / im.height)
    w, h = int(im.width * scale), int(im.height * scale)
    blocks.append(im.resize((w, h), Image.LANCZOS))
    print(n, "->", (w, h))

if not blocks:
    raise SystemExit("No verified source figures found; refusing to generate an empty report")
total_h = MARGIN + sum(b.height + GAP for b in blocks) + MARGIN
canvas = Image.new("RGB", (WIDTH, total_h), "white")
y = MARGIN
for b in blocks:
    x = (WIDTH - b.width) // 2
    canvas.paste(b, (x, y))
    y += b.height + GAP

png = OUT / "reproduction_figures_long.png"
jpg = OUT / "reproduction_figures_long.jpg"
canvas.save(png, dpi=(144, 144))
canvas.save(jpg, quality=90, dpi=(144, 144))
print("saved:", png, canvas.size, png.stat().st_size // 1024, "KB")
print("saved:", jpg, jpg.stat().st_size // 1024, "KB")
