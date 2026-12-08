# 图形复用规范

本项目14张实际分析图均有同名PNG、PDF、SVG；可从`reports/figures.html`浏览与打开源矢量文件。

```python
from acetylomics.plotting import apply_style, save_figure, SOFT_PALETTE, SOFT_SEQUENTIAL
import matplotlib.pyplot as plt

apply_style()  # 检查真实Times New Roman存在，缺失即报错
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.plot([0, 1], [0, 1], color=SOFT_PALETTE[0])
save_figure(fig, "results/example.png")  # 同时输出.png/.pdf/.svg
plt.close(fig)
```

PDF使用TrueType嵌入（fonttype42），SVG保留`text`而非把文字转轮廓。所有生成图元维持矢量，热图用pcolormesh而非imshow，连续色条也关闭自动栅格化。原始H&E只能保留为图像，分析坐标、图例、标签和点为矢量层；不能声称组织纹理可编辑。

颜色用低饱和蓝、玫瑰、绿、紫、土黄及中性色。定量连续色用柔和序列图，保留真实数值范围和图例，不为了美观隐藏阴性结果。原始组织切片颜色保持来源内容。

`code/runners/verify_figures.py --render`检查所有结果PNG是否有同名PDF/SVG、SVG可编辑文字及字体、PDF字体嵌入、意外位图层，并调用Poppler渲染PDF供目视检查。核验JSON和渲染预览在`reports`；PDF QA需pypdf/Pillow及Poppler。软件验证不能代替视觉核对和科学解释。
