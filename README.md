# 高木函数水平集 · Takagi level sets

本仓库整理经典高木函数的水平集研究，包含中文推导、英文论文草稿、文献、计算数据和验算程序。

对高度 $y$，记 $L(y)=\{x\in[0,1]\mid T(x)=y\}$。研究从 Knuth 关于有理高度的问题出发，涉及原像个数、可数无穷水平集的高度集合、回零秩与 Borel 可测性。

## 阅读入口

| 主题 | 材料 |
| --- | --- |
| 研究进度 | [证明、猜想、排除的思路和计划](progress.md) |
| 有理高度 | [水平集判据与反例](高木函数恰可数无穷水平集的判据与Allaart引理的反例.md) · [奇分母与导集秩](奇分母与导集秩.md) |
| Hausdorff 维数 | [满维定理修订稿](output/pdf/满维定理-独立复审修订稿.pdf) · [无穷拼接专项审查](满维定理的无穷拼接专项审查%202026-12-12.md) |
| 描述集合论 | [中文修订稿](回零秩与非Borel性-审稿修订稿.md) · [反方审稿记录](回零秩与非Borel证明的反方审稿-2026-12-13.md) |
| 英文论文第二版 | [The descriptive complexity of Takagi level sets](output/pdf/Takagi-non-Borel-v2/Takagi-level-sets.pdf) · [LaTeX 源码](output/pdf/Takagi-non-Borel-v2/main.tex) · [复现说明](output/pdf/Takagi-non-Borel-v2/README.md) |
| 第 5 节复核 | [中文报告](英文稿第5节独立复核与三步构造.md) · [第二版完整包](output/pdf/Takagi-non-Borel-v2.zip) · [保留的英文初稿](output/pdf/Takagi-non-Borel-draft/Takagi-level-sets.pdf) |
| 文献核查 | [文献索引](文献/文献索引.md) · [满维定理查重](文献/2026-12-12%20满维定理文献查重与更正.md) · [非 Borel 问题查重](文献/2026-12-13%20高木函数非Borel主定理国际文献查重.md) |

## 重现英文稿附录的有限验算

在仓库根目录运行以下命令。需要 Python 3.10 或更高版本，仅使用标准库。

```sh
python -B output/pdf/Takagi-non-Borel-v2/verify.py
```

[验算记录](output/pdf/Takagi-non-Borel-v2/verification.txt)列出了短词、起步词及参数样例的检查结果。一般参数下的证明和无穷拼接论证见论文正文。

[计算](计算/)目录含推导笔记、程序和数据表。[满维定理原始检索记录](tmp/priority1212/)和[非 Borel 问题原始检索记录](tmp/borel1213/)保留了文献查询结果，供复查。

本仓库为高木函数研究档案。论文为研究草稿，尚待外部同行核查。早期草稿和阶段性报告可能已由后续版本修正。第三方文献保留原署名与来源。
