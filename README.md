# 高木函数水平集 · Takagi level sets

本仓库整理经典高木函数的水平集研究，包含中文推导、英文论文草稿、文献、计算数据和验算程序。

对高度 $y$，记 $L(y)=\{x\in[0,1]\mid T(x)=y\}$。研究从 Knuth 关于有理高度的问题出发，涉及原像个数、可数无穷水平集的高度集合、回零秩与 Borel 可测性。

## 2026 年 12 月 15 日的研究稿

| 主题 | 材料 |
| --- | --- |
| 近期论文 | [检索报告与相关性判断](文献/复查-2026-12-15/报告.md) · [查询记录](文献/复查-2026-12-15/查询清单.tsv) |
| 第二版复核 | [无穷路径、Assouad 维数及两种秩与最后导集点数的联合分类](英文稿无穷路径与水平集秩复核.md) |
| 局部类计数与有理高度 | [英文研究稿](output/pdf/Takagi-local-classes/Takagi-local-classes.pdf) · [源码](output/pdf/Takagi-local-classes/main.tex) |
| 正维数的计数、选择与阈值复杂度 | [英文研究稿](output/pdf/Takagi-positive-dimensions/Takagi-positive-dimensions.pdf) · [源码](output/pdf/Takagi-positive-dimensions/main.tex) |
| 维数谱、占用测度、右端展开 | [34 页英文研究稿](output/pdf/Takagi-dimension-spectra/Takagi-dimension-spectra.pdf) · [源码](output/pdf/Takagi-dimension-spectra/main.tex) |
| 基础谱公式和计算证明 | [中文基础推导](高木函数局部与整体维数谱-中文证明.md) · [精确计数](计算/局部维数谱/) · [局部谱临界参数](计算/局部维数谱/临界参数证明.md) |
| 三进制 Delange 函数 | [闭球覆盖常数](三进制水平集的Assouad维数.md) · [手算证明](三进制末态的手算证书.md) · [有限验算](计算/verify_ternary.py) · [运行结果](计算/ternary-verification.txt) |

**维数谱稿的阅读顺序**　用 $H$ 统计非负横坐标下自身局部类的维数，用 $F$ 统计含合格局部类的高度，用 $f$ 统计整条水平集达到阈值的高度。这里统计的是参数集合的 Hausdorff 维数。中文基础稿覆盖构造、谱公式和反例。英文稿第 6–13 节及 [progress.md](progress.md) 顶部给出后续证明。

- 第 1–5 节给出 $0<t<1/2$ 时的严格不等式 $0<F(t)<H(t)<f(t)<1-t$。第 6–8 节证明实解析性、负曲率和不同的初始斜率。
- 第 9–10 节给出可计算的误差界、四分之一处的整数证书及 $1.0724<-F'(0+)<1.1037$。
- 第 11 节把抽样从高度移到横坐标。几乎每个 $x$ 所在的整条水平集有连续统多个不可数局部类，上盒维数为零，Assouad 维数为 $1/2$。表中还给出了同时指定上下维数的五种谱。
- 第 12 节构造代表点集合 Hausdorff 维数为零、填充维数为 $1/24$ 的纤维。第 13 节从六个重合码出发，给出两个谱间隙在右端的三项展开。

局部类计数稿的完全序列定理依赖非 Borel 英文稿第二版的树构造。其第 6 节的有理数构造、正维数稿和三种维数谱的证明可以独立阅读。英文稿各自含单文件 LaTeX 源码，可在其目录中用 pdfLaTeX 编译两次。以上均为待外部复核的研究稿。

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
