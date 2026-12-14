# 典型允许分子的两类指数都至少有接近对数平方的数量

这是我的推断，不是文献里的原话。本篇加强了[此前的分组估计](inverse49_两类指数增长.md)，只使用该篇中把同余解转成指数的公式及其证明。令 \(T\) 是经典高木函数，\(L(y)=\{x\in[0,1]:T(x)=y\}\)，\(\mathfrak c\) 表示连续统基数，
\[
 B_i(p,H)=\#\{11\le h\le H:p<49h,\quad
                     \#L(p/(49\cdot2^h))=i\},
 \qquad i\in\{2,\mathfrak c\}.
\]
允许分子是正奇数 \(p\) 且 \(p\bmod7\in\{1,2,4\}\)。全文无下标的对数为自然对数。

**定理。** 任取函数 \(\omega(H)\to+\infty\)。当 \(H\to\infty\) 时，在 \(p\le H^{1/4}\) 的允许分子中，相对比例趋于 1 的分子满足
\[
                 \min\{B_2(p,H),B_{\mathfrak c}(p,H)\}
                        \ \ge\ \frac{(\log H)^2}{\omega(H)} .       \tag{1}
\]
更精确地，存在绝对常数 \(c,C>0\)，对每个充分大的固定实数 \(B\)，有
\[
 \limsup_{H\to\infty}
  \Pr_{p\le H^{1/4}\ \mathrm{allowed}}
  \left\{\min_i B_i(p,H)<c\,\frac{(\log H)^2}{\log B}\right\}
                       \le C\,\frac{\log\log B}{\log B}.             \tag{2}
\]
概率均为有限集合上的均匀概率。先固定 \(B\)，再令 \(H\to\infty\)，最后令 \(B\to\infty\) 就得到 (1)。本定理没有给出对任一事先指定的固定分子（例如 \(p=1\)）的这一增长率。

## 1. 转化为同余

对奇数 \(u>7\)，\(7\nmid u\)，写 \(u=7n+\alpha,\ 1\le\alpha\le6\)。记
\[
 A(n)=2^\ell T(n/2^\ell),\qquad
 D(n)=\ell-2s_2(n),\qquad
 Y_u=49A(n)+7\alpha D(n)+c_\alpha ,
 \qquad (c_1,\ldots,c_6)=(22,30,32,32,30,22).
\]
其中 \(s_2(n)\) 为二进数位和，\(\ell\) 为二进字长。给字前面补 \(a\) 个零，\(A\) 增加 \(an\)，\(D\) 增加 \(a\)，\(Y_u\) 增加 \(7ua\)。故 \(Y_u\bmod7u\) 与是否补零无关。后面也对偶数 \(u\) 使用这一定义。

由[一条斜率直线对应一个同余](inverse49_两类指数增长.md)，设
\[
 U=H^{1/100},\qquad 7<u\le U,\qquad
 \tfrac14\log_2 H\le t\le\tfrac12\log_2 H,\qquad
                   p2^t\equiv Y_u\pmod{7u}.                         \tag{3}
\]
对充分大 \(H\)，每个满足 (3) 的奇数 \(u\) 和整数 \(t\) 给出一个不同的可计数指数
\[
                      h=\frac{p2^t-Y_u}{7u}-t+\ell.
\]
这里 \(p\) 固定，\(\ell\) 取 \(n\) 的标准字长。若 \(\alpha\in\{1,2,4\}\)，该指数记入 \(B_2\)。若 \(\alpha\in\{3,5,6\}\)，该指数记入 \(B_{\mathfrak c}\)。

我们需找到足够多满足 \((u,Y_u)=1\) 的方向。这样在合并两个条件 \(p2^t\equiv Y_u\bmod u,\ p2^{t'}\equiv Y_{u'}\bmod u'\) 时，公共因子 \(d=(u,u')\) 会限制 \(t-t'\) 到模 \(\operatorname{ord}_d(2)\) 的单一剩余类。此前的分组法未利用这个限制。

## 2. 六位块给出的整除估计

**引理。** 存在绝对常数 \(\varepsilon>0\)。对充分大二次幂 \(Q\)，区间 \([Q,2Q)\) 中除至多 \(O(Q^{1-\varepsilon})\) 个例外以外，每个与 14 互素的 \(q\) 均满足如下结论。若 \(N\ge Q^4,\ 1\le\alpha\le6\)，则
\[
 \#\{0\le n<N:q\mid 7n+\alpha,\quad q\mid Y_{7n+\alpha}\}
                              \ll \frac Nq Q^{-\varepsilon}.        \tag{4}
\]
允许 \(n=0\) 时取全零的字。例外集合只依赖 \(Q\)。

### 2.1 寻找可独立改动的数字对

记 \(a=\log_2 Q,\ r=\lfloor a/2\rfloor,\ s=2a\)。从最低位起把前 \(r\) 个二进位分成 \(\lfloor r/6\rfloor\) 个不相交的六位块，多余高位丢弃。在均匀随机的 \(r\) 位字中，出现指定六位块 \(001000\) 的次数为二项分布。存在绝对常数 \(c_0,c_1>0\)，使次数不足 \(c_0a\) 的概率为 \(O(Q^{-c_1})\)。下面还将用到同样的估计。若 \(Z\) 是 \(m\) 个独立试验中成功的次数，每个成功概率为 \(\rho>0\)，则
\[
 \Pr(Z\le\rho m/2)
 \le e^{\rho m/2}\mathbb E e^{-Z}
 =e^{\rho m/2}(1-\rho+\rho/e)^m
 \le e^{-\rho(1/2-1/e)m}.
\]
这里取 \(\rho=1/64,\ m=\lfloor r/6\rfloor\)。

固定 \(0<\delta<\min(c_1/4,1/4)\)，令 \(J_0=\lfloor Q^\delta\rfloor\)。在 \(1\le z\le 2QJ_0\) 中，最低 \(r\) 位不满足上述次数下界的整数有 \(O(Q^{1+\delta-c_1})\) 个，因为可以按 \(2^r\) 的整块估计，末块也按整块计。每个 \(z\) 至多写成 \(J_0\) 种 \(qj\)，其中 \(1\le j\le J_0\)。所以除去 \(O(Q^{1+2\delta-c_1})\) 个 \(q\)，对剩下的每个 \(q\)，全部 \(z=qj\) 都在指定位置有至少 \(c_0a\) 个 \(001000\) 块。

固定一个这样的 \(q,z\)。让一个非负整数 \(n\) 的低 \(s\) 位先在所有字上均匀取值。写 \(w=n\bmod 2^s\)。抛开 \(w+z\ge2^s\) 的情况，概率至多 \(2QJ_0/2^s\ll Q^{-1+\delta}\)。对余下的字，比较 \(n\) 和 \(n+z\)，它们在低 \(s\) 位以上有相同的前缀 \(V\)。对两个整数都用同样的字长，定义
\[
 \Delta_z(n)=Y_{7(n+z)+\alpha}-Y_{7n+\alpha}.
\]
在这里允许补前导零来定义这个差值。由串接公式
\[
 A(VW)=2^{|W|} A(V)+D(V)[W]_2+A(W),
 \qquad D(VW)=D(V)+D(W)
\]
可知，高位对差值的贡献只有 \(49D(V)z\)，模 \(q\) 为零。因此 \(\Delta_z(n)\bmod q\) 完全由低 \(s\) 位决定，可以只用这 \(s\) 位来算。

在 \(z\) 的每一块 \(001000\) 上，若 \(w\) 的相应块是
\[
                  P\ 0\ R\ 0,\qquad P,R\in\{01,10\},
\]
就称这一块可用，书写次序从高到低。每块可用的概率为 \(1/16\)，不同块相互独立。由上面的二项估计，除去概率 \(O(Q^{-c_2})\) 的情形，至少有 \(c_3a\) 个可用块，其中 \(c_2,c_3>0\) 为绝对常数。

加上 \(z\) 时，即使有来自下方的进位，最右的 0 也会吸收它，所以这块变成
\[
                            P\ 1\ R\ b ,
                     \qquad b\in\{0,1\}.
\]
块顶没有进位。两对数字 \(P,R\) 均保持原样。它们各自交换 \(01\leftrightarrow10\) 不影响任何块的进位，也不改变两字中任何其他数字对以前的前缀盈余，因为 \(D(01)=D(10)=0\)。

设某个数字对的最右位在位置 \(i\)（最低位为位置 0）。把 \(01\) 换成 \(10\) 时，这个字的 \(A\) 增加 \(2^iD_{\rm pre}\)，因为 \(A(01)=A(10)=2\)，其中 \(D_{\rm pre}\) 为该对以前的前缀盈余。故对差值 \(\Delta_z(n)\) 的改变量为
\[
            49\cdot 2^i\big(D_{\rm pre}(w+z)-D_{\rm pre}(w)\big).
\]
括号内是偶数。对 \(R\) 而言它比对 \(P\) 时小 2，原因是两对之间的 0 变成 1。因此每个可用块中恰有一对使括号内为 \(2\bmod4\)。

先揭示哪些块可用以及所有未用块的各位，在可用块内只保留两对的方向未知。可用块内各对的方向相互独立、等概率。上述进位、是否有 \(w+z\ge2^s\) 及每对对应的前缀盈余差均已确定。每一可用块保留刚选出的那一对，固定另一对。余下至少 \(c_3a\) 个独立选择，对差值的改变量有互不相同的二进赋值 \(i+1\)。两份选择若不同，只看差异项里二进赋值最小的一项便知总变化不为零。总变化的绝对值至多
\[
                              98s\sum_{i<r}2^i< Q\le q
\]
对充分大的 \(Q\) 成立。所以这些值模 \(q\) 也两两不同。于是对均匀的低 \(s\) 位，发生进位到高位或 \(\Delta_z(n)\equiv0\bmod q\) 的概率至多
\[
                O(Q^{-1+\delta}+Q^{-c_2}+2^{-c_3a})=O(Q^{-c_4})
\]
对某个 \(c_4>0\) 成立。

### 2.2 从差值回到原同余

令 \(n_0\) 为 \(7n_0+\alpha\equiv0\bmod q\) 的最小非负解。写 \(n=n_0+qm\)，\(0\le m<M\)，其中 \(M=N/q+O(1)\gg Q^3\)。记
\[
                      f(m)=1_{\{q\mid Y_{7(n_0+qm)+\alpha}\}}
\]
并在 \(m\ge M\) 时继续按同一公式定义。因 \(q\) 为奇数，在任意连续 \(M\) 项中，\(n_0+qm\bmod 2^s\) 遍历完整周期后至多余下 \(2^s\) 项，故上面的概率估计至多增加 \(O(2^s/M)=O(Q^{-1})\)。对 \(1\le j<j'\le J_0\)，若 \(f(m+j) f(m+j')=1\)，则以 \(n=n_0+q(m+j)\)、\(z=q(j'-j)\) 代入，必有 \(\Delta_z(n)\equiv0\bmod q\)。这是因为补零对两个 \(Y\) 的改变量均被 \(q\) 整除。因此
\[
             \frac1M\sum_{0\le m<M}f(m+j)f(m+j')
                          \ll Q^{-c_4}+Q^{-1}.
\]
平移 \(j\) 使均值改变至多 \(2J_0/M\)。用均方控制均值，得
\[
 \frac1M\sum_{m<M} f(m)
 \le \left[\frac1M\sum_{m<M}
          \left(\frac1{J_0}\sum_{j=1}^{J_0}f(m+j)\right)^2\right]^{1/2}
       +O(J_0/M)
 \ll (J_0^{-1}+Q^{-c_4}+Q^{-1})^{1/2}+J_0/M .
\]
结合例外 \(q\) 的数量估计，取充分小的 \(\varepsilon>0\) 即得 (4)。

## 3. 选择公共因子受控的方向

记 \(\mathcal R_B=\{n\ge1:n\text{ 没有不超过 }B\text{ 的素因子}\}\)，包含 1。以下只用三个初等估计，先给出证明。素数以 \(q\) 表示。对 \(x\ge3\)，有
\[
 \sum_{q\le x}\frac{\log q}q=\log x+O(1),\qquad
 \prod_{q\le x}(1-1/q)^{-1}\asymp\log x.                         \tag{5}
\]
首先，\(m<q\le2m\) 的所有素数都整除 \(\binom{2m}m\le4^m\)，故按二次幂分组有 \(\sum_{q\le x}\log q\ll x\)。在
\[
 \log(\lfloor x\rfloor!)=\sum_{q^j\le x}
                       \lfloor x/q^j\rfloor\log q
\]
中，\(j\ge2\) 的总贡献至多 \(x\sum_{q\ge2}\log q/[q(q-1)]=O(x)\)。\(j=1\) 时去掉取整的总误差为 \(O(x)\)。另一方面对 \(\log t\) 做积分比较给出左端为 \(x\log x+O(x)\)，得 (5) 第一式。分部求和给 \(\sum_{q\le x}q^{-1}=\log\log x+O(1)\)，展开对数即得第二式。

以下先固定 \(B\) 再令 \(U\to\infty\)。周期集 \(\mathcal R_B\) 的密度为
\[
                        \beta_B=\prod_{q\le B}(1-1/q)\asymp1/\log B .
\]
其与模 7 的每个非零剩余类的交集密度都为 \(\beta_B/6\)，因为 \(B\ge7\)。这是对 \(\prod_{q\le B} q\) 使用中国剩余定理。对任一固定的周期集，按完整周期计数到 \(x\) 为其密度乘 \(x\) 加 \(O_B(1)\)，再分部求和得到倒数和为密度乘 \(\log x\) 加 \(O_B(1)\)。尤其有
\[
 R_B(U)=\sum_{\substack{a\le U\\a\in\mathcal R_B}}\frac1a
                      \ll\frac{\log U}{\log B}                       \tag{6}
\]
对充分大的 \(U\) 成立，隐常数绝对，起始 \(U\) 可依赖 \(B\)。

对每个 \(\alpha\in\{1,\ldots,6\}\)，令 \(\mathcal U_\alpha\) 是满足下列条件的方向 \(u\) 的集合。
\[
 U^{0.63}<u\le U,\qquad u\equiv\alpha\pmod7,\qquad
 u\in\mathcal R_B,\qquad q\mid u\Longrightarrow q\le U^{0.08}
 \ \text{（只对素数 }q\text{）},\qquad (u,Y_u)=1 .
\]
对充分大的固定 \(B\)，再取充分大的 \(U\)，下述估计的隐常数为绝对常数。
\[
                F_\alpha=\sum_{u\in\mathcal U_\alpha}\frac1u
                                \gg \frac{\log U}{\log B}.          \tag{7}
\]
先略去互素条件。取九个有序素数 \(q_i\in(U^{0.07},U^{0.08}]\)，允许重复，令 \(u=q_1\cdots q_9 a\)，其中 \(a\in\mathcal R_B,\ a\le U^{0.04}\)，且 \(a\bmod7\) 按 \(u\equiv\alpha\bmod7\) 唯一确定。这些整数具有所有所需的大小、素因子和同余性质，且按唯一分解至多重复 \(9!\) 次。由 (5) 的第一式，
\[
 \sum_{U^{0.07}<q\le U^{0.08}}\frac1q
 \ \ge\ \frac{0.01\log U+O(1)}{0.08\log U}\gg1 .
\]
每种 \(a\) 的指定剩余类倒数和都为 \(0.04(\beta_B/6)\log U+O_B(1)\)。将这些下界相乘，即得略去互素条件时的 (7)。

再扣除有公共素因子的整数。对 \(N\le u<2N,\ U^{0.63}/2\le N\le U\) 及 \(Q\le q<2Q,\ B/2\le Q\le U^{0.08}\)，只取二次幂 \(N,Q\)。有 \(N\ge Q^4\) 且 \(0\le n=(u-\alpha)/7<N\)。对非例外的素数 \(q\)，(4) 给出的数目为 \(O(NQ^{-1-\varepsilon})\)。对例外素数，逐个使用 \(O(N/Q)\) 的倍数计数，共计 \(O(NQ^{-\varepsilon})\)。两个部分合计仍为 \(O(NQ^{-\varepsilon})\)。先对所有这样的 \(Q\) 求和，再除以 \(N\) 并对 \(N\) 求和，所有被扣除的方向其倒数和为
\[
                              O(B^{-\varepsilon}\log U).
\]
选 \(B\) 充分大时，该误差小于先前下界的一半，得 (7)。

## 4. 乘法阶的倒数和

对奇整数 \(d\ge3\)，写 \(o_d=\operatorname{ord}_d(2)\)。有
\[
                     \sum_{\substack{d>B\\d\ \mathrm{odd}}}
                       \frac1{d\,o_d}\ll\frac{\log\log B}{\log B}.    \tag{8}
\]
若 \(o_d\le W\)，则 \(d\) 是 \(M=\prod_{1\le j\le W}(2^j-1)\) 的因子，\(\log M=O(W^2)\)。故对 \(W\ge3\)，有
\[
                  \sum_{o_d\le W}\frac1d
                    \le\prod_{q\mid M}(1-1/q)^{-1}\ll\log W .
\]
事实上，\(q\le W^3\) 的部分由 (5) 控制，\(q>W^3\) 的部分至多有 \(O(W^2)\) 项，其乘积的对数为 \(O(1/W)\)。而 \(d>B\) 时 \(o_d>\log_2 B\)，按 \(2^j\log_2 B<o_d\le2^{j+1}\log_2 B\) 求和，所得上界为常数倍的
\[
                    \sum_{j\ge0}\frac{\log\log B+j+1}{2^j\log B},
\]
即 (8)。

## 5. 按分子的二阶矩

固定 \(p\) 的一个允许模 14 类，在 \(1\le p\le P=\lfloor H^{1/4}\rfloor\) 中均匀取样。对 \(\alpha=1\) 或 \(\alpha=3\)，记 \(\mathcal U=\mathcal U_\alpha,\ F=F_\alpha\)。令 \(J\) 为 (3) 区间中满足 \(p2^t\equiv c_\alpha\bmod7\) 的 \(t\)。它只依赖规定的模 14 类，并且在区间中恰好取一个模 3 的类，故 \(|J|\asymp\log H\)。令
\[
 Z(p)=\sum_{u\in\mathcal U}\sum_{t\in J}
                  1_{\{p\equiv Y_u 2^{-t}\bmod u\}}.
\]
因 \((u,14)=1\)，这就是 (3) 中所选方向的命中数。在 \(\alpha=1\) 时 \(B_2\ge Z\)，在 \(\alpha=3\) 时 \(B_{\mathfrak c}\ge Z\)。每项的期望为 \(1/u+O(1/P)\)，故
\[
                       \mathbb E Z/|J|=F+O(U/P).                    \tag{9}
\]
对 \(u,u'\in\mathcal U\)，记 \(d=(u,u')\)。两个同余相容时同时成立的概率为 \(d/(uu')+O(1/P)\)，否则为零。\(d=1\) 的主项合计至多为 \(|J|^2 F^2\)。若 \(d>1\)，必有 \(d>B\)。由于 \(Y_u,Y_{u'}\) 都是模 \(d\) 单位，相容要求
\[
                     2^{t-t'}\equiv Y_u/Y_{u'}\pmod d .
\]
这或者无解，或者把 \(t-t'\) 限制在模 \(o_d\) 的一类。固定 \(t'\)，在公差为 3 的级数 \(J\) 中，合格 \(t\) 比例至多 \(\gcd(3,o_d)/o_d+1/|J|\le3/o_d+1/|J|\)。

写 \(u=da,\ u'=da'\)，则 \(a,a'\in\mathcal R_B\)。略去其余限制，得到
\[
 \frac{\mathbb E Z^2}{|J|^2}
 \le F^2+R_B(U)^2
    \sum_{\substack{B<d\le U\\d\in\mathcal R_B}}
                  \frac1d\left(\frac3{o_d}+\frac1{|J|}\right)
       +O(U^2/P).
\]
按 (6)、(7)，\(R_B(U)/F\ll1\)，以及 \(R_B(U)/|J|\ll1/\log B\)，隐常数都是绝对常数。由 (8)、(9) 和 \(U^2/P\to0\)，有
\[
             \limsup_{H\to\infty}\frac{\operatorname{Var} Z}
                                         {(\mathbb E Z)^2}
                         \ll \frac{\log\log B}{\log B}.
\]
由切比雪夫不等式，除了相对比例上极限为 \(O(\log\log B/\log B)\) 的分子，我们有
\[
                 Z\ge\tfrac12\mathbb E Z
                      \gg |J|\frac{\log U}{\log B}
                      \gg \frac{(\log H)^2}{\log B}.
\]
两种 \(\alpha\) 的例外集取并，三个允许模 14 类合并，即得 (2)。

## 6. 范围说明

这一方法实际上得到了所用小分母方向本身的典型数量级。若计入 (3) 区间里全部奇数 \(7<u\le U\)、\(7\nmid u\)，每个 \((u,t)\) 至多贡献 \(1/u+O(1/P)\) 的期望，即使 \(Y_u\) 与 \(u\) 不互素也成立。因此这些方向的总命中数期望为 \(O((\log H)^2)\)，所以由马尔可夫不等式，这些命中数以趋于 1 的概率不超过 \(\omega(H)(\log H)^2\)。和 (1) 结合可知，单看这批方向，两类命中数的对数除以 \(\log\log H\) 均依概率趋于 2。整个 \(B_i(p,H)\) 还可以包含其他来源的指数，本证明没有给它们这个上界。
