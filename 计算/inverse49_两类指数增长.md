# 奇部 49 的固定分子族中，两类指数分别有多少

以下为本项目推导。这是我的推断，不是文献里的原话。记 \(T\) 为经典高木函数，\(L(y)=\{x\in[0,1]:T(x)=y\}\)，\(\mathfrak c\) 表示连续统。称奇数 \(p>0\) 为允许分子，若 \(p\bmod7\in\{1,2,4\}\)。定义
\[
 B_i(p,H)=\#\{1\le h\le H:h\ge11,\quad p<49h,\quad
                 \#L(p/(49\cdot 2^h))=i\},\qquad i=2,\mathfrak c .
\]
已知允许分子固定时两项至少为正的常数倍 \(\log H\)，证明见[逐分子二分](inverse49_固定分子与自动机.md)。下面给出一条平均加强。全文 \(\log\) 表示自然对数，\(\log_2\) 为以 2 为底。

## 定理与量词

取任意 \(\eta>0\)。记 \(L_H=\log\log H\)。当 \(H\to\infty\)，在 \(1\le p\le H^{1/4}\) 的允许分子中，除相对比例趋零的例外分子以外，同时有
\[
 \min\{B_2(p,H),B_{\mathfrak c}(p,H)\}
 \ \ge\ 
 (\log H)\exp\!\left((\tfrac12-\eta)\sqrt{L_H\log L_H}\right).       \tag{1}
\]
此外，对任意**预先固定**的 \(K>0\)，满足
\[
        \liminf_{H\to\infty}\frac{\min(B_2(p,H),B_{\mathfrak c}(p,H))}
                                     {\log H}\ge K               \tag{2}
\]
的分子在允许分子中占相对自然密度 1。式 (2) 的例外集允许随 \(K\) 改变，这一步没有证明可以对一切 \(K\) 同时使用同一个密度 1 的集合。

## 一条斜率直线对应一个同余

对与 14 互素的整数 \(u>7\)，写 \(u=7k+\alpha\)，\(1\le\alpha\le6\)。取 \(k\) 的标准二进字 \(U\)，长度 \(\ell\)，记
\[
 D=\#0-\#1,\qquad A=2^\ell T(k/2^\ell),\qquad
 Y_u=49A+7\alpha D+c_\alpha ,
 \qquad (c_1,\ldots,c_6)=(22,30,32,32,30,22).
\]
由三位周期求和 \(49T(\alpha/7)=c_\alpha\)。在 \(x_u=(k+\alpha/7)/2^\ell\) 处用高木前缀公式得
\[
 Y_u=49\cdot2^\ell T(x_u),\qquad
                         0\le\frac{Y_u}{7u}=\frac{T(x_u)}{x_u}\le\frac43 ,
\]
因为 \(1/2<x_u<1\)，而 \(T\le2/3\)。

若 \(p2^t\equiv Y_u\bmod 7u\)，令
\[
                          h=\frac{p2^t-Y_u}{7u}-t+\ell.          \tag{3}
\]
当 \(t\ge\ell\)，从 \((h,p)\) 先读 \(t-\ell\) 个 0 再读 \(U\)，末态为
\[
                          (d,\,7\alpha d+c_\alpha),\qquad
                          d=h+t-\ell+D .
\]
这里 \((d,v)\) 表示方程 \(T(x)+dx=v/49\)。只要 \(h\ge11,\ p<49h,\ h-\ell\ge8\)，整个前缀均无分岔，且末态斜率足够大。若 \(\alpha\in\{3,5,6\}\)，末态直线向内，可以沿着相位循环一直降到不可数种子。若 \(\alpha\in\{1,2,4\}\)，末态直线向外，始终只有 \(x=\alpha/7\) 这一解。其中 \(\alpha=6\) 时读一个 1 进入 \(\alpha=5\)，\(\alpha=2,4\) 时分别读 01 或 1 进入 \(\alpha=1\)，相应斜率变化至多一。由普通水平的左右对称与中间区间排除，前者给 \(\mathfrak c\)，后者给 2。各相位的精确迭代和分岔带见[固定分子证明](inverse49_固定分子与自动机.md)首节。

在 (1) 的范围内，取
\[
             7<u\le H^{1/100},\qquad
             \tfrac14\log_2 H\le t\le\tfrac12\log_2 H .
\]
由 (3) 和 \(Y_u/(7u)\le4/3\)，有
\[
 pH^{1/4-1/100}/7-O(\log H)\le h\le H^{3/4}+O(\log H).
\]
所以 \(H\) 充分大时全部条件满足且 \(h\le H\)。不同的 \((u,t)\) 在同一 \(p\) 下给不同 \(h\)。事实上，若 \(2^t/u=2^{t'}/u'\)，由于 \(u,u'\) 为奇数，先由二次幂部分得 \(t=t'\)，再得 \(u=u'\)。不相等时，主项之差绝对值至少为
\[
 \left|\frac{p2^t}{7u}-\frac{p2^{t'}}{7u'}\right|
              \ge \frac{p\,H^{1/4}}{7uu'}\ge H^{1/4-2/100}/7 .
\]
式 (3) 其余各项总共 \(O(\log H)\)，不能抵消这一项。

## 足够多的模 7 非剩余素数

令 \(\chi\) 是模 7 的二次特征，即非零二次剩余处为 1、非剩余处为 \(-1\)、7 的倍数处为 0。对 \(X\) 充分大，有
\[
                   \sum_{\substack{q\le X\ {\rm prime}\\\chi(q)=-1}}
                              \frac1q\ge\tfrac14\log\log X-O(1).   \tag{4}
\]
可直接使用绝对收敛的欧拉乘积。对 \(\sigma>1\) 有
\[
 \zeta(\sigma)=
  \left(\sum_{n\ge1}\frac{\chi(n)}{n^\sigma}\right)
  (1-7^{-\sigma})^{-1}
  \prod_{\chi(q)=-1}\frac{1+q^{-\sigma}}{1-q^{-\sigma}},
\]
乘积下标均为素数。因每七个连续整数上的特征和为零，括号内的级数由分部求和在 \(\sigma\downarrow1\) 一致有界。取对数并用 \(\log((1+x)/(1-x))=2x+O(x^3)\)（\(0\le x\le1/2\)），再由 \(\zeta(\sigma)\ge1/(\sigma-1)\)，得 \(\sum_{\chi(q)=-1}q^{-\sigma}\ge\frac12\log(1/(\sigma-1))-O(1)\)。选 \(\sigma=1+1/\sqrt{\log X}\)。超过 \(X\) 的全部整数余项都只有 \(O(\sqrt{\log X}\,e^{-\sqrt{\log X}})\)，得到 (4)。

## 独立分组与二阶矩

固定一种允许分子剩余类 \(p\equiv b\bmod7\)，并始终只取奇数。我们分别构造两点和连续统样本。令 \(L=L_H\)，取 \(m\) 为与 \(\sqrt{L/\log L}\) 相差不超过 2 的正整数。要两点取偶数，要连续统取奇数。取
\[
                               X=H^{1/(100m)}.
\]
由 (4) 且 \(\log\log X=L-\log(100m)\)，模 7 的三个非剩余类中，至少有一类 \(\gamma\) 使其中 \(7<q\le X\) 的素数倒数之和 \(\gg L\)。取其中互不相交的 \(m\) 组 \(G_j\)，各组
\[
                         S_j=\sum_{q\in G_j}q^{-1}\ge c L/m
\]
对某个绝对常数 \(c>0\) 成立。可逐组加到阈值，每次多用不足 1，且 \(m=o(L)\)，故 \(c\) 取小即可。令 \(\mathcal U\) 是从每组各选一个素数相乘得到的所有 \(u\)。不同选择由唯一分解给出不同奇数，且 \(u\le H^{1/100}\)。所有 \(u\) 的 \(\alpha=\gamma^m\bmod7\) 相同，恰落在需要的方向。

取上述 \(t\) 区间中满足 \(b2^t\equiv c_\alpha\bmod7\) 的所有整数，记集合为 \(J\)。它恰选一个模 3 的剩余类，\(|J|\asymp\log H\)。对每个 \(u,t\)，模 7 条件已经满足。式 (3) 所需条件只剩
\[
                               p\equiv Y_u\,2^{-t}\pmod u .
\]
即使 \(Y_u\) 与 \(u\) 不互素，这仍是恰好一个剩余类。

在 \(1\le p\le P=\lfloor H^{1/4}\rfloor\)、选定模 14 类内等概率取 \(p\)。记 \(Z(p)\) 为满足上述条件的 \((u,t)\) 数。记 \(F=\prod_j S_j\)，则
\[
 \begin{aligned}
 \mathbb E\,Z/|J|&=F+O(H^{1/100}/P),\\
 \mathbb E\,(Z/|J|)^2&\le\prod_j(S_j^2+S_j)+O(H^{2/100}/P).
 \end{aligned}
\]
每一项同余在固定模 14 类中所占比例是 \(1/u+O(1/P)\)，因为 \((u,14)=1\)。两项相容时所占比例为 \(1/\operatorname{lcm}(u,u')+O(1/P)\)，不相容时为零。对 \(u,u'\) 求和时，组内相同素数贡献 \(1/q\)，相异素数贡献 \(1/(qq')\)，这给出第二行。误差使用 \(|\mathcal U|\le H^{1/100}\)。

从而
\[
 \frac{\operatorname{Var}Z}{(\mathbb E Z)^2}
   \le \exp\left(\sum_j1/S_j\right)-1+o(1)
   \le \exp(O(m^2/L))-1+o(1)=o(1).
\]
由切比雪夫不等式，除相对比例趋零的分子外，\(Z\ge |J|F/2\)。又
\[
              \log F\ge m\log(cL/m)
                   \ge(\tfrac12-o(1))\sqrt{L\log L}.
\]
用式 (3) 的单射性得到 (1)。两个方向的例外集取并，再对三个允许分子类合并即可。

还可以让 \(m\) 更接近 \(\sqrt L\)。任取正函数 \(\omega(L)\to\infty\) 且 \(\omega(L)=o(\sqrt L)\)，取 \(m\) 与 \(\sqrt L/\omega(L)\) 相差不超过 2，分别取两种奇偶性。方差上界仍趋零，而
\[
    \log F\ge m\log(cL/m)
      \ge(\tfrac12-o(1))\,\frac{\sqrt L\log L}{\omega(L)} .
\]
因此式 (1) 中的 \(\sqrt{L_H\log L_H}\) 可以换成 \(\sqrt{L_H}\log L_H/\omega(L_H)\)。例如 \(\omega(L)=\log\log L\) 就给出了更强的下界。

## 先固定分子再让指数上界趋于无穷

为了证明 (2)，取一个与 \(H\) 无关的辅助参数 \(L\) 趋于无穷。按上一节选 \(m,G_j\) 和 \(\mathcal U\)，其中素数上界取得足够大，使 (4) 保证各组仍满足 \(S_j\ge cL/m\)。在此段证明中每个 \(L\) 对应一个固定的有限集合 \(\mathcal U\)。

对每个 \(u\)，在剩余类 \(b2^t\equiv c_\alpha\bmod7\) 内，让 \(t\) 遍历完整的 \(2^t\bmod u\) 周期，记满足 \(p\equiv Y_u2^{-t}\bmod u\) 的比例为 \(w_u(p)\)。取 \(p\) 在指定模 14 类中按共同模数均匀分布，\(W(p)=\sum_{u\in\mathcal U}w_u(p)\)。上节的逐项同余计算仍成立，分别对各个 \(t\) 周期平均，这次没有余项，故
\[
             \mathbb E W=F,\qquad \mathbb E W^2\le\prod_j(S_j^2+S_j).
\]
于是 \(W(p)\ge F/2\) 的分子集合是周期集，在本类中的相对自然密度至少为 \(1-o_{L\to\infty}(1)\)。对每个已选中的固定 \(p\)，再令 \(H\to\infty\)，从同一 \(t\) 区间得到
\[
                   B_i(p,H)\ \ge\ \frac{\log_2 H}{12}\,W(p)-O_{\mathcal U}(1).
\]
这是因为每个完整周期的比例已经指定，且有限个 \(u\) 终会落在式 (3) 的统一范围内。对每个预先指定的 \(K\)，取充分大的 \(L\) 即可使 \(F/(24\log 2)>K\)。让两个方向同取成功的分子集合，其相对下密度能任意接近 1，由此得到 (2)。
