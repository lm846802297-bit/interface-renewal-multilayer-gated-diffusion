# Weibull 半 Markov 门控的联合 Hilbert 空间结构

**状态：** 已建立 Weibull 平稳年龄 Hilbert 结构、零偏移联合生成元核心闭包，以及有限偏移 Hilbert-resolvent 一致界和整个自然平稳 Hilbert 空间上的强 resolvent 收敛（见[核心闭包专题](weibull-joint-generator-core-closure.md)与[有限偏移 resolvent 定理](weibull-finite-offset-hilbert-resolvent.md)）。当前研究分支已归档，等待 PR 审查。  
**阶段：** 有限相位型 Hilbert-resolvent 定理之后的连续年龄推广  
**前置结果：** [有限相位型 Hilbert-resolvent 一致界](finite-phase-hilbert-resolvent-bound.md)、[年龄投影图域稳定性](semimarkov-age-projection-graph-domain.md)

## 1. Weibull 门控的平稳年龄测度

第 r 个门控在物理状态 \(g\in\{C,O\}\) 下具有 Weibull 等待时间生存函数

\[
\Psi_{r,g}(a)
=
\exp\left[-\left(\frac{a}{\tau_{r,g}}\right)^{k_{r,g}}\right],
\]

风险率为

\[
h_{r,g}(a)
=
\frac{k_{r,g}}{\tau_{r,g}^{k_{r,g}}}a^{k_{r,g}-1}.
\]

平均等待时间为

\[
\mu_{r,g}
=
\int_0^\infty\Psi_{r,g}(a)\,da
=
\tau_{r,g}\Gamma\left(1+\frac1{k_{r,g}}\right).
\tag{1.1}
\]

对交替更新门控，其平稳状态—年龄密度为

\[
\boxed{
\pi_{r,g}(a)
=
\frac{\Psi_{r,g}(a)}
{\mu_{r,C}+\mu_{r,O}}.
}
\tag{1.2}
\]

相应的平稳物理状态概率为

\[
\mathbb P(G_r=g)
=
\frac{\mu_{r,g}}{\mu_{r,C}+\mu_{r,O}}.
\tag{1.3}
\]

对 N 个独立门控，联合平稳年龄测度严格因子化：

\[
\boxed{
\Pi_N(d\mathbf g\,d\mathbf a)
=
\bigotimes_{r=1}^N
\pi_{r,g_r}(a_r)\,da_r.
}
\tag{1.4}
\]

## 2. 风险率的精确平稳矩

对任意 \(p\ge1\)，直接作变量代换

\[
z=\left(\frac a\tau\right)^k
\]

得到

\[
\begin{aligned}
\int_0^\infty h(a)^p\Psi(a)\,da
&=
\frac{k^p}{\tau^p}
\int_0^\infty
a^{p(k-1)}
e^{-(a/\tau)^k}\,da\\
&=
\boxed{
\frac{k^{p-1}}{\tau^{p-1}}
\Gamma\left(p-\frac{p-1}{k}\right).
}
\end{aligned}
\tag{2.1}
\]

因此，在平稳年龄测度下，

\[
\boxed{
\int_0^\infty h_{r,g}(a)^p\pi_{r,g}(a)\,da
=
\frac{
k_{r,g}^{p-1}\tau_{r,g}^{1-p}
}{
\mu_{r,C}+\mu_{r,O}
}
\Gamma\left(p-\frac{p-1}{k_{r,g}}\right).
}
\tag{2.2}
\]

对所有 \(k_{r,g}\ge1\) 和有限 \(p\ge1\)，右侧有限。特别地，

\[
\int h_{r,g}^2\pi_{r,g}\,da
=
\frac{
k_{r,g}\tau_{r,g}^{-1}
\Gamma(2-1/k_{r,g})
}{
\mu_{r,C}+\mu_{r,O}
}
<\infty.
\tag{2.3}
\]

这意味着 Weibull \(k\ge1\) 的风险率虽然在 \(k>1\) 时随年龄无界增长，但它在自然平稳年龄测度下具有任意有限阶矩。

## 3. 联合年龄半群的 Hilbert 收缩性

令

\[
\mathcal H_{\rm age}=L^2(\mathcal E_N,\Pi_N).
\]

联合年龄过程的转移半群记为 \(\mathcal T_t^{(N)}\)。由于 \(\Pi_N\) 是不变概率测度，对任意 \(f\in\mathcal H_{\rm age}\)，由 Jensen 不等式：

\[
|\mathcal T_t^{(N)}f|^2
\le
\mathcal T_t^{(N)}|f|^2.
\]

积分并使用不变性：

\[
\begin{aligned}
\|\mathcal T_t^{(N)}f\|_{L^2(\Pi_N)}^2
&\le
\int\mathcal T_t^{(N)}|f|^2\,d\Pi_N\\
&=
\int|f|^2\,d\Pi_N.
\end{aligned}
\]

因此

\[
\boxed{
\|\mathcal T_t^{(N)}\|_{L^2(\Pi_N)\to L^2(\Pi_N)}
\le1.
}
\tag{3.1}
\]

其生成元 \(\mathcal L_N\) 在自然定义域上耗散。

## 4. 与多层空间扩散的共同 Hilbert 空间

定义

\[
\boxed{
\mathcal H_N
=
\bigoplus_{\mathbf g\in\{C,O\}^N}
L^2\left(
\mathbb R_+^N,
\Pi_{\mathbf g}(d\mathbf a);
\bigoplus_{j=1}^{N+1}L^2(I_j,dx)
\right).
}
\tag{4.1}
\]

对固定门控构型 \(\mathbf g\)，令 \(V_{\mathbf g}\) 为分层 \(H^1\) 函数空间，并要求每个开放界面满足两侧函数值连续；关闭界面两侧不施加值连续约束。

定义扩散能量形式

\[
\boxed{
\mathfrak a(u,u)
=
\sum_{\mathbf g}
\int\Pi_{\mathbf g}(d\mathbf a)
\sum_{j=1}^{N+1}
D_j\int_{I_j}|\partial_xu_{\mathbf g,j}|^2\,dx.
}
\tag{4.2}
\]

其形式域为满足

\[
u_{\mathbf g}\in V_{\mathbf g}
\quad\text{for }\Pi_{\mathbf g}\text{-a.e. }\mathbf a
\]

且总 \(L^2\) 与扩散能量有限的函数。

每个固定 \(\mathbf g\) 的空间扩散形式闭且非负；有限门控构型的直积分形式仍然闭。因此得到非正自伴的空间扩散算子 \(A_{\rm diff}\)。

另一方面，年龄半群在每个空间层坐标上作用为同一个 Markov 收缩半群，其生成元在 \(\mathcal H_N\) 上仍为耗散算子 \(\mathcal L_N\)。

零偏移联合过程可由门控切换时刻 interlace 各固定 metric-graph 扩散构造。自然候选生成元为

\[
\mathcal A_0=A_{\rm diff}+\mathcal L_N
\]

在共同定义域上的闭包。

### 4.1 零偏移联合过程的不变测度

对每个固定门控构型 \(\mathbf g\)，空间扩散生成元为分层 \(D_j\partial_x^2\)，开放界面满足值与通量连续，关闭界面两侧分别反射。因此各固定构型的空间扩散保持层坐标 Lebesgue 测度 \(dx\)。

门控年龄过程保持 \(\Pi_N\)，并且与空间扩散独立。门控切换时，粒子保持原有层内坐标；由于切换等待时间具有连续分布，而非黏滞图扩散在正时间处于指定顶点的概率为零，切换时刻的位置映射几乎必然无歧义。

因此零偏移 interlacing 过程保持乘积测度

\[
\boxed{
\mu_0(d\mathbf g\,d\mathbf a\,dx)
=
\Pi_N(d\mathbf g\,d\mathbf a)\,dx.
}
\tag{4.3}
\]

由 Jensen 不等式，其转移半群在 \(\mathcal H_N\) 上为收缩半群。故零偏移联合过程的生成元 \(\mathcal A_0\) 是 \(\mathcal H_N\) 上的 m-dissipative 算子，并在共同光滑定义域上延伸 \(A_{\rm diff}+\mathcal L_N\)。

该共同光滑定义域的图范数稠密性和闭包已由[联合生成元核心闭包专题](weibull-joint-generator-core-closure.md)证明。

## 5. 年龄重置迹与 Hilbert 图范数

Weibull 平稳风险率二阶矩为
\[
\int_0^\infty h_{r,g}(a)^2\pi_{r,g}(a)\,da
=\frac{k_{r,g}\Gamma(2-1/k_{r,g})}{T_r\tau_{r,g}}<\infty,
\qquad k_{r,g}\ge1.
\]

利用联合年龄特征线上的生存因子与平稳测度的精确关系，已经得到单坐标零点迹估计
\[
\|\gamma_{r,\mathbf g}u\|^2
\le 2T_r\|u_{\mathbf g}\|^2
+2T_rt^2\|(V-H_{\mathbf g})u_{\mathbf g}\|^2.
\]
对有限门控求和并吸收重置注入项，可将总迹范数控制为
\[
\mathfrak T(u)\le C\|u\|_{\mathcal H_\Pi}
+\delta\|\mathcal L_Nu\|_{\mathcal H_\Pi},
\qquad \forall\delta>0.
\]
因此重置注入项及构型投影交换子相对于 \(\mathcal L_N\) 均具有相对界零。完整证明见[Weibull 平稳年龄迹估计专题](weibull-stationary-age-trace-estimate.md)。

## 6. 联合生成元与有限偏移 resolvent 的完成结果

零偏移联合生成元的核心闭包已完成，年龄重置注入项的自然平稳 Hilbert 图范数控制见[Weibull 平稳年龄迹估计](weibull-stationary-age-trace-estimate.md)。

有限偏移问题随后通过构造门控构型无关的 V 形不变权重 \\(q_\\epsilon\\)，建立精确加权能量恒等式，并利用空间范数桥接恢复自然平稳 Hilbert 范数。由此已经证明：

1. 有限偏移联合过程的共同不变测度；
2. 有限偏移空间算子的精确加权耗散恒等式；
3. Weibull 年龄重置项的 Miyadera--Voigt 扰动条件；
4. 自然平稳 Hilbert 空间上的有限偏移 resolvent 一致界；
5. 整个自然平稳 Hilbert 空间上的强 resolvent 收敛。

完整定理与数值归档见[连续 Weibull 有限偏移 Hilbert-resolvent 专题](weibull-finite-offset-hilbert-resolvent.md)。

## 7. 当前范围

上述结论覆盖有限 N、有限分层区间、所有扩散系数严格为正、反射外边界及 Weibull \\(k_{r,g}\\ge1\\)。Weibull \\(0<k<1\\) 的年龄零点奇异域仍是独立后续问题。
