# 有限相位型门控的有限偏移 Hilbert-resolvent 一致界

**状态：** 已证明有限相位型门控、有限个界面下，有限偏移非局部扩散算子在共同 Hilbert 空间上的一致 resolvent 界；由正则核心边界校正进一步得到整个 Hilbert 空间上的强 resolvent 收敛。证明不要求有限偏移算子在固定 C 空间上对称或耗散。  
**范围：** 固定有限 N、有限相位型门控、反射外边界、所有扩散系数严格正。  
**前置结果：** [概率 resolvent 核心收敛](semimarkov-probabilistic-core-resolvent.md)、[年龄投影图域稳定性](semimarkov-age-projection-graph-domain.md)

## 1. 模型与共同 Hilbert 空间

设有 N 个内部界面 \(a_1<\cdots<a_N\)，N+1 个扩散层 \(I_j=(a_{j-1},a_j)\)，层内扩散系数 \(D_j>0\)。

每个门控由有限状态连续时间 Markov 链表示。联合门控相位空间为有限集 \(\mathcal S\)，后向生成矩阵为 \(Q\)，采用行和为零的约定：

\[
Q\mathbf 1=0.
\]

令 \(\pi=(\pi_\sigma)_{\sigma\in\mathcal S}\) 为严格正的平稳概率向量：

\[
\pi Q=0,\qquad \pi_\sigma>0.
\]

联合相位状态 \(\sigma\) 决定每个界面的物理开闭状态 \(g_r(\sigma)\in\{C,O\}\)。

有限偏移和零偏移算子统一作用在

\[
\boxed{
\mathcal H
=
\bigoplus_{\sigma\in\mathcal S}
\bigoplus_{j=1}^{N+1}L^2(I_j,\pi_\sigma dx).
}
\tag{1.1}
\]

记

\[
\|u\|_{\mathcal H}^2
=
\sum_{\sigma\in\mathcal S}\pi_\sigma
\sum_{j=1}^{N+1}\|u_{\sigma,j}\|_{L^2(I_j)}^2.
\]

相位生成元在该空间上耗散。事实上，

\[
\operatorname{Re}\langle u,Qu\rangle_\pi
=
-\frac12
\sum_{\sigma,\sigma'}
\pi_\sigma q_{\sigma\sigma'}
|u_\sigma-u_{\sigma'}|^2
\le0,
\tag{1.2}
\]

其中 \(q_{\sigma\sigma'}\ge0\) 对 \(\sigma\ne\sigma'\)，且 \(\pi Q=0\)。

令

\[
D_{\min}=\min_jD_j>0.
\]

取

\[
0<\epsilon<\epsilon_0<
\frac12\min_j|I_j|,
\]

使各界面两侧的偏移邻域互不重叠。

## 2. 有限偏移算子及其定义域

在每个相位状态和每个空间层内，定义

\[
(\mathcal A_\epsilon u)_{\sigma,j}
=
D_j\partial_x^2u_{\sigma,j}
+(Qu)_{\sigma,j}.
\tag{2.1}
\]

外边界采用 Neumann 反射条件。

在界面 r，若 \(g_r(\sigma)=C\)，有限偏移边界条件为

\[
u_{\sigma,r}(a_r^-)
=
u_{\sigma,r}(a_r-\epsilon),
\tag{2.2}
\]

\[
u_{\sigma,r+1}(a_r^+)
=
u_{\sigma,r+1}(a_r+\epsilon).
\tag{2.3}
\]

若 \(g_r(\sigma)=O\)，令

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}},
\]

并施加

\[
u_{\sigma,r}(a_r^-)
=
u_{\sigma,r+1}(a_r^+)
\tag{2.4}
\]

以及

\[
\begin{aligned}
u_{\sigma,r}(a_r^-)
={}&p_{r,-}u_{\sigma,r}(a_r-\epsilon)\\
&+p_{r,+}u_{\sigma,r+1}(a_r+\epsilon).
\end{aligned}
\tag{2.5}
\]

定义域 \(D(\mathcal A_\epsilon)\) 由所有满足这些条件的 edgewise \(H^2\) 函数组成。

该定义域在 \(\mathcal H\) 中稠密：各层内部避开端点和偏移采样点的光滑紧支撑函数属于定义域，且其直和在 \(\mathcal H\) 中稠密。

## 3. 有限偏移边界导数估计

记 \(u_{\sigma,-}\)、\(u_{\sigma,+}\) 为界面 r 两侧的函数。

### 3.1 关闭态

由

\[
u_{\sigma,-}(a_r^-)
=
u_{\sigma,-}(a_r-\epsilon)
\]

以及 Taylor 积分恒等式，

\[
\boxed{
\partial_xu_{\sigma,-}(a_r^-)
=
\frac1\epsilon
\int_{a_r-\epsilon}^{a_r}
(x-a_r+\epsilon)
\partial_x^2u_{\sigma,-}(x)\,dx.
}
\tag{3.1}
\]

因此

\[
\boxed{
|\partial_xu_{\sigma,-}(a_r^-)|
\le
\sqrt{\frac{\epsilon}{3}}\,
\|\partial_x^2u_{\sigma,-}\|_{L^2(a_r-\epsilon,a_r)}.
}
\tag{3.2}
\]

右侧关闭态同理：

\[
|\partial_xu_{\sigma,+}(a_r^+)|
\le
\sqrt{\frac{\epsilon}{3}}\,
\|\partial_x^2u_{\sigma,+}\|_{L^2(a_r,a_r+\epsilon)}.
\tag{3.3}
\]

### 3.2 开放态

令

\[
J_{\sigma,r}
=
D_r\partial_xu_{\sigma,-}(a_r^-)
-
D_{r+1}\partial_xu_{\sigma,+}(a_r^+).
\]

由 (2.5)，

\[
\begin{aligned}
0={}&
p_{r,-}[u_{\sigma,-}(a_r^-)-u_{\sigma,-}(a_r-\epsilon)]\\
&+
p_{r,+}[u_{\sigma,+}(a_r^+)-u_{\sigma,+}(a_r+\epsilon)].
\end{aligned}
\]

Taylor 积分展开并使用 \(p_{r,\pm}=D_{r,\pm}/(D_r+D_{r+1})\)，得到精确恒等式

\[
\begin{aligned}
J_{\sigma,r}
=\frac{D_r+D_{r+1}}{\epsilon}
\bigg[
&p_{r,-}\int_{a_r-\epsilon}^{a_r}
(x-a_r+\epsilon)u_{\sigma,-}''(x)\,dx\\
+&p_{r,+}\int_{a_r}^{a_r+\epsilon}
(a_r+\epsilon-x)u_{\sigma,+}''(x)\,dx
\bigg].
\end{aligned}
\tag{3.4}
\]

由 Cauchy–Schwarz，

\[
\boxed{
|J_{\sigma,r}|
\le
C_D\sqrt{\epsilon}
\left[
\|u_{\sigma,-}''\|_{L^2(a_r-\epsilon,a_r)}
+
\|u_{\sigma,+}''\|_{L^2(a_r,a_r+\epsilon)}
\right],
}
\tag{3.5}
\]

其中 \(C_D\) 只依赖扩散系数。

## 4. 能量边界项

对每个相位状态，在各层对 \(D_j u''\) 分部积分。定义

\[
X=\|u\|_{\mathcal H},
\qquad
Y^2=
\sum_\sigma\pi_\sigma
\sum_jD_j\|u_{\sigma,j}'\|_{L^2(I_j)}^2.
\]

由一维迹定理，

\[
\sum_{\sigma,r}\pi_\sigma
\left(
|u_{\sigma,r}(a_r^-)|^2+
|u_{\sigma,r+1}(a_r^+)|^2
\right)
\le C_{\rm tr}(X^2+Y^2).
\tag{4.1}
\]

令 \(B_\epsilon(u)\) 为分部积分产生的全部内部界面边界项。关闭态的边界项为

\[
D_r\overline{u_{\sigma,-}(a_r^-)}
u_{\sigma,-}'(a_r^-)
-
D_{r+1}\overline{u_{\sigma,+}(a_r^+)}
u_{\sigma,+}'(a_r^+).
\]

开放态的边界项为

\[
\overline{u_\sigma(a_r)}J_{\sigma,r}.
\]

结合 (3.2)、(3.3)、(3.5)、(4.1)，以及有限个界面和相位状态，得到

\[
\boxed{
|B_\epsilon(u)|
\le
C_{N,D}\sqrt{\epsilon}\,
(X+Y)\,Z,
}
\tag{4.2}
\]

其中

\[
Z^2=
\sum_\sigma\pi_\sigma
\sum_j\|u_{\sigma,j}''\|_{L^2(I_j)}^2.
\]

常数 \(C_{N,D}\) 与 \(\epsilon\) 无关。

## 5. 一致 Hilbert-resolvent 估计

令

\[
f=(s-\mathcal A_\epsilon)u,
\qquad
F=\|f\|_{\mathcal H}.
\]

逐层由 (2.1) 得到

\[
D_j u_{\sigma,j}''
=
s u_{\sigma,j}
-(Qu)_{\sigma,j}
-f_{\sigma,j}.
\]

因此

\[
\boxed{
Z
\le
D_{\min}^{-1}
\left[
F+(|s|+\|Q\|_{\mathcal H\to\mathcal H})X
\right].
}
\tag{5.1}
\]

另一方面，由 (1.2) 和分部积分，

\[
\begin{aligned}
\operatorname{Re}\langle u,f\rangle_{\mathcal H}
={}&
\operatorname{Re}s\,X^2+Y^2
-\operatorname{Re}B_\epsilon(u)\\
&-\operatorname{Re}\langle u,Qu\rangle_{\mathcal H}.
\end{aligned}
\]

所以

\[
\boxed{
\sigma X^2+Y^2
\le
XF+C_{N,D}\sqrt{\epsilon}(X+Y)Z,
}
\tag{5.2}
\]

其中 \(\sigma=\operatorname{Re}s>0\)。

取任意紧集

\[
K\Subset\{s:\operatorname{Re}s>0\},
\]

记

\[
\sigma_K=\inf_{s\in K}\operatorname{Re}s>0,
\qquad
S_K=\sup_{s\in K}|s|<\infty.
\]

代入 (5.1)，得到

\[
\begin{aligned}
\sigma_KX^2+Y^2
\le{}&XF\\
&+C_K\sqrt{\epsilon}
(X+Y)(F+X).
\end{aligned}
\tag{5.3}
\]

使用 Young 不等式：

\[
\sqrt{\epsilon}XF
\le \delta X^2+C_\delta\epsilon F^2,
\]

\[
\sqrt{\epsilon}YF
\le \delta Y^2+C_\delta\epsilon F^2,
\]

\[
\sqrt{\epsilon}XY
\le \delta Y^2+C_\delta\epsilon X^2.
\]

选择 \(\delta\) 小于 \(\sigma_K\) 和 1 的固定比例，再选择 \(\epsilon_0(K,N,D,Q)>0\)，使所有 \(O(\sqrt\epsilon)X^2\) 与 \(O(\epsilon)X^2\) 项可以吸收到左侧。于是

\[
\boxed{
\|u\|_{\mathcal H}
+
\left(
\sum_{\sigma,j}\pi_\sigma D_j
\|u_{\sigma,j}'\|_2^2
\right)^{1/2}
\le
C_{K,N,D,Q}\|f\|_{\mathcal H},
}
\tag{5.4}
\]

对所有 \(0<\epsilon<\epsilon_0\)、\(s\in K\) 成立。

### 定理 5.1

有限相位型门控下，存在 \(\epsilon_0>0\) 和常数 \(C_{K,N,D,Q}<\infty\)，使得有限偏移算子 \(s-\mathcal A_\epsilon\) 在 \(\mathcal H\) 上可逆，并且

\[
\boxed{
\sup_{0<\epsilon<\epsilon_0}
\sup_{s\in K}
\|(s-\mathcal A_\epsilon)^{-1}\|_{\mathcal H\to\mathcal H}
\le C_{K,N,D,Q}.
}
\tag{5.5}
\]

**满射性。** 固定 s 和 \(\epsilon\)，在每个相位—空间层内，方程是有限维耦合的二阶常微分方程系统。每条空间边贡献两个积分常数；外边界和每个内部界面分别提供两个边界条件，边界方程数与积分常数总数相同。式 (5.4) 证明齐次问题只有零解，因此对应的有限维边界矩阵可逆。对任意 \(f\in\mathcal H\)，由常微分方程的 \(H^2\) 解理论得到唯一解。结合定义域稠密性，得到 (5.5)。

### 5.1 与有限偏移概率过程的 resolvent 一致

在有限区间上，edgewise \(H^2\) 函数具有连续且有界的代表。有限相位状态数有限，因此对 \(u\in D(\mathcal A_\epsilon)\)，函数 \(u\) 有界。由分层扩散的 Dynkin 公式，在界面命中时使用 (2.2)—(2.5) 的重启规则，在相位切换时使用矩阵 \(Q\)，得到

\[
u(z)
=
\mathbb E_z\left[
\int_0^\infty e^{-st}
((s-\mathcal A_\epsilon)u)(Z_t^\epsilon)\,dt
\right].
\]

这一识别可以直接由分段 Itô 公式验证：在每次 killed Brownian excursion 内使用 \(D_j u''\)，相位跳转贡献 \(Qu\)；在界面命中时，(2.2)—(2.5) 使边界函数值等于重启后函数值的条件期望，因此重启前后的 Dynkin 项相消。于是 \(u\) 属于有限偏移过程的扩展生成元定义域，生成元作用正是 (2.1)。

所以在有界数据上，Hilbert 空间 BVP resolvent 与有限偏移 Markov 过程的概率 resolvent一致。随后由稠密性将该识别延拓到 \(\mathcal H\)。

## 6. 整个 Hilbert 空间上的强 resolvent 收敛

零偏移算子为

\[
\mathcal A_0=A_{\rm diff}+Q,
\]

其中 \(A_{\rm diff}\) 是各相位构型 metric graph 扩散生成元的有限直和。其扩散能量形式闭且非负，\(Q\) 是有界耗散扰动。因此 \(\mathcal A_0\) 在 \(\mathcal H\) 上生成收缩半群，并且

\[
\|(s-\mathcal A_0)^{-1}\|
\le\frac1{\operatorname{Re}s}.
\]

取零偏移算子的正则核心 \(\mathscr D_{\rm reg}\)。对 \(u_0\in\mathscr D_{\rm reg}\)，利用有限偏移边界校正构造

\[
u_\epsilon^{\rm app}=u_0+\eta_\epsilon,
\]

满足

\[
\|\eta_\epsilon\|_{\mathcal H}
\le C\epsilon\|u_0\|_{\mathcal Y_N},
\]

且

\[
\|(s-\mathcal A_\epsilon)u_\epsilon^{\rm app}
-(s-\mathcal A_0)u_0\|_{\mathcal H}
\le C_K\epsilon\|u_0\|_{\mathcal Y_N}.
\]

由 (5.5)，

\[
\boxed{
\|(s-\mathcal A_\epsilon)^{-1}f
-(s-\mathcal A_0)^{-1}f\|_{\mathcal H}
\le C_K\epsilon\|u_0\|_{\mathcal Y_N},
}
\tag{6.1}
\]

其中 \(f=(s-\mathcal A_0)u_0\)，\(u_0\in\mathscr D_{\rm reg}\)。

由于 \(\mathscr D_{\rm reg}\) 是 \(\mathcal A_0\) 的图范数核心，集合

\[
(s-\mathcal A_0)\mathscr D_{\rm reg}
\]

在 \(\mathcal H\) 中稠密。再利用 (5.5) 对有限偏移 resolvent 的一致有界性，稠密性论证给出：

\[
\boxed{
(s-\mathcal A_\epsilon)^{-1}f
\longrightarrow
(s-\mathcal A_0)^{-1}f
\quad\text{in }\mathcal H,
\qquad f\in\mathcal H.
}
\tag{6.2}
\]

因此有限相位型门控的零偏移强 resolvent 收敛在整个共同 Hilbert 空间上成立。

## 7. Erlang-2 门控的适用性

交替 Erlang-2 门控

\[
C_1\to C_2\to O_1\to O_2\to C_1
\]

具有有限不可约相位链，其平稳分布严格为正。多个独立 Erlang-2 门控的联合生成矩阵为 Kronecker 和，联合平稳分布为各单门控平稳分布的张量积。

因此定理 5.1 和式 (6.2) 直接适用于任意有限 N 个独立 Erlang-2 门控。

该结论也适用于任意有限相位型等待时间门控，只要物理开闭状态由有限相位集合的固定分组给出。

## 8. 结论与范围

本专题完成：

1. 有限偏移开/闭界面边界条件的精确导数恒等式；
2. \(O(\sqrt\epsilon)\) 边界能量项估计；
3. 有限相位门控下的一致 Hilbert resolvent 界；
4. 有限偏移算子的稠密定义域、闭性和满射性；
5. 正则核心上的 \(O_K(\epsilon)\) Hilbert-resolvent 误差；
6. 整个共同 Hilbert 空间上的强 resolvent 收敛。

**当前定理覆盖有限相位型门控。** 连续年龄 Weibull 门控仍需处理年龄生成元与门控构型依赖扩散形式的联合图域；Weibull \(0<k<1\) 还需要专门处理年龄零点奇异性。

## 9. 下一项

下一项固定任务是将能量估计推广到连续年龄 Weibull \(k\ge1\) 的联合 Hilbert 空间，重点证明年龄生成元与空间扩散算子在门控状态投影下的共同闭形式和核心稠密性。有限相位型的 resolvent 一致界不再重复推导。
