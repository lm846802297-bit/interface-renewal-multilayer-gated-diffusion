# 一般有限 N 半 Markov 门控的零偏移 resolvent 极限

**状态：** 已建立一般有限 \(N\) 的有限偏移边界行展开、图范数控制的边界校正构造，以及核心域上的 \(O(\epsilon)\) resolvent 误差定理。通过 Markov 半群 resolvent 稳定性，进一步得到稠密正则核心上的强 resolvent 收敛。定理的正则性假设与适用空间已明确列出。  
**阶段：** 第二阶段第四项  
**前置专题：** [一般有限 N 年龄扩展更新系统](general-n-semimarkov-age-renewal.md)

## 1. 问题与结论

考虑 \(N\) 个内部界面

\[
a_1<\cdots<a_N,
\]

以及 \(N+1\) 个扩散层 \(I_j=(a_{j-1},a_j)\)，层内扩散系数 \(D_j>0\)。第 r 个界面由独立的半 Markov 门控控制，门控状态 \(g_r\in\{C,O\}\)，年龄为 \(a_r\)，风险率为 \(h_{r,g_r}(a_r)\)。

联合年龄生成元记为 \(\mathcal L_N\)。在每个空间层内，后向方程为

\[
D_j\partial_x^2u_j+\mathcal L_Nu_j-su_j=-q_j,
\qquad \Re s>0.
\tag{1.1}
\]

有限偏移过程在每个界面到达后，从 \(a_r\pm\epsilon\) 重启。目标是证明其 resolvent 收敛到局部界面 switching-diffusion resolvent。

记 \(P_r^C\)、\(P_r^O\) 为投影到第 r 个门控关闭态和开放态的乘法投影，且

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\tag{1.2}
\]

目标零偏移界面条件为

\[
P_r^C u_r'(a_r^-)=0,\qquad
P_r^C u_{r+1}'(a_r^+)=0,
\tag{1.3}
\]

\[
P_r^O\left[u_r(a_r^-)-u_{r+1}(a_r^+)\right]=0,
\tag{1.4}
\]

\[
P_r^O\left[
D_r u_r'(a_r^-)-D_{r+1}u_{r+1}'(a_r^+)
\right]=0.
\tag{1.5}
\]

式 (1.3) 表示关闭态两侧分别反射；式 (1.4)—(1.5) 表示开放态的函数值与 Fick 通量连续。

## 2. 有限偏移与极限边界行

固定界面 r，简记

\[
u^-=u_r(a_r^-),\qquad
u^+=u_{r+1}(a_r^+),
\]

\[
u_-^\epsilon=u_r(a_r-\epsilon),\qquad
u_+^\epsilon=u_{r+1}(a_r+\epsilon).
\]

有限偏移后向边界条件可写为四条投影行：

\[
P_r^C(u^--u_-^\epsilon)=0,
\tag{2.1}
\]

\[
P_r^C(u^+-u_+^\epsilon)=0,
\tag{2.2}
\]

\[
P_r^O(u^--u^+)=0,
\tag{2.3}
\]

\[
P_r^O\left[
p_{r,-}(u^--u_-^\epsilon)
+p_{r,+}(u^+-u_+^\epsilon)
\right]=0.
\tag{2.4}
\]

假设 \(u\) 满足目标零偏移条件，并且在两侧空间层内二阶可微。Taylor 积分余项给出

\[
u^--u_-^\epsilon
=\epsilon u_r'(a_r^-)+O(\epsilon^2),
\]

\[
u^+-u_+^\epsilon
=-\epsilon u_{r+1}'(a_r^+)+O(\epsilon^2).
\]

将式 (1.3) 代入前两行，得到

\[
P_r^C(u^--u_-^\epsilon)=O(\epsilon^2),
\qquad
P_r^C(u^+-u_+^\epsilon)=O(\epsilon^2).
\tag{2.5}
\]

开放态加权行的首阶项为

\[
\epsilon P_r^O
\left[
p_{r,-}u_r'(a_r^-)
-p_{r,+}u_{r+1}'(a_r^+)
\right].
\]

由式 (1.2)，

\[
p_{r,-}u_r'-p_{r,+}u_{r+1}'
=
\frac{D_r u_r'-D_{r+1}u_{r+1}'}
{D_r+D_{r+1}},
\]

所以式 (1.5) 消去首阶项，得到

\[
P_r^O\left[
p_{r,-}(u^--u_-^\epsilon)
+p_{r,+}(u^+-u_+^\epsilon)
\right]
=O(\epsilon^2).
\tag{2.6}
\]

开放态连续行 (2.3) 对极限解严格成立。因此，有限偏移边界行在目标界面条件上具有二阶边界残差。

## 3. 半 Markov 年龄空间与生成元假设

令

\[
\mathcal E_N=\{C,O\}^N\times\mathbb R_+^N.
\]

选取一个 Banach 空间 \(\mathcal X_N\)，使联合年龄过程的转移半群 \(\mathcal T_t^{(N)}\) 是强连续 Markov 收缩半群：

\[
\|\mathcal T_t^{(N)}\|_{\mathcal X_N\to\mathcal X_N}\le1.
\]

其生成元为

\[
(\mathcal L_N\varphi)_{\mathbf g}(\mathbf a)
=
\sum_{r=1}^N\partial_{a_r}\varphi_{\mathbf g}(\mathbf a)
+
\sum_{r=1}^N h_{r,g_r}(a_r)
\left[
\varphi_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})
-\varphi_{\mathbf g}(\mathbf a)
\right].
\tag{3.1}
\]

本定理采用以下假设。

**(H1) 年龄过程。** 联合半 Markov 年龄过程保守且无爆炸；\(\mathcal T_t^{(N)}\) 在 \(\mathcal X_N\) 上强连续、正且收缩。

**(H2) 投影图域稳定。** \(P_r^C,P_r^O\) 将 \(D(\mathcal L_N)\) 映入自身，并且在生成元图范数下有界。该性质对标准年龄输运生成元的逐状态 Sobolev 域成立。

**(H3) 空间过程。** 对每个固定 \(\epsilon>0\)，有限偏移过程定义保守 Markov 半群 \(\mathcal P_t^\epsilon\)；目标局部界面 switching-diffusion 也定义保守 Markov 半群 \(\mathcal P_t^0\)。两者在共同的分层连续观测空间

\[
\mathcal B_N=\prod_{j=1}^{N+1}C(\overline I_j;\mathcal X_N)
\]

上作用，且为收缩半群。其生成元在各层内部均为

\[
(\mathcal A_\epsilon u)_j
=(\mathcal A_0u)_j
=D_j u_j''+\mathcal L_Nu_j,
\tag{3.2}
\]

区别只在界面定义域：\(\mathcal A_\epsilon\) 满足 (2.1)—(2.4)，\(\mathcal A_0\) 满足 (1.3)—(1.5)。外边界均为反射边界。

**(H4) 正则核心。** 目标生成元存在稠密正则核心 \(\mathscr D_{\mathrm{reg}}\)。对 \(u\in\mathscr D_{\mathrm{reg}}\)，每层

\[
u_j\in C^2(\overline I_j;D(\mathcal L_N)),
\]

并且

\[
\|u\|_{\mathcal Y_N}
=
\max_j\sum_{k=0}^2
\sup_{x\in\overline I_j}
\left(
\|\partial_x^ku_j(x)\|_{\mathcal X_N}
+
\|\mathcal L_N\partial_x^ku_j(x)\|_{\mathcal X_N}
\right)
<\infty.
\tag{3.3}
\]

该图范数保证投影边界残差和下文的边界校正均属于 \(D(\mathcal L_N)\)。

这些假设明确了收敛定理的函数空间和正则性范围。尤其是，定理先在正则核心上给出定量误差，再借助 Markov resolvent 的一致稳定性延拓为整个观测空间上的强收敛。

### 3.1 半群假设与状态空间拓扑

当各风险率 \(h_{r,g}\) 有界且连续、门控年龄过程无爆炸时，联合年龄 PDMP 在适当的年龄函数空间上具有强连续、正且收缩的转移半群，因此 H1 可由标准 PDMP 构造验证。

固定门控构型 \(\mathbf g\) 后，空间扩散定义在相应 metric graph \(\Gamma_{\mathbf g}\) 上：开放界面识别相邻边端点并满足值/通量条件，关闭界面将图分开并在两侧分别反射。按门控切换时刻 interlace 各图扩散，可以构造零偏移 Markov 过程；有限偏移过程则由 killed Brownian excursions 和界面偏移重启构造。

**拓扑条件需要单独处理。** 不同门控构型对应的 metric graph 具有不同的端点识别关系。上述 interlacing 构造本身并不自动给出两个过程在同一个

\[
\mathcal B_N=\prod_{j=1}^{N+1}C(\overline I_j;\mathcal X_N)
\]

上的强连续 Feller 半群。事实上，门控切换项在开/闭图之间作用时，可能无法保持状态依赖图上的连续性。因此，H3 中的共同观测空间 Feller 实现必须独立验证，不能仅由各固定门控构型的 Feller 性推出。

对正则核心数据，可以改用概率 resolvent 和 Dynkin 公式，不要求共同 C 空间上的强连续半群。该路线及 \(O_K(\epsilon)\) 核心误差定理见[概率 resolvent 核心收敛专题](semimarkov-probabilistic-core-resolvent.md)。

对于风险率无界的 Weibull 族，年龄半群还需在加权年龄函数空间中验证强连续性和图域估计；本节不将其自动包含在有界风险率充分条件内。

### 3.2 Weibull \(k\geq1\) 与 Erlang 相位门控的投影图域稳定性

上一节的 H2 可以对具体门控族进一步核验。采用指数加权年龄空间

\[
\|f\|_{\eta,N}
=
\sup_{\mathbf g,\mathbf a}
e^{-\eta\sum_ra_r}|f_{\mathbf g}(\mathbf a)|.
\]

第 r 个关闭态投影的交换子为

\[
([\mathcal L_N,P_r^C]f)_{\mathbf g}(\mathbf a)
=
\begin{cases}
-h_{r,C}(a_r)f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=C,\\
+h_{r,O}(a_r)f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=O.
\end{cases}
\]

若

\[
M_{r,\eta}
=
\max_g\sup_{a\ge0}e^{-\eta a}h_{r,g}(a)<\infty,
\]

则在年龄生成元的经典图域核心上

\[
\|[\mathcal L_N,P_r^C]f\|_{\eta,N}
\le M_{r,\eta}\|f\|_{\eta,N},
\]

从而

\[
\|P_r^Cf\|_{D(\mathcal L_N)}
\le(1+M_{r,\eta})\|f\|_{D(\mathcal L_N)}.
\]

Weibull 风险率在 \(k\ge1\) 时满足该条件。具体地，

\[
M_{\eta}=
\begin{cases}
1/\tau,&k=1,\\[1mm]
\displaystyle
\frac{k}{\tau^k}
\left(\frac{k-1}{e\eta}\right)^{k-1},&k>1.
\end{cases}
\]

Erlang 相位门控具有有限维生成矩阵，投影交换子自动有界。上述推导和数值核验见[年龄投影图域专题](semimarkov-age-projection-graph-domain.md)。

对于 \(0<k<1\)，风险率在年龄零点发散；常数向量 \(f_C=f_O=1\) 属于年龄生成元定义域，而 \(P_Cf=(1,0)\) 不属于定义域。因此该参数区间的 H2 需要不同的奇异年龄图域。

本节完成了 Weibull \(k\ge1\) 和 Erlang 相位门控的 H2 核验。完整空间—年龄 switching-diffusion 正则核心的稠密性仍是独立待证条件。

## 4. 边界校正引理

**引理 4.1（\(O(\epsilon)\) 边界校正）。** 设 \(u\in\mathscr D_{\mathrm{reg}}\) 满足目标界面条件 (1.3)—(1.5)。则存在 \(\eta_\epsilon\)，使得

\[
u_\epsilon^{\mathrm{app}}=u+\eta_\epsilon
\]

严格满足有限偏移边界条件 (2.1)—(2.4)，且

\[
\boxed{
\|\eta_\epsilon\|_{\mathcal Y_N}
\le C_N\epsilon\|u\|_{\mathcal Y_N}.
}
\tag{4.1}
\]

**证明。**

对每个界面选择固定的局部光滑函数 \(\chi_{r,-}\)、\(\chi_{r,+}\)，其支撑分别位于界面左、右的固定小邻域，并满足

\[
\chi_{r,\pm}(a_r)=0,\qquad
\chi_{r,\pm}'(a_r)=1.
\]

令

\[
\delta_{r,-}^\epsilon
=
\chi_{r,-}(a_r)-\chi_{r,-}(a_r-\epsilon)
=\epsilon+O(\epsilon^2),
\]

\[
\delta_{r,+}^\epsilon
=
\chi_{r,+}(a_r)-\chi_{r,+}(a_r+\epsilon)
=-\epsilon+O(\epsilon^2).
\]

定义目标解在有限偏移边界行上的残差：

\[
\rho_{r,C,-}^\epsilon
=P_r^C(u^--u_-^\epsilon),
\]

\[
\rho_{r,C,+}^\epsilon
=P_r^C(u^+-u_+^\epsilon),
\]

\[
\rho_{r,O}^\epsilon
=P_r^O\left[
p_{r,-}(u^--u_-^\epsilon)
+p_{r,+}(u^+-u_+^\epsilon)
\right].
\]

由 (2.5)—(2.6)，在生成元图范数下

\[
\|\rho_{r,C,-}^\epsilon\|_{D(\mathcal L_N)}
+
\|\rho_{r,C,+}^\epsilon\|_{D(\mathcal L_N)}
+
\|\rho_{r,O}^\epsilon\|_{D(\mathcal L_N)}
\le
C_N\epsilon^2\|u\|_{\mathcal Y_N}.
\tag{4.2}
\]

在界面左侧定义校正函数

\[
\eta_{r,-}^\epsilon(x)
=
\chi_{r,-}(x)
\left[
-\frac{\rho_{r,C,-}^\epsilon}{\delta_{r,-}^\epsilon}
-\frac{\rho_{r,O}^\epsilon}
{p_{r,-}\delta_{r,-}^\epsilon}
\right],
\tag{4.3}
\]

在界面右侧定义

\[
\eta_{r,+}^\epsilon(x)
=
-\chi_{r,+}(x)
\frac{\rho_{r,C,+}^\epsilon}{\delta_{r,+}^\epsilon}.
\tag{4.4}
\]

其中关闭态残差属于 \(P_r^C\mathcal X_N\)，开放态残差属于 \(P_r^O\mathcal X_N\)。两投影互补，因此式 (4.3) 的两项分别只修正对应的有限偏移边界行。

由于两个校正函数在界面处均为零，开放态连续行保持不变。根据 \(\delta_{r,\pm}^\epsilon\) 的定义，式 (4.3)—(4.4) 恰好消去关闭态两条残差行和开放态加权残差行。

所有支撑可选为互不相交的固定界面邻域。由 (4.2) 以及 \(|\delta_{r,\pm}^\epsilon|\asymp\epsilon\)，校正系数在 \(D(\mathcal L_N)\) 图范数下均为 \(O(\epsilon)\)。固定 cutoff 的前两阶空间导数有界，于是得到 (4.1)。证毕。

## 5. 核心域上的 \(O(\epsilon)\) resolvent 定理

记

\[
R_\epsilon(s)=(s-\mathcal A_\epsilon)^{-1},
\qquad
R_0(s)=(s-\mathcal A_0)^{-1}.
\]

**定理 5.1（一般有限 N 的核心域 resolvent 收敛）。** 假设 (H1)—(H4) 成立。令

\[
K\Subset\{s\in\mathbb C:\Re s>0\}.
\]

对任意 \(u_0\in\mathscr D_{\mathrm{reg}}\)，取

\[
q(s)=(s-\mathcal A_0)u_0.
\]

则存在 \(C_{K,N}<\infty\) 和 \(\epsilon_{K,N}>0\)，使得对所有 \(s\in K\) 及 \(0<\epsilon<\epsilon_{K,N}\)，

\[
\boxed{
\|R_\epsilon(s)q(s)-u_0\|_{\mathcal B_N}
\le
C_{K,N}\epsilon\|u_0\|_{\mathcal Y_N}.
}
\tag{5.1}
\]

若正则 resolvent 估计

\[
\|R_0(s)q\|_{\mathcal Y_N}
\le C_{K,N}\|q\|_{\mathcal Q_N}
\tag{5.2}
\]

在某个源项空间 \(\mathcal Q_N\) 上成立，则

\[
\boxed{
\sup_{s\in K}
\|R_\epsilon(s)q-R_0(s)q\|_{\mathcal B_N}
\le C_{K,N}\epsilon\|q\|_{\mathcal Q_N}.
}
\tag{5.3}
\]

**证明。**

由引理 4.1，存在 \(\eta_\epsilon\)，使

\[
u_\epsilon^{\mathrm{app}}=u_0+\eta_\epsilon
\in D(\mathcal A_\epsilon)
\]

并满足有限偏移界面条件，而且

\[
\|\eta_\epsilon\|_{\mathcal Y_N}
\le C_N\epsilon\|u_0\|_{\mathcal Y_N}.
\tag{5.4}
\]

有限偏移和零偏移生成元在每层内部具有相同的微分表达式，因此

\[
(s-\mathcal A_\epsilon)u_\epsilon^{\mathrm{app}}
=
(s-\mathcal A_0)u_0
+
(s-D_j\partial_x^2-\mathcal L_N)\eta_\epsilon
\]

逐层成立。由 \(q(s)=(s-\mathcal A_0)u_0\) 和 (5.4)，

\[
\|q(s)-(s-\mathcal A_\epsilon)
u_\epsilon^{\mathrm{app}}\|_{\mathcal B_N}
\le
C_{K,N}\epsilon\|u_0\|_{\mathcal Y_N}.
\tag{5.5}
\]

由于 \(\mathcal P_t^\epsilon\) 是 Markov 收缩半群，

\[
R_\epsilon(s)
=
\int_0^\infty e^{-st}\mathcal P_t^\epsilon\,dt,
\]

从而

\[
\boxed{
\|R_\epsilon(s)\|_{\mathcal B_N\to\mathcal B_N}
\le\frac1{\Re s}
\le\frac1{\inf_{z\in K}\Re z}.
}
\tag{5.6}
\]

利用 resolvent 恒等式，

\[
R_\epsilon(s)q(s)-u_\epsilon^{\mathrm{app}}
=
R_\epsilon(s)
\left[
q(s)-(s-\mathcal A_\epsilon)
u_\epsilon^{\mathrm{app}}
\right].
\]

结合 (5.4)—(5.6)，

\[
\begin{aligned}
\|R_\epsilon(s)q(s)-u_0\|_{\mathcal B_N}
&\le
\|R_\epsilon(s)\|
\|q(s)-(s-\mathcal A_\epsilon)
u_\epsilon^{\mathrm{app}}\|\\
&\quad+\|\eta_\epsilon\|_{\mathcal B_N}\\
&\le C_{K,N}\epsilon\|u_0\|_{\mathcal Y_N}.
\end{aligned}
\]

这证明 (5.1)。若 (5.2) 成立，将 \(u_0=R_0(s)q\) 代入，即得 (5.3)。证毕。

## 6. 整个观测空间上的强 resolvent 收敛

令

\[
\mathscr Q_{\mathrm{reg}}(s)
=
(s-\mathcal A_0)\mathscr D_{\mathrm{reg}}.
\]

假设 \(\mathscr Q_{\mathrm{reg}}(s)\) 在 \(\mathcal B_N\) 中稠密。对任意 \(q\in\mathcal B_N\)，取 \(q_n\in\mathscr Q_{\mathrm{reg}}(s)\) 使

\[
\|q-q_n\|_{\mathcal B_N}\to0.
\]

由两族 Markov resolvent 的稳定性，

\[
\begin{aligned}
\|R_\epsilon(s)q-R_0(s)q\|
\le{}&
\frac{2}{\Re s}\|q-q_n\|\\
&+\|R_\epsilon(s)q_n-R_0(s)q_n\|.
\end{aligned}
\]

先令 \(\epsilon\to0\)，再令 \(n\to\infty\)，得到

\[
\boxed{
R_\epsilon(s)q
\longrightarrow
R_0(s)q
\quad\text{in }\mathcal B_N
}
\tag{6.1}
\]

对每个 \(q\in\mathcal B_N\) 成立。这是整个观测空间上的强 resolvent 收敛；在正则核心及正则估计 (5.2) 下，收敛速度为 \(O(\epsilon)\)。

## 7. 定理的精确范围

当前定理给出两个层次的结论：

1. 对满足图域正则性的核心数据，得到显式 \(O(\epsilon)\) resolvent 误差估计。
2. 在正则核心稠密的条件下，对整个观测空间得到强 resolvent 收敛。

常数 \(C_{K,N}\) 可以依赖固定有限 \(N\)、层宽、扩散系数、门控年龄生成元、正则核心范数以及紧集 K；本定理不要求常数对 N 一致。

\(C^1_x\) 的统一误差估计需要进一步建立年龄生成元图范数下的空间椭圆正则性。本定理先关闭 \(C^0_x(\mathcal X_N)\) 强 resolvent 收敛和核心域 \(O(\epsilon)\) 估计。

正则核心上的 \(O_K(\epsilon)\) 估计还可以通过概率 resolvent 和 Dynkin 公式建立，而不要求有限偏移与零偏移过程在同一个强连续 C 空间上实现。具体构造见[概率 resolvent 核心收敛专题](semimarkov-probabilistic-core-resolvent.md)。全观测空间强 resolvent 延拓仍需要为门控构型依赖的 metric-graph 拓扑指定共同观测空间并证明核心稠密性。

## 8. 独立边界展开数值验证

使用交替 Erlang-2 相位型门控

\[
C_1\to C_2\to O_1\to O_2\to C_1
\]

作为非指数等待时间的有限维 Markov 实现。相位生成矩阵与开/闭投影不交换，因此测试保留了门控状态投影与门控生成元的耦合。

取

\[
D_-=0.7,\qquad D_+=1.2,
\]

\[
p_-=\frac{0.7}{1.9},\qquad
p_+=\frac{1.2}{1.9},
\]

并在三个复 Laplace 参数

\[
s=0.4,\qquad 0.9+0.3i,\qquad 1.7+0.8i
\]

及五个偏移量

\[
\epsilon=0.04,\ 0.02,\ 0.01,\ 0.005,\ 0.0025
\]

上检查完整矩阵值边界行。

| \(\epsilon\) | 最大关闭态边界残差 | 最大开放态通量残差 |
|---:|---:|---:|
| 0.04 | \(3.397\times10^{-3}\) | \(1.694\times10^{-3}\) |
| 0.02 | \(8.491\times10^{-4}\) | \(4.239\times10^{-4}\) |
| 0.01 | \(2.123\times10^{-4}\) | \(1.060\times10^{-4}\) |
| 0.005 | \(5.307\times10^{-5}\) | \(2.652\times10^{-5}\) |
| 0.0025 | \(1.327\times10^{-5}\) | \(6.630\times10^{-6}\) |

log-log 拟合得到关闭态和开放态残差的收敛斜率分别约为 2.000 和 1.999。这验证了有限偏移边界行在目标界面条件上的 \(O(\epsilon^2)\) 一致性。

- [矩阵值边界展开源码](../code/validate_semimarkov_boundary_expansion.py)
- [原生数值结果 JSON](../data/semimarkov_boundary_expansion_validation.json)
- [运行环境与 provenance](../provenance/semimarkov_boundary_expansion_provenance.md)

该数值检查验证局部边界展开及投影耦合；resolvent 定理的稳定性部分由 Markov 半群 resolvent 界完成。

## 9. 有限相位型门控的 Hilbert 空间收敛

有限相位型门控的有限偏移 Hilbert-resolvent 一致界现已证明。证明使用各层 edgewise \(H^2\) 正则性、非局部界面条件导出的 \(O(\sqrt\epsilon)\) 边界能量项，以及相位生成矩阵在平稳相位权重 \(L^2\) 空间中的耗散性。

具体定理、满射性证明、正则核心上的误差估计和全 Hilbert 空间强 resolvent 延拓见[有限相位 Hilbert-resolvent 专题](finite-phase-hilbert-resolvent-bound.md)。

该结论适用于任意有限 N 个独立有限相位型门控，包括 Erlang-2。连续年龄 Weibull 门控的联合 Hilbert 图域问题仍需单独处理。

## 10. 下一项

有限相位型门控的 Hilbert 空间核心、有限偏移 resolvent 一致界和全空间强 resolvent 收敛已经完成。下一项固定任务是将共同 Hilbert 空间能量估计推广到连续年龄 Weibull \(k\ge1\) 门控，闭合年龄 PDMP 与空间扩散的联合图域和正则核心；随后再处理 \(C^1_x\) 误差升级。
