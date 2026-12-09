# 一般有限 N 半 Markov 门控：年龄扩展算子值更新系统

**状态：** 一般有限 \(N\) 的联合年龄生成元、张量积年龄转移核、共同 Brownian 首次到达算子核及 \(2N\) 源点算子值块三对角更新系统已建立。固定有限偏移下的存在唯一性和后向方程等价性已证明；零偏移 resolvent 的正则核心 \(O(\epsilon)\) 误差定理及整个观测空间的强 resolvent 收敛已建立。N=3 年龄核程序已执行，原生结果/provenance 归档单独跟踪。
**阶段：** 第二阶段第三项  
**前置专题：** [单界面年龄核](semimarkov-single-interface-age-kernel.md)、[双门控年龄核](two-gate-semimarkov-age-kernel.md)

## 1. 一般有限 N 的年龄扩展状态

设有 N 个内部界面

\[
a_1<a_2<\cdots<a_N,
\]

以及 N+1 个扩散层

\[
I_j=(a_{j-1},a_j),\qquad j=1,\ldots,N+1.
\]

第 r 个界面由独立交替半 Markov 门控控制。定义

\[
G_r(t)\in\{C,O\},\qquad A_r(t)\ge0,
\]

其中 \(A_r\) 是第 r 个门控自最近一次切换以来的年龄。门控状态 g 的风险率为 \(h_{r,g}(a)\)。

联合年龄状态空间为

\[
\mathcal E_N=\{C,O\}^N\times\mathbb R_+^N,
\]

联合状态记为

\[
\mathbf z=(\mathbf g,\mathbf a),
\qquad
\mathbf g=(g_1,\ldots,g_N),\quad
\mathbf a=(a_1,\ldots,a_N).
\]

## 2. 联合年龄生成元与转移半群

令 \(\mathbf g^{(r)}\) 表示只翻转第 r 个门控状态，\(\mathbf a^{(r\to0)}\) 表示只将第 r 个年龄设为零。对有界可微测试函数 \(\varphi\)，联合后向生成元为

\[
\boxed{
\begin{aligned}
(\mathcal L_N\varphi)_{\mathbf g}(\mathbf a)
={}&
\sum_{r=1}^N\partial_{a_r}\varphi_{\mathbf g}(\mathbf a)\\
&+
\sum_{r=1}^N h_{r,g_r}(a_r)
\left[
\varphi_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})
-\varphi_{\mathbf g}(\mathbf a)
\right].
\end{aligned}
}
\tag{2.1}
\]

由于 N 个门控独立，联合年龄转移核严格因子化：

\[
\boxed{
\mathsf P_t^{(N)}(\mathbf z,d\mathbf z')
=
\bigotimes_{r=1}^N
\mathsf P_{r,t}(z_r,dz_r').
}
\tag{2.2}
\]

其中每个单门控核 \(\mathsf P_{r,t}\) 由[单界面专题](semimarkov-single-interface-age-kernel.md)的任意切换次数路径展开给出。

## 3. 年龄扩展 switching-diffusion 方程

令 \(p_{j,\mathbf g}(x,\mathbf a,t)\) 为第 j 层中粒子位置、联合门控状态和年龄的密度。层内部的前向方程为

\[
\boxed{
\begin{aligned}
\partial_t p_{j,\mathbf g}
+\sum_{r=1}^N\partial_{a_r}p_{j,\mathbf g}
={}&D_j\partial_x^2p_{j,\mathbf g}\\
&-\left[
\sum_{r=1}^N h_{r,g_r}(a_r)
\right]p_{j,\mathbf g}.
\end{aligned}
}
\tag{3.1}
\]

对每个 r，年龄坐标 \(a_r=0\) 上的流入条件为

\[
\boxed{
\begin{aligned}
&p_{j,\mathbf g}
(x,\mathbf a_{-r},a_r=0,t)\\
&\quad=
\int_0^\infty
h_{r,\bar g_r}(a_r')
p_{j,\mathbf g^{(r)}}
(x,\mathbf a_{-r},a_r',t)\,da_r'.
\end{aligned}
}
\tag{3.2}
\]

这里 \(\mathbf a_{-r}\) 表示除第 r 个坐标以外的所有年龄坐标。式 (3.2) 表明第 r 个门控切换时只重置 \(a_r\)，其他年龄保持原值。

在界面 \(a_r\) 上，对其余门控状态与年龄逐点施加条件：

- 若 \(g_r=C\)，两侧分别反射：
  \[
  D_r\partial_xp_{r,\mathbf g}(a_r^-,\mathbf a,t)=0,
  \qquad
  D_{r+1}\partial_xp_{r+1,\mathbf g}(a_r^+,\mathbf a,t)=0.
  \]
- 若 \(g_r=O\)，开放状态的密度和通量连续：
  \[
  p_{r,\mathbf g}(a_r^-,\mathbf a,t)
  =
  p_{r+1,\mathbf g}(a_r^+,\mathbf a,t),
  \]
  \[
  D_r\partial_xp_{r,\mathbf g}(a_r^-,\mathbf a,t)
  =
  D_{r+1}\partial_xp_{r+1,\mathbf g}(a_r^+,\mathbf a,t).
  \]

因此年龄结构只增加门控状态空间的连续年龄坐标；每个界面的物理传输规则仍由该界面的门控状态决定。

## 4. 共同 Brownian 首次到达算子核

在第 j 层内，将相邻内部界面暂时设为吸收边界，外部边界保持反射。令

\[
T_j=\inf\{t>0:X_t\text{ 到达第 j 层的某个内部界面}\}.
\]

对相邻界面 r，记 Brownian 首次从第 j 层到达界面 r 的密度为 \(f_{j,r}(y,t)\)。它只由层几何和扩散系数决定，与门控年龄无关。

定义联合年龄半群在有界函数上的作用：

\[
(\mathcal T_t^{(N)}\phi)(\mathbf z)
=
\int_{\mathcal E_N}
\phi(\mathbf z')\mathsf P_t^{(N)}(\mathbf z,d\mathbf z').
\]

于是共同 Brownian 首次到达核为

\[
\boxed{
\begin{aligned}
&(\mathcal K_{j,r}^{(N)}(y,s)\phi)(\mathbf z)\\
&\quad=
\int_0^\infty e^{-st}
f_{j,r}(y,t)
(\mathcal T_t^{(N)}\phi)(\mathbf z)\,dt.
\end{aligned}
}
\tag{4.1}
\]

该积分在同一个 Brownian 首次到达时间 t 上同时传播全部 N 个门控年龄。

## 5. 界面重启算子

取

\[
0<\epsilon<
\frac12\min_{1\le j\le N+1}(a_j-a_{j-1}),
\]

并定义第 r 个界面的扩散重启权重

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\tag{5.1}
\]

用 \(U_{r,-}(\mathbf z)\)、\(U_{r,+}(\mathbf z)\) 表示粒子分别从 \(a_r-\epsilon\) 和 \(a_r+\epsilon\) 出发时的后向期望。

从左侧到达界面 r 后的重启算子为

\[
\boxed{
(\mathcal B_{r,-}U)(\mathbf z)
=
\begin{cases}
U_{r,-}(\mathbf z),&g_r=C,\\
p_{r,-}U_{r,-}(\mathbf z)
+p_{r,+}U_{r,+}(\mathbf z),&g_r=O.
\end{cases}
}
\tag{5.2}
\]

从右侧到达时为

\[
\boxed{
(\mathcal B_{r,+}U)(\mathbf z)
=
\begin{cases}
U_{r,+}(\mathbf z),&g_r=C,\\
p_{r,-}U_{r,-}(\mathbf z)
+p_{r,+}U_{r,+}(\mathbf z),&g_r=O.
\end{cases}
}
\tag{5.3}
\]

所有门控年龄在界面到达和粒子重启时保持不变。年龄重置只发生于真实门控切换。

## 6. 一般有限 N 的算子值更新方程

令 \(q_j(x,\mathbf z)\) 为有界加性观测量，定义 killed excursion 的折扣期望

\[
G_j^q(y;\mathbf z)
=
\mathbb E_{y,\mathbf z}
\left[
\int_0^{T_j}e^{-st}
q_j(X_t,\mathbf Z_t)\,dt
\right].
\]

由联合过程 \((X_t,\mathbf Z_t)\) 在首次到达时刻的强 Markov 性质，

\[
\boxed{
\begin{aligned}
U_j(y;\mathbf z)
={}&G_j^q(y;\mathbf z)\\
&+
\sum_{r\in\partial j}
\left[
\mathcal K_{j,r}^{(N)}(y,s)
\mathcal B_{r,\operatorname{side}(j,r)}U
\right](\mathbf z).
\end{aligned}
}
\tag{6.1}
\]

其中 \(\partial j\) 是第 j 层相邻的内部界面集合，\(\operatorname{side}(j,r)\) 表示粒子从该层到达界面 r 的方向。

将

\[
U_{r,-}=U_r(a_r-\epsilon;\cdot),
\qquad
U_{r,+}=U_{r+1}(a_r+\epsilon;\cdot)
\]

代入 (6.1)，得到 \(2N\) 个重启源点函数的联合更新系统：

\[
\boxed{
\mathbf U
=
\mathbf G+
\mathbb A_N^\epsilon(s)\mathbf U.
}
\tag{6.2}
\]

### 6.1 算子值块三对角结构

按照

\[
(1,-),(1,+),(2,-),(2,+),\ldots,(N,-),(N,+)
\]

排列源点。源点 \((r,-)\) 位于第 r 层，只能从界面 \(r-1\) 或 r 首次离开；源点 \((r,+)\) 位于第 r+1 层，只能从界面 r 或 \(r+1\) 首次离开。

因此 \(\mathbb A_N^\epsilon(s)\) 在界面源点指标上保持块三对角结构：

\[
\boxed{
\mathbb A_N^\epsilon=
\begin{pmatrix}
A_{11}&A_{12}&0&\cdots&0\\
A_{21}&A_{22}&A_{23}&\ddots&\vdots\\
0&A_{32}&A_{33}&\ddots&0\\
\vdots&\ddots&\ddots&\ddots&A_{N-1,N}\\
0&\cdots&0&A_{N,N-1}&A_{NN}
\end{pmatrix}.
}
\tag{6.3}
\]

每个 \(A_{rs}\) 是作用于联合年龄状态函数空间的有界积分算子。第一阶段的有限维矩阵块由此升级为年龄扩展状态空间上的算子块；\(2N\) 个重启源点的拓扑结构保持不变。

## 7. 固定有限偏移下的存在唯一性

令

\[
\mathcal X_N=
\mathcal B_b(\mathcal E_N)^{2N}
\]

为 \(2N\) 个有界可测年龄—状态函数组成的 Banach 空间，采用最大值范数。

联合年龄半群为 Markov 收缩半群，因此

\[
\|\mathcal T_t^{(N)}\|_{\infty\to\infty}\le1.
\]

界面重启算子是状态选择或概率凸组合，故

\[
\|\mathcal B_{r,\pm}\|\le1.
\]

令 \(\sigma=\Re s>0\)。对每个源点 y，层内首次到达时间 \(T_j\) 几乎处处严格为正，故

\[
\sum_{r\in\partial j}
\|\mathcal K_{j,r}^{(N)}(y,s)\|
\le
\mathbb E_y[e^{-\sigma T_j}]<1.
\]

由于有限偏移下只有有限个源点，存在

\[
\rho_{\epsilon,\sigma}<1
\]

使得

\[
\boxed{
\|\mathbb A_N^\epsilon(s)\|_{\mathcal X_N\to\mathcal X_N}
\le\rho_{\epsilon,\sigma}<1.
}
\tag{7.1}
\]

因此 Neumann 级数收敛：

\[
\boxed{
\mathbf U
=
(I-\mathbb A_N^\epsilon(s))^{-1}\mathbf G
=
\sum_{m=0}^{\infty}
(\mathbb A_N^\epsilon(s))^m\mathbf G.
}
\tag{7.2}
\]

这证明了固定有限偏移、\(\Re s>0\) 下算子值更新系统的唯一有界解。

## 8. 与年龄扩展后向方程的等价性

在第 j 层，年龄扩展过程的后向方程为

\[
\boxed{
D_j\partial_x^2u_j
+\mathcal L_Nu_j
-su_j
=
-q_j.
}
\tag{8.1}
\]

在界面 r，有限偏移边界条件逐门控状态施加：

关闭状态：

\[
u_r(a_r^-;\mathbf z)
=
u_r(a_r-\epsilon;\mathbf z),
\]

\[
u_{r+1}(a_r^+;\mathbf z)
=
u_{r+1}(a_r+\epsilon;\mathbf z),
\qquad g_r=C.
\tag{8.2}
\]

开放状态：

\[
\begin{aligned}
u_r(a_r^-;\mathbf z)
&=u_{r+1}(a_r^+;\mathbf z)\\
&=
p_{r,-}u_r(a_r-\epsilon;\mathbf z)
+p_{r,+}u_{r+1}(a_r+\epsilon;\mathbf z),
\qquad g_r=O.
\end{aligned}
\tag{8.3}
\]

对 (8.1) 在每层内应用 Dynkin 公式，并在首次到达时刻 \(T_j\) 停止，得到 (6.1)。反过来，(7.2) 的 Neumann 展开逐项对应粒子经历的 successive killed Brownian excursions 和界面重启，因此其唯一解满足 (8.1)—(8.3) 的有限偏移后向问题。

所以，算子值更新系统与年龄扩展 switching-diffusion 的有限偏移后向方程严格等价。

当 \(\epsilon\to0\) 时，局部界面展开给出目标条件：

- 关闭状态：两侧分别满足零法向通量；
- 开放状态：函数值连续，且扩散通量连续。

一般有限 N 的紧集一致 resolvent 收敛及其误差阶将作为下一项独立定理处理。

## 9. N=3 数值实现状态

已建立三门控年龄核验证程序，采用三个不同 Weibull 等待时间分布。程序设计用于检查：

1. 三个单门控年龄核的张量积；
2. 八个联合门控状态的概率分布；
3. 独立三门控 Monte Carlo 对照；
4. 三门控指数极限下的八状态 Kronecker 和生成矩阵对照。

源码已归档：

- [N=3 年龄核验证源码](../code/validate_n3_semimarkov_age_kernel.py)

该程序尚未形成经核验的原生运行结果与完整 provenance，因此不作为本轮已完成的数值证据，也不影响零偏移 resolvent 定理的数学结论。

## 11. 零偏移 resolvent 收敛定理

一般有限 \(N\) 的零偏移极限已经建立，见[零偏移 resolvent 收敛专题](general-n-semimarkov-resolvent-limit.md)。

核心结论分为两层：

1. 对满足 \(C^2_x(D(\mathcal L_N))\) 图域正则性的稠密核心数据，有限偏移 resolvent 满足
   \[
   \|R_\epsilon(s)q-R_0(s)q\|_{\mathcal B_N}
   \le C_{K,N}\epsilon\|R_0(s)q\|_{\mathcal Y_N}.
   \]
2. 利用 Markov resolvent 的统一收缩界和正则核心稠密性，对整个观测空间得到强 resolvent 收敛
   \[
   R_\epsilon(s)q\longrightarrow R_0(s)q.
   \]

证明采用有限偏移边界行的 \(O(\epsilon^2)\) 残差、\(O(\epsilon)\) 图域边界校正和 Markov resolvent 稳定性。该定理对每个固定有限 \(N\) 成立，常数允许依赖 \(N\)。

下一项固定任务是对具体门控分布族建立正则核心稠密性与 resolvent 图域估计，特别是验证 Weibull/Erlang 风险率下的 \(C^2_x(D(\mathcal L_N))\) 正则性，并研究 \(C^1_x\) 误差升级。
