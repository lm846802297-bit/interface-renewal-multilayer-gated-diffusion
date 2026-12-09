# 一般有限 N 半 Markov 门控：零偏移 resolvent 极限

**状态：** 已建立极限生成元、自然能量空间、有限偏移界面行的 Taylor 展开，以及一般有限 N 的收敛证明所需的统一正则性条件。完整的算子范数误差定理尚未完成；本文件区分已证明的结构恒等式与待闭合的估计。  
**阶段：** 第二阶段第四项  
**前置理论：** [一般有限 N 半 Markov 更新系统](general-n-semimarkov-age-renewal.md)

## 1. 目标与极限方程

空间区间由 N 个内界面 \(a_1<\cdots<a_N\) 分成 N+1 层 \(I_j=(a_{j-1},a_j)\)，各层扩散系数 \(D_j>0\)。第 r 个界面由独立交替半 Markov 门控控制，状态 \(g_r\in\{C,O\}\)，年龄 \(a_r\ge0\)，风险率 \(h_{r,g_r}(a_r)\)。

联合年龄生成元为

\[
\begin{aligned}
\mathcal L_N\varphi
={}&\sum_{r=1}^N\partial_{a_r}\varphi\\
&+\sum_{r=1}^Nh_{r,g_r}(a_r)
\left[
\varphi_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})
-\varphi_{\mathbf g}(\mathbf a)
\right].
\end{aligned}
\]

目标后向 resolvent 方程为

\[
\boxed{
(s-D_j\partial_x^2-\mathcal L_N)u_j=q_j,
\qquad x\in I_j,\quad \Re s>0.
}
\tag{1.1}
\]

外边界按问题选取反射或吸收条件。内部界面 r 的目标条件为：

关闭态分别反射，

\[
P_r^C D_r\partial_xu_r(a_r^-)=0,\qquad
P_r^C D_{r+1}\partial_xu_{r+1}(a_r^+)=0;
\tag{1.2}
\]

开放态满足值与通量连续，

\[
P_r^O[u_r(a_r^-)-u_{r+1}(a_r^+)]=0,
\tag{1.3}
\]

\[
P_r^O[
D_r\partial_xu_r(a_r^-)
-D_{r+1}\partial_xu_{r+1}(a_r^+)
]=0.
\tag{1.4}
\]

投影 \(P_r^C,P_r^O\) 只作用于第 r 个门控状态坐标；其余门控状态和所有年龄坐标均保留。

## 2. 年龄过程的自然不变测度

假设每个门控的两个平均等待时间有限：

\[
\mu_{r,g}=\int_0^\infty\Psi_{r,g}(a)\,da<\infty.
\]

第 r 个交替门控的平稳年龄—状态密度为

\[
\pi_{r,g}(a)
=
\frac{\Psi_{r,g}(a)}
{\mu_{r,C}+\mu_{r,O}}.
\]

独立门控的联合不变测度为乘积测度

\[
\Pi_N(d\mathbf g\,d\mathbf a)
=
\bigotimes_{r=1}^N
\pi_{r,g_r}(a_r)\,da_r.
\tag{2.1}
\]

定义能量空间

\[
\mathcal H_N
=
\bigoplus_{j=1}^{N+1}
L^2(I_j\times\mathcal E_N,\,
dx\,\Pi_N).
\]

年龄转移半群在 \(L^2(\Pi_N)\) 上为收缩半群；其生成元 \(\mathcal L_N\) 是耗散算子。空间扩散部分的能量形式为

\[
\mathfrak d(u,u)
=
\sum_{j=1}^{N+1}
\int_{\mathcal E_N}\int_{I_j}
D_j|\partial_xu_j|^2\,dx\,d\Pi_N.
\tag{2.2}
\]

对开放状态，形式定义域要求两侧迹相等；对关闭状态，两侧迹独立。该形式给出目标空间算子的非负扩散能量。

## 3. 有限偏移界面行的局部展开

令

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

以下展开对每个固定联合年龄状态 \(\mathbf z\) 成立，并在满足一致 \(C^2\) 界面正则性时对 \(\mathbf z\) 一致成立。

### 3.1 关闭状态

有限偏移条件为

\[
u_r(a_r^-;\mathbf z)
=
u_r(a_r-\epsilon;\mathbf z).
\]

Taylor 展开得到

\[
\partial_xu_r(a_r^-;\mathbf z)
=
\frac{\epsilon}{2}\partial_x^2u_r(a_r^-;\mathbf z)
+O(\epsilon^2).
\tag{3.1}
\]

右侧同理：

\[
\partial_xu_{r+1}(a_r^+;\mathbf z)
=
-\frac{\epsilon}{2}\partial_x^2u_{r+1}(a_r^+;\mathbf z)
+O(\epsilon^2).
\tag{3.2}
\]

因此在一致二阶导数控制下，关闭状态的法向通量为 \(O(\epsilon)\)，极限给出两侧分别反射。

### 3.2 开放状态

有限偏移重启条件为

\[
u_r(a_r^-;\mathbf z)
=
u_{r+1}(a_r^+;\mathbf z)
=
p_{r,-}u_r(a_r-\epsilon;\mathbf z)
+p_{r,+}u_{r+1}(a_r+\epsilon;\mathbf z).
\]

分别在界面两侧 Taylor 展开，得到

\[
p_{r,-}\partial_xu_r(a_r^-;\mathbf z)
-
p_{r,+}\partial_xu_{r+1}(a_r^+;\mathbf z)
=O(\epsilon).
\]

代入权重后，

\[
\boxed{
D_r\partial_xu_r(a_r^-;\mathbf z)
-
D_{r+1}\partial_xu_{r+1}(a_r^+;\mathbf z)
=O(\epsilon).
}
\tag{3.3}
\]

同时，两个单侧值与同一个重启值之差均为 \(O(\epsilon)\)，因此

\[
u_r(a_r^-;\mathbf z)-u_{r+1}(a_r^+;\mathbf z)
=O(\epsilon).
\tag{3.4}
\]

这给出开放状态下的值连续与通量连续极限。

## 4. 需要闭合的统一正则性估计

局部 Taylor 展开本身不能单独推出 resolvent 收敛。还需要对有限偏移解 \(u_\epsilon\) 证明与 \(\epsilon\) 无关的界面正则性估计。

一个足够的目标估计为

\[
\boxed{
\|u_\epsilon\|_{\mathcal Y_N}
\le C_{K,N}\|q\|_{\mathcal H_N},
\qquad s\in K\Subset\{\Re s>0\},
}
\tag{4.1}
\]

其中 \(\mathcal Y_N\) 至少控制：

- 各层的 \(H^2\) 空间正则性；
- 界面两侧的一阶导数迹；
- 年龄输运导数；
- 风险率加权切换项；
- 年龄重置边界流。

在风险率假设方面，一个可用于第一版定理的充分条件候选为：

1. 每个 \(\Psi_{r,g}\) 严格正、绝对连续、单调递减；
2. \(\mu_{r,g}<\infty\)；
3. \(h_{r,g}\) 局部有界且局部 Lipschitz；
4. \(\sup_{a\ge0}h_{r,g}(a)<\infty\)；
5. \(\Pi_N\) 为联合年龄过程的不变概率测度。

其中第 4 条是方便建立年龄重置项图范数估计的强条件；若要纳入 Weibull 形状参数小于 1 的情形，必须另外处理 \(a=0\) 的可积奇异风险率。

## 5. 条件 resolvent 误差定理

**定理（条件形式）。** 固定有限 N，令 \(K\Subset\{\Re s>0\}\)。假设：

- 年龄半群在 \(\mathcal H_N\) 上为收缩半群；
- 目标 switching-diffusion 算子在 (1.2)—(1.4) 的定义域上生成收缩半群；
- 有限偏移问题适定；
- 存在与 \(\epsilon\) 无关的估计 (4.1)，且其界面迹满足一致 \(C^2\) 控制。

则由 (3.1)—(3.4) 得到界面边界残差

\[
\|\mathcal B_\epsilon u_\epsilon\|_{\mathcal Z_N}
\le C_{K,N}\epsilon\|q\|_{\mathcal H_N}.
\tag{5.1}
\]

若目标边界系统的 Poisson 解算子在 K 上一致有界，则

\[
\boxed{
\sup_{s\in K}
\|u_\epsilon(s)-u_0(s)\|_{\mathcal H_N}
\le C_{K,N}\epsilon\|q\|_{\mathcal H_N}.
}
\tag{5.2}
\]

因此

\[
(s-\mathcal A_\epsilon)^{-1}
\longrightarrow
(s-\mathcal A_0)^{-1}
\]

在 \(\mathcal H_N\) 上局部一致强收敛；在上述统一边界估计成立时具有 \(O_K(\epsilon)\) 误差阶。

**证明状态：** 局部边界残差 (5.1) 已由 Taylor 展开得到；一般有限 N 下统一年龄—空间正则性估计 (4.1) 和 Poisson 解算子的一致界仍需独立证明。因此 (5.2) 目前是条件定理，不登记为已完成的无条件收敛定理。

## 6. 当前严格结论

已经得到：

1. 一般有限 N 的目标年龄扩展后向算子及界面定义域；
2. 独立半 Markov 年龄过程的乘积不变测度；
3. 目标扩散能量形式；
4. 关闭状态的 \(O(\epsilon)\) 反射边界残差；
5. 开放状态的 \(O(\epsilon)\) 值连续和通量连续残差；
6. 从边界残差到 resolvent 误差的条件估计路线。

尚待完成的唯一核心分析任务是：证明统一年龄—空间正则性估计 (4.1)，并验证目标 Poisson 解算子在紧 Laplace 集 K 上的一致有界性。

## 7. 下一项证明任务

首先证明年龄重置生成元的图范数估计。对每个门控，研究

\[
\partial_a v_g-h_g(a)v_g
\]

与重置流

\[
\int_0^\infty h_{\bar g}(a)v_{\bar g}(a)\,da
\]

之间的闭合估计。然后与分层空间椭圆估计组合，得到 (4.1)。

在这一估计完成之前，不将 \(O_K(\epsilon)\) 条件结论升级为一般有限 N 的无条件收敛定理。
