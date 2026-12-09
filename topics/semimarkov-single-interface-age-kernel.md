# 单界面半 Markov 门控：年龄结构转移核与扩散首次到达更新

**状态：** 单界面交替半 Markov 门控的年龄结构生成元、任意切换次数的精确转移核、与指数 Markov 门控的极限关系，以及与单层 Brownian 首次到达核的组合公式均已建立。Weibull 非指数算例通过概率质量、指数极限和独立 Monte Carlo 检验。  
**阶段：** 第二阶段第一项  
**对应主项目：** [Renewal Theory for Diffusion Across Multiple Stochastically Gated Interfaces](multilayer-stochastic-gated-interfaces.md)

## 1. 模型与符号

内部界面位于 \(x=0\)，左、右扩散区域分别为

\[
I_-=(-L_-,0),\qquad I_+=(0,L_+),
\]

扩散系数为 \(D_->0,D_+>0\)。外端点反射，内界面由一个交替开闭的随机门控控制：

\[
C\longrightarrow O\longrightarrow C\longrightarrow\cdots.
\]

门控处于状态 \(g\in\{C,O\}\) 时，距最近一次状态切换的时间为年龄 \(a\)。状态 \(g\) 的等待时间生存函数、密度和风险率分别为

\[
\Psi_g(a),\qquad
\psi_g(a)=-\Psi_g'(a),\qquad
h_g(a)=\frac{\psi_g(a)}{\Psi_g(a)}.
\]

假设 \(\Psi_g(0)=1\)、\(\Psi_g(a)\to0\)，且等待时间分布绝对连续。门控过程与 Brownian 运动相互独立。

特别地，Weibull 门控为

\[
\Psi_g(a)=\exp[-(a/\tau_g)^{k_g}],
\]

\[
\psi_g(a)=\frac{k_g}{\tau_g}
(a/\tau_g)^{k_g-1}\exp[-(a/\tau_g)^{k_g}],
\]

\[
h_g(a)=\frac{k_g}{\tau_g}(a/\tau_g)^{k_g-1}.
\]

\(k_g=1\) 对应指数等待时间；\(k_g\ne1\) 对应非指数等待时间。

## 2. 年龄结构生成元

联合门控状态定义为

\[
Z(t)=(G(t),A(t)).
\]

在状态 \(g\) 且年龄 \(a\) 时，年龄以单位速度增长；门控以瞬时风险率 \(h_g(a)\) 切换到 \(\bar g\)，并将年龄重置为零。

对有界可微测试函数 \(\varphi=(\varphi_C,\varphi_O)\)，联合状态过程的后向生成元为

\[
\boxed{
(\mathcal L\varphi)_g(a)
=
\partial_a\varphi_g(a)
+h_g(a)\left[\varphi_{\bar g}(0)-\varphi_g(a)\right].
}
\tag{2.1}
\]

该生成元将半 Markov 门控提升为年龄扩展状态空间上的 Markov 过程。

令 \(p_g(x,a,t)\) 表示粒子位置、门控状态和门控年龄的联合密度。在层内部，前向方程为

\[
\boxed{
\partial_t p_g+\partial_a p_g
=
D(x)\partial_x^2p_g-h_g(a)p_g.
}
\tag{2.2}
\]

年龄零点的切换流满足

\[
\boxed{
p_g(x,0,t)
=
\int_0^\infty h_{\bar g}(a)
p_{\bar g}(x,a,t)\,da.
}
\tag{2.3}
\]

式 (2.3) 中，切换前后粒子位置保持不变。

界面条件逐年龄成立。关闭状态分别反射：

\[
D_-\partial_xp_C(0^-,a,t)=0,\qquad
D_+\partial_xp_C(0^+,a,t)=0.
\tag{2.4}
\]

开放状态满足密度和扩散通量连续：

\[
p_O(0^-,a,t)=p_O(0^+,a,t),
\tag{2.5}
\]

\[
D_-\partial_xp_O(0^-,a,t)
=
D_+\partial_xp_O(0^+,a,t).
\tag{2.6}
\]

年龄变量必须保留到界面更新计算中；对年龄积分会丢失非指数等待时间所需的剩余等待信息。

## 3. 任意切换次数的精确年龄转移核

这是本阶段的核心公式。

### 3.1 初始年龄对应的剩余等待时间

从状态 \(g\)、年龄 \(a\) 出发，在接下来 \(t\) 时间内没有发生切换的概率为

\[
S_g(a,t)=\frac{\Psi_g(a+t)}{\Psi_g(a)}.
\tag{3.1}
\]

第一次切换的剩余等待时间密度为

\[
\boxed{
k_g(a,t)=\frac{\psi_g(a+t)}{\Psi_g(a)}.
}
\tag{3.2}
\]

因此，只有在 \(a=0\) 时，下一次等待时间才服从完整的原始分布 \(\psi_g\)。初始年龄为 \(a>0\) 时必须使用条件剩余等待分布 (3.2)。

### 3.2 第 n 次切换的时间密度

记 \(g_n\) 为从 \(g_0=g\) 出发切换 n 次后的状态：

\[
g_n=
\begin{cases}
g,&n\text{ 为偶数},\\
\bar g,&n\text{ 为奇数}.
\end{cases}
\]

令 \(r_n(t\mid g,a)\) 表示第 n 次切换恰好发生在时间 t 的密度。则

\[
r_1(t\mid g,a)=k_g(a,t),
\tag{3.3}
\]

\[
\boxed{
r_{n+1}(\cdot\mid g,a)
=
r_n(\cdot\mid g,a)*\psi_{g_n}(\cdot),
}
\tag{3.4}
\]

其中卷积定义为

\[
(f*q)(t)=\int_0^t f(u)q(t-u)\,du.
\]

式 (3.4) 中，第 n 次切换后进入状态 \(g_n\)，因此下一段等待时间服从 \(\psi_{g_n}\)。

### 3.3 最终年龄—状态转移核

若在观察时间 t 之前恰好发生 n 次切换，最后一次切换发生于 \(t-a'\)，那么最终门控年龄就是 \(a'\)，并且最后一个状态还需持续至少 \(a'\) 时间。

因此，对于 \(n\ge1\)，最终年龄密度为

\[
r_n(t-a'\mid g,a)\Psi_{g_n}(a'),
\qquad 0\le a'\le t.
\]

将零次切换的原子项与所有正切换次数相加，得到精确转移核：

\[
\boxed{
\begin{aligned}
&\mathsf P_t((g,a),dg'\,da')\\
={}&
S_g(a,t)\,
\delta_g(dg')\delta_{a+t}(da')\\
&+
\sum_{n=1}^{\infty}
\mathbf1_{\{g'=g_n\}}
r_n(t-a'\mid g,a)
\Psi_{g_n}(a')
\mathbf1_{[0,t]}(a')\,da'.
\end{aligned}
}
\tag{3.5}
\]

该展开包含任意次数的门控切换。每一项都非负。

### 3.4 概率归一化

按观察时间之前发生的切换次数划分互斥事件，得到

\[
\boxed{
\frac{\Psi_g(a+t)}{\Psi_g(a)}
+
\sum_{n=1}^{\infty}
\int_0^t
r_n(t-a'\mid g,a)\Psi_{g_n}(a')\,da'
=1.
}
\tag{3.6}
\]

式 (3.6) 是年龄转移核的概率守恒恒等式，也是后续数值实现的首要验收条件。

## 4. 平稳年龄分布

假设两个状态的平均等待时间有限：

\[
\mu_g=\int_0^\infty\Psi_g(a)\,da.
\]

交替更新过程的周期平均长度为

\[
\mu_{\mathrm{cyc}}=\mu_C+\mu_O.
\]

平稳联合年龄密度为

\[
\boxed{
\pi_g(a)=\frac{\Psi_g(a)}{\mu_C+\mu_O}.
}
\tag{4.1}
\]

对应的状态平稳概率为

\[
\boxed{
\pi_g^{\mathrm{state}}
=
\frac{\mu_g}{\mu_C+\mu_O}.
}
\tag{4.2}
\]

并且两个状态在年龄零点的平稳进入流相等：

\[
\int_0^\infty h_g(a)\pi_g(a)\,da
=
\frac{1}{\mu_C+\mu_O}.
\tag{4.3}
\]

因此，非指数门控的平稳初始条件需要采用 (4.1)；若从切换瞬间开始研究，则采用年龄零点初始条件。两种初始方案在模型中明确区分。

## 5. 与 Brownian 首次到达核的精确组合

### 5.1 单侧 killed Brownian 过程

在每一侧，暂时将内部界面设为吸收边界，外端点保持反射。令 \(T_\pm\) 为粒子从相应一侧首次到达界面 \(x=0\) 的时间，\(f_\pm(y,t)\) 为其密度。

定义门控年龄转移算子

\[
(\mathcal T_t\phi)(z)
=
\int\phi(z')\mathsf P_t(z,dz').
\]

由于门控过程与 Brownian 运动独立，联合首次到达核为

\[
\boxed{
\mathsf K_\pm(y,s;z,dz')
=
\int_0^\infty
e^{-st}f_\pm(y,t)
\mathsf P_t(z,dz')\,dt.
}
\tag{5.1}
\]

作用在年龄—状态测试函数上的形式为

\[
\boxed{
(\mathcal K_\pm(y,s)\phi)(z)
=
\int_0^\infty e^{-st}f_\pm(y,t)
(\mathcal T_t\phi)(z)\,dt.
}
\tag{5.2}
\]

同一乘积结构也给出层内 killed propagator 的年龄扩展版本：

\[
\boxed{
\mathsf G_\pm(x,y,s;z,dz')
=
\int_0^\infty e^{-st}
p_\pm^D(x,t\mid y)\mathsf P_t(z,dz')\,dt,
}
\tag{5.3}
\]

其中 \(p_\pm^D\) 是外端点反射、界面吸收的 Brownian killed propagator。

### 5.2 Brownian 首次到达 Laplace 变换

令 \(L\) 为某一侧区域长度，\(D\) 为扩散系数，\(d\) 为初始位置到界面的距离。外端点反射、界面吸收时，

\[
\boxed{
\widehat f(d,z)
=
\mathbb E_d[e^{-zT}]
=
\frac{
\cosh\left(\sqrt{z/D}(L-d)\right)
}{
\cosh\left(\sqrt{z/D}L\right)
},
\qquad \Re z>0.
}
\tag{5.4}
\]

左右两侧分别代入 \((L_-,D_-,d_-)\) 和 \((L_+,D_+,d_+)\)。

### 5.3 有限偏移的单界面更新方程

取 \(0<\epsilon<\min(L_-,L_+)\)，在界面首次到达后实施有限偏移重启。

异质扩散的开放状态重启权重为

\[
p_-=\frac{D_-}{D_-+D_+},
\qquad
p_+=\frac{D_+}{D_-+D_+}.
\tag{5.5}
\]

设 \(U_-(y;z)\)、\(U_+(y;z)\) 为任意有界折扣加性观测量的后向期望，定义

\[
G_\pm^q(y;z)
=
\mathbb E_{y,z}
\left[
\int_0^{T_\pm}e^{-st}
q_\pm(X_t,Z_t)\,dt
\right].
\]

界面到达后的重启函数为

\[
(\mathcal B_-U)(g,a)=
\begin{cases}
U_-(-\epsilon;g,a),&g=C,\\
p_-U_-(-\epsilon;g,a)+p_+U_+(+\epsilon;g,a),&g=O,
\end{cases}
\tag{5.6}
\]

\[
(\mathcal B_+U)(g,a)=
\begin{cases}
U_+(+\epsilon;g,a),&g=C,\\
p_-U_-(-\epsilon;g,a)+p_+U_+(+\epsilon;g,a),&g=O.
\end{cases}
\tag{5.7}
\]

由首次到达时刻的强 Markov 性质，年龄扩展状态下的更新方程为

\[
\boxed{
U_\pm(y;z)
=
G_\pm^q(y;z)
+
\left[
\mathcal K_\pm(y,s)\mathcal B_\pm U
\right](z).
}
\tag{5.8}
\]

关键在于：界面到达时保留当前门控年龄。只有真实发生门控切换时，年龄才重置为零。式 (5.8) 因而完整保留了门控等待时间的非指数记忆。

## 6. 指数 Markov 极限

令

\[
\Psi_C(a)=e^{-\beta a},
\qquad
\Psi_O(a)=e^{-\alpha a}.
\]

此时

\[
h_C(a)=\beta,\qquad h_O(a)=\alpha.
\]

对年龄积分后，门控状态边缘分布满足两状态 Markov 方程。采用列概率约定，

\[
Q=
\begin{pmatrix}
-\beta&\alpha\\
\beta&-\alpha
\end{pmatrix},
\qquad
\mathsf P_t^{\mathrm{state}}=e^{Qt}.
\]

因此首次到达核变为

\[
\begin{aligned}
\mathsf K_\pm^{\mathrm{state}}(y,s)
&=
\int_0^\infty e^{-st}
f_\pm(y,t)e^{Qt}\,dt\\
&=
\widehat f_\pm(y,sI-Q).
\end{aligned}
\]

代入 (5.4)：

\[
\boxed{
\mathsf K_\pm^{\mathrm{state}}(y,s)
=
\frac{
\cosh\left(
\sqrt{(sI-Q)/D_\pm}(L_\pm-d_\pm)
\right)
}{
\cosh\left(
\sqrt{(sI-Q)/D_\pm}L_\pm
\right)
}.
}
\tag{6.1}
\]

这正是第一阶段矩阵值首次到达核的形式。因此第二阶段的年龄结构更新核在指数等待时间下严格恢复第一阶段的 Markov 更新理论。

## 7. 数值验证

### 7.1 非指数 Weibull 门控

取

\[
\tau_C=0.8,\quad k_C=1.6,
\qquad
\tau_O=1.1,\quad k_O=2.1.
\]

初始门控状态为 C，初始年龄为 \(a_0=0.25\)，观察时间为 \(t=3\)。

利用 (3.3)—(3.5) 的卷积展开计算最终状态概率，并与独立 Weibull 更新过程 Monte Carlo 模拟比较。

| 指标 | 结果 |
|---|---:|
| 粗网格步长 | \(5\times10^{-4}\) |
| 细网格步长 | \(2.5\times10^{-4}\) |
| 最大切换次数截断 | 40 |
| 最终 C 概率 | 0.4205025416 |
| 最终 O 概率 | 0.5794964518 |
| 总概率质量 | 0.9999989933 |
| 概率质量残差 | \(1.01\times10^{-6}\) |
| Monte Carlo 轨迹数 | 250,000 |
| Monte Carlo C 概率 | 0.4206600000 |
| Monte Carlo O 概率 | 0.5793400000 |
| 单状态 Monte Carlo 标准误 | \(9.87\times10^{-4}\) |

两个状态的解析卷积结果与独立 Monte Carlo 结果之差均约为 \(1.6\times10^{-4}\)，低于 0.17 个 Monte Carlo 标准误。

网格由 \(5\times10^{-4}\) 加密至 \(2.5\times10^{-4}\) 时，概率质量残差由 \(3.07\times10^{-6}\) 降至 \(1.01\times10^{-6}\)。

### 7.2 指数极限验证

取

\[
\beta=1.3,\qquad \alpha=0.7,\qquad t=2.5.
\]

比较年龄核卷积展开与精确矩阵指数 \(e^{Qt}\)。

| 指标 | 粗网格 | 细网格 |
|---|---:|---:|
| 步长 | \(5\times10^{-4}\) | \(2.5\times10^{-4}\) |
| 最大状态概率误差 | \(3.75\times10^{-8}\) | \(9.39\times10^{-9}\) |
| 总质量残差绝对值 | \(6.41\times10^{-8}\) | \(1.60\times10^{-8}\) |

指数极限与 Markov 矩阵传播一致，网格加密使误差进一步降低。

### 7.3 平稳年龄分布

对同一组 Weibull 参数，

\[
\mu_C=0.7172594240,\qquad
\mu_O=0.9742629753.
\]

平稳状态概率为

\[
\pi_C=0.4240318806,\qquad
\pi_O=0.5759681194.
\]

两个状态的年龄零点进入流均为

\[
\frac{1}{\mu_C+\mu_O}=0.5911834217.
\]

平稳联合年龄密度归一化为 1。

### 7.4 Brownian 首次到达核

对左侧取 \(L_-=0.4,D_-=0.7,d_-=0.15\)，右侧取 \(L_+=0.6,D_+=1.2,d_+=0.2\)，在 \(s=0.9\) 下得到

\[
\widehat f_-=0.9418954313,
\qquad
\widehat f_+=0.9319348485.
\]

这两项与年龄转移核按式 (5.1) 组合，构成完整单界面半 Markov 更新方程的首次到达部分。

## 8. 数值实现与复现

- [年龄核验证源码](../code/validate_single_gate_age_kernel.py)
- [原生数值结果 JSON](../data/single_gate_age_kernel_validation.json)
- [运行环境、源码哈希和输入哈希](../provenance/single_gate_age_kernel_provenance.md)

复现命令：

~~~bash
python code/validate_single_gate_age_kernel.py
~~~

## 9. 本阶段结论与下一项任务

已经建立：

1. 单界面交替半 Markov 门控的年龄扩展生成元；
2. 任意初始年龄下的条件剩余等待时间分布；
3. 任意切换次数的精确年龄—状态转移核；
4. 概率守恒恒等式和平稳年龄分布；
5. 年龄核与单侧 Brownian 首次到达核的精确组合；
6. 指数 Markov 极限及独立数值验证。

两个独立半 Markov 门控的联合年龄核、一般有限 \(N\) 的算子值块三对角更新系统，以及零偏移 resolvent 的正则核心 \(O(\epsilon)\) 误差定理和全观测空间强收敛均已完成。对应结果见[双门控年龄核专题](two-gate-semimarkov-age-kernel.md)、[一般有限 N 更新专题](general-n-semimarkov-age-renewal.md)和[零偏移 resolvent 专题](general-n-semimarkov-resolvent-limit.md)。下一项固定任务是验证具体 Weibull/Erlang 门控族的正则核心稠密性与图域估计。
