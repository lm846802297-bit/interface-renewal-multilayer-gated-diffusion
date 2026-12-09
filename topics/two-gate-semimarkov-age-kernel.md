# 两个独立半 Markov 门控：联合年龄核与共同首次到达更新

**状态：** 两个独立半 Markov 门控的联合年龄生成元、张量积转移核、年龄结构前向方程和共同 Brownian 首次到达更新核已建立。Weibull 联合概率通过独立 Monte Carlo 验证；指数极限与四状态 Markov 矩阵指数一致。  
**阶段：** 第二阶段第二项  
**前置结果：** [单界面半 Markov 年龄核](semimarkov-single-interface-age-kernel.md)  
**对应主项目：** [多层随机门控界面扩散](multilayer-stochastic-gated-interfaces.md)

## 1. 联合年龄状态

考虑两个相互独立的交替半 Markov 门控。第 r 个门控的状态、年龄和风险率分别为

\[
G_r(t)\in\{C,O\},\qquad A_r(t)\ge0,\qquad
h_{r,g}(a),\quad r=1,2.
\]

联合年龄状态为

\[
Z(t)=(G_1(t),A_1(t),G_2(t),A_2(t)).
\]

两个年龄分别以单位速度增长。第 r 个门控发生切换时，只将 \(A_r\) 重置为零，另一个门控的年龄保持连续。

对测试函数 \(\varphi_{g_1,g_2}(a_1,a_2)\)，联合后向生成元为

\[
\boxed{
\begin{aligned}
(\mathcal L_2\varphi)_{g_1,g_2}
={}&
\partial_{a_1}\varphi_{g_1,g_2}
+\partial_{a_2}\varphi_{g_1,g_2}\\
&+h_{1,g_1}(a_1)
\left[
\varphi_{\bar g_1,g_2}(0,a_2)
-\varphi_{g_1,g_2}(a_1,a_2)
\right]\\
&+h_{2,g_2}(a_2)
\left[
\varphi_{g_1,\bar g_2}(a_1,0)
-\varphi_{g_1,g_2}(a_1,a_2)
\right].
\end{aligned}
}
\tag{1.1}
\]

这里每个切换项只作用于对应门控的状态和年龄坐标。

## 2. 联合年龄转移核的精确因子化

记第 r 个单门控年龄转移核为

\[
\mathsf P_{r,t}(z_r,dz_r'),
\qquad z_r=(g_r,a_r).
\]

由于两个门控独立，联合转移核严格满足

\[
\boxed{
\mathsf P_t^{(2)}(z_1,z_2;dz_1',dz_2')
=
\mathsf P_{1,t}(z_1,dz_1')
\otimes
\mathsf P_{2,t}(z_2,dz_2').
}
\tag{2.1}
\]

等价地，对任意可积测试函数，

\[
\mathbb E_{z_1,z_2}
[\phi(Z_1(t),Z_2(t))]
=
\int\phi(z_1',z_2')
\mathsf P_{1,t}(z_1,dz_1')
\mathsf P_{2,t}(z_2,dz_2').
\]

将单门控第 3 节的路径展开代入 (2.1)，得到包含两个门控各自任意切换次数的联合年龄核：

\[
\mathsf P_t^{(2)}
=
\left(
\mathsf P_t^{(1,0)}
+\sum_{n_1\ge1}\mathsf P_t^{(1,n_1)}
\right)
\otimes
\left(
\mathsf P_t^{(2,0)}
+\sum_{n_2\ge1}\mathsf P_t^{(2,n_2)}
\right).
\tag{2.2}
\]

其中 \(\mathsf P_t^{(r,0)}\) 是第 r 个门控在观察时间前没有切换的年龄原子项；\(\mathsf P_t^{(r,n_r)}\) 是恰好切换 \(n_r\) 次的年龄密度项。式 (2.2) 因而对 \((n_1,n_2)\in\mathbb N_0^2\) 的全部切换次数组合求和。

## 3. 联合年龄结构前向方程

令

\[
p_{g_1,g_2}(x,a_1,a_2,t)
\]

表示粒子位置、两个门控状态及两个门控年龄的联合密度。层内部满足

\[
\boxed{
\begin{aligned}
\partial_t p_{g_1,g_2}
+\partial_{a_1}p_{g_1,g_2}
+\partial_{a_2}p_{g_1,g_2}
={}&D(x)\partial_x^2p_{g_1,g_2}\\
&-\left[
h_{1,g_1}(a_1)+h_{2,g_2}(a_2)
\right]p_{g_1,g_2}.
\end{aligned}
}
\tag{3.1}
\]

第一个年龄坐标的边界流为

\[
\boxed{
p_{g_1,g_2}(x,0,a_2,t)
=
\int_0^\infty
h_{1,\bar g_1}(a_1')
p_{\bar g_1,g_2}(x,a_1',a_2,t)\,da_1'.
}
\tag{3.2}
\]

第二个年龄坐标的边界流为

\[
\boxed{
p_{g_1,g_2}(x,a_1,0,t)
=
\int_0^\infty
h_{2,\bar g_2}(a_2')
p_{g_1,\bar g_2}(x,a_1,a_2',t)\,da_2'.
}
\tag{3.3}
\]

式 (3.2) 只重置第一个门控年龄；式 (3.3) 只重置第二个门控年龄。两个连续等待时间分布下的同时切换事件概率为零，因此年龄空间的两个坐标边界可以分别处理。

若两个门控分别控制两个空间界面，则在界面 r 上对门控状态 \(g_r\) 施加对应的反射/开放传输条件；其余门控年龄坐标作为参数保留。

## 4. 共同 Brownian 首次到达时间：关键耦合结构

设粒子在某一层内扩散，该层首次到达相邻界面的时间密度为 \(f(y,t)\)。门控过程与 Brownian 运动独立，但两个门控都在同一个 Brownian 首次到达时刻被观测。

因此，联合年龄状态的首次到达核为

\[
\boxed{
\begin{aligned}
&\mathsf K^{(2)}(y,s;z_1,z_2;dz_1',dz_2')\\
&\quad=
\int_0^\infty e^{-st}f(y,t)
\left[
\mathsf P_{1,t}(z_1,dz_1')
\otimes
\mathsf P_{2,t}(z_2,dz_2')
\right]dt.
\end{aligned}
}
\tag{4.1}
\]

这里的张量积位于同一个时间 \(t\) 内，随后才对 Brownian 首次到达时间进行积分。

因此一般有

\[
\boxed{
\mathsf K^{(2)}
\ne
\mathsf K^{(1)}\otimes\mathsf K^{(2)}_{\mathrm{single}},
}
\tag{4.2}
\]

其中右侧表示两个分别完成 Laplace 积分的单门控首次到达核的 Kronecker 乘积。右侧会引入两个独立积分时间，而真实扩散问题只有一个共同的首次到达时间。

### 4.1 指数 Markov 极限

若两个门控等待时间均为指数分布，单门控列生成矩阵为 \(Q_1,Q_2\)，则联合生成矩阵为 Kronecker 和

\[
\boxed{
Q_{12}=Q_1\otimes I_2+I_2\otimes Q_2.
}
\tag{4.3}
\]

联合状态传播为

\[
e^{Q_{12}t}=e^{Q_1t}\otimes e^{Q_2t}.
\]

因此共同首次到达核变为

\[
\boxed{
\mathsf K_{\mathrm{Markov}}^{(2)}(y,s)
=
\widehat f(y,sI_4-Q_{12}).
}
\tag{4.4}
\]

这与第一阶段两个独立 Markov 门控的四状态矩阵首次到达核严格一致。

## 5. 嵌入多界面更新方程

对于一般有限个独立半 Markov 门控，定义

\[
\mathbf g=(g_1,\ldots,g_N),\qquad
\mathbf a=(a_1,\ldots,a_N).
\]

联合年龄转移核为

\[
\boxed{
\mathsf P_t^{(N)}(\mathbf z,d\mathbf z')
=
\bigotimes_{r=1}^N
\mathsf P_{r,t}(z_r,dz_r').
}
\tag{5.1}
\]

联合后向生成元为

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
\tag{5.2}
\]

其中 \(\mathbf g^{(r)}\) 表示翻转第 r 个门控状态，\(\mathbf a^{(r\to0)}\) 表示仅将第 r 个年龄坐标设为零。

对于层 j 首次到达相邻界面 r 的 Brownian 密度 \(f_{j,r}(y,t)\)，定义

\[
\boxed{
\mathsf K_{j,r}^{(N)}(y,s)
=
\int_0^\infty e^{-st}
f_{j,r}(y,t)\,
\mathsf P_t^{(N)}\,dt.
}
\tag{5.3}
\]

在界面 r 发生首次到达时，所有门控年龄均保留到达时刻的数值。重启算子只检查第 r 个门控状态：

\[
(\mathcal B_{r,-}U)(\mathbf g,\mathbf a)
=
\begin{cases}
U_-(a_r-\epsilon;\mathbf g,\mathbf a),&g_r=C,\\
p_{r,-}U_-(a_r-\epsilon;\mathbf g,\mathbf a)
+p_{r,+}U_+(a_r+\epsilon;\mathbf g,\mathbf a),&g_r=O.
\end{cases}
\tag{5.4}
\]

从右侧到达时同理，关闭状态重启至右侧，开放状态采用相同的两侧混合权重。界面到达不会重置任何门控年龄。

因此，第一阶段的 \(2N\) 个重启源点仍然保留；每个标量矩阵块升级为作用于联合年龄函数空间的积分算子。相邻层首次到达结构仍产生相同的源点邻接关系，更新系统保持块三对角拓扑。

## 6. 数值验证

### 6.1 两个非指数 Weibull 门控

门控 1：

\[
(\tau_{1,C},\tau_{1,O})=(0.8,1.1),\qquad
(k_{1,C},k_{1,O})=(1.6,2.1).
\]

门控 2：

\[
(\tau_{2,C},\tau_{2,O})=(0.9,0.7),\qquad
(k_{2,C},k_{2,O})=(1.4,1.8).
\]

初始条件为

\[
(G_1,A_1)=(C,0.25),\qquad
(G_2,A_2)=(O,0.4),
\]

观察时间 \(T=3\)。联合状态顺序为 \((CC,CO,OC,OO)\)。

细网格步长为 \(1.25\times10^{-4}\)，每个单门控路径展开保留至 40 次切换。由两个边缘年龄核的张量积得到

\[
\boxed{
P(CC,CO,OC,OO)
=
(0.2392289990,\ 0.1812723400,\ 0.3296826333,\ 0.2498122830).
}
\]

联合总概率质量为

\[
0.9999962553.
\]

### 6.2 独立联合 Monte Carlo

使用 300,000 条独立双门控轨迹，随机种子 20261208，得到

\[
P_{\mathrm{MC}}(CC,CO,OC,OO)
=
(0.2389800000,\ 0.1811500000,\ 0.3290066667,\ 0.2508633333).
\]

四个状态的绝对 z-score 为

\[
(0.320,\ 0.174,\ 0.788,\ 1.328).
\]

四个联合概率均处于 1.33 个 Monte Carlo 标准误以内。

### 6.3 四状态指数 Markov 极限

取

\[
(\beta_1,\alpha_1)=(1.3,0.7),\qquad
(\beta_2,\alpha_2)=(0.8,1.1),
\]

其中 \(\beta_r\) 为 \(C\to O\) 速率，\(\alpha_r\) 为 \(O\to C\) 速率。比较年龄核张量积与精确四状态矩阵指数 \(e^{Q_{12}T}\)，在 \(T=2.5\)、细网格步长 \(1.25\times10^{-4}\) 下，

\[
\boxed{
\max_i
\left|
P_i^{\mathrm{age}}(T)-P_i^{\mathrm{CTMC}}(T)
\right|
=
2.43\times10^{-9}.
}
\]

### 6.4 共同首次到达核的非因子化检查

取

\[
s=0.9,\quad L=0.4,\quad D=0.7,\quad d=0.15.
\]

比较完整联合核 \(\widehat f(d,sI_4-Q_{12})\) 与两个分别 Laplace 变换后的单门控核的 Kronecker 乘积，得到

\[
\boxed{
\left\|
\mathsf K_{\mathrm{joint}}
-
\mathsf K_1\otimes\mathsf K_2
\right\|_F
=
0.1047075171.
}
\]

这项检验直接区分了独立门控年龄传播与共享 Brownian 首次到达时间带来的核耦合。

## 7. 数值实现与复现

- [双门控验证源码](../code/validate_two_gate_age_kernel.py)
- [双门控原生结果 JSON](../data/two_gate_age_kernel_validation.json)
- [运行环境与 provenance](../provenance/two_gate_age_kernel_provenance.md)

复现命令：

~~~bash
python code/validate_two_gate_age_kernel.py
~~~

源码复用单界面年龄核程序中的 Weibull 更新卷积和 Brownian 首次到达变换。

## 8. 本阶段结论与下一项任务

已完成两个独立半 Markov 门控的：

1. 联合年龄生成元；
2. 张量积年龄转移核；
3. 联合年龄结构前向方程；
4. 共享 Brownian 首次到达时间的精确更新核；
5. 指数极限下的四状态 Kronecker 和生成矩阵；
6. 非指数 Weibull 联合概率与独立 Monte Carlo 验证。

一般有限 \(N\) 的年龄扩展算子值块三对角更新系统及固定偏移唯一性已经建立，见[一般有限 N 更新专题](general-n-semimarkov-age-renewal.md)。零偏移 resolvent 的正则核心 \(O(\epsilon)\) 误差定理和全观测空间强收敛也已建立，见[零偏移 resolvent 专题](general-n-semimarkov-resolvent-limit.md)。下一项是具体 Weibull/Erlang 门控族的正则核心稠密性与图域估计。
