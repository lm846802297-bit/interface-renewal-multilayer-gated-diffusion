# 三层两门控的精确矩阵值更新方程

**状态：** 一般有限 \(N\) 的精确矩阵值更新方程、块三对角结构、行因子化和固定频域 \(O_K(\epsilon)\) 后向 resolvent 收敛定理已建立；N=2、N=3 的代数与独立有限体积验证已归档。  
**日期：** 2026-12-07  
**对应立项：** [多层随机门控界面扩散](multilayer-stochastic-gated-interfaces.md)

## 1. 模型、状态顺序与生成矩阵

三层区间为

\[
I_1=(a_0,a_1),\qquad I_2=(a_1,a_2),\qquad I_3=(a_2,a_3),
\]

长度 \(L_j=a_j-a_{j-1}\)，扩散系数 \(D_j>0\)。外边界 \(a_0,a_3\) 反射，两个内界面分别由门控 1、2 控制。

门控状态顺序固定为

\[
(CC,CO,OC,OO),
\]

第一个字符对应界面 1，第二个字符对应界面 2。门控生成矩阵采用列概率约定：

\[
Q=Q_1\otimes I_2+I_2\otimes Q_2,
\qquad
Q_r=
\begin{pmatrix}
-\beta_r&\alpha_r\\
\beta_r&-\alpha_r
\end{pmatrix}.
\]

显式地，

\[
Q=
\begin{pmatrix}
-(\beta_1+\beta_2)&\alpha_2&\alpha_1&0\\
\beta_2&-(\beta_1+\alpha_2)&0&\alpha_1\\
\beta_1&0&-(\alpha_1+\beta_2)&\alpha_2\\
0&\beta_1&\beta_2&-(\alpha_1+\alpha_2)
\end{pmatrix}.
\]

因此 \(\mathbf 1^TQ=0\)，且

\[
\Pi(t)=e^{Qt}.
\]

门控投影为

\[
P_1^C=\operatorname{diag}(1,1,0,0),\quad
P_1^O=I_4-P_1^C,
\]

\[
P_2^C=\operatorname{diag}(1,0,1,0),\quad
P_2^O=I_4-P_2^C.
\]

注意 \(P_r^{C/O}\) 一般不与 \(Q\) 交换；以下矩阵乘法次序是更新构造的一部分。

## 2. 单层 killed propagator 与首次离开核

在每一层内，暂时把所有内界面都视为完全吸收边界。外边界仍反射。记 \(p_j(x,t\mid y)\) 为相应 killed Brownian propagator，\(f_{j,r}(y,t)\) 为从第 j 层内部点 y 首次到达内界面 \(a_r\) 的时间密度。

令

\[
M(s)=sI_4-Q,\qquad K_j(s)=\sqrt{M(s)/D_j},\qquad \Re s>0.
\]

矩阵函数均由主支解析函数演算定义。由于 \(M(s)\) 的谱为

\[
s,\quad s+\lambda_1,\quad s+\lambda_2,\quad
s+\lambda_1+\lambda_2,
\qquad \lambda_r=\alpha_r+\beta_r,
\]

这些矩阵函数在 \(\Re s>0\) 良好定义。记 \(x_< =\min(x,y)\)、\(x_>=\max(x,y)\)。

### 2.1 三层 Dirichlet Green 矩阵

\[
\mathsf G_1(x,y;s)=
\frac{
\cosh(K_1(x_<-a_0))\sinh(K_1(a_1-x_>))
}{
D_1K_1\cosh(K_1L_1)
},
\qquad x,y\in I_1.
\]

\[
\mathsf G_2(x,y;s)=
\frac{
\sinh(K_2(x_<-a_1))\sinh(K_2(a_2-x_>))
}{
D_2K_2\sinh(K_2L_2)
},
\qquad x,y\in I_2.
\]

\[
\mathsf G_3(x,y;s)=
\frac{
\sinh(K_3(x_<-a_2))\cosh(K_3(a_3-x_>))
}{
D_3K_3\cosh(K_3L_3)
},
\qquad x,y\in I_3.
\]

这里每个分式中的矩阵函数均为同一个矩阵 \(M(s)\) 的解析函数，彼此可交换；分母表示相应矩阵函数的逆。

### 2.2 首次到达内界面的矩阵变换

\[
\mathsf F_{1,1}(y;s)=
\frac{\cosh(K_1(y-a_0))}{\cosh(K_1L_1)},
\qquad y\in I_1.
\]

\[
\mathsf F_{2,1}(y;s)=
\frac{\sinh(K_2(a_2-y))}{\sinh(K_2L_2)},
\qquad y\in I_2,
\]

\[
\mathsf F_{2,2}(y;s)=
\frac{\sinh(K_2(y-a_1))}{\sinh(K_2L_2)},
\qquad y\in I_2.
\]

\[
\mathsf F_{3,2}(y;s)=
\frac{\cosh(K_3(a_3-y))}{\cosh(K_3L_3)},
\qquad y\in I_3.
\]

例如，\(\mathsf F_{2,1}\) 的时域定义为

\[
\mathsf F_{2,1}(y;s)
=\int_0^\infty e^{-st}f_{2,1}(y,t)e^{Qt}\,dt
=\int_0^\infty f_{2,1}(y,t)e^{-M(s)t}\,dt.
\]

因此它正是标量首次到达时间变换在矩阵 \(M(s)\) 上的函数演算。其余 \(\mathsf F_{j,r}\) 同理。

## 3. 开放界面的异质扩散重启权重

在界面 \(a_r\)，左、右扩散系数为 \(D_r,D_{r+1}\)。定义

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

门控关闭时，粒子从到达前所在的一侧重启；门控开放时，按 \(p_{r,-},p_{r,+}\) 分别从左右两侧重启。

该权重可由单个完全开放界面的 Green 函数小偏移展开确定。设界面位于 0，左、右扩散系数为 \(D_-,D_+\)，\(k_\pm=\sqrt{s/D_\pm}\)。从 \(\pm\epsilon\) 重启时，半轴 Dirichlet Green 函数满足

\[
G_\pm(x,\epsilon;s)
=\frac{\epsilon}{D_\pm}e^{-k_\pm|x|}
+O(\epsilon^2).
\]

若开放后左右重启概率为 \(p_-,p_+\)，则更新分母为

\[
1-p_-e^{-k_-\epsilon}-p_+e^{-k_+\epsilon}
=\epsilon\sqrt{s}
\left(\frac{p_-}{\sqrt{D_-}}+
\frac{p_+}{\sqrt{D_+}}\right)+O(\epsilon^2).
\]

令 \(\epsilon\to0\) 后，界面两侧的密度迹相等要求

\[
\frac{p_-}{D_-}=\frac{p_+}{D_+}.
\]

结合 \(p_-+p_+=1\)，得到上面的权重。代入两侧导数展开还得到通量连续：

\[
D_-\partial_x\rho(0^-)
=D_+\partial_x\rho(0^+).
\]

所以当 \(D_-=D_+\) 时恢复等概率重启；异质介质下采用扩散系数加权重启。

## 4. 有限偏移的矩阵值更新方程

固定 \(0<\epsilon<\frac12\min(L_1,L_2,L_3)\)。每次粒子到达内界面后，将其从界面偏移 \(\epsilon\) 重启，避免立即再次吸收。这是 Bressloff 单界面 renewal construction 的多界面版本。

记

\[
\mathsf R^{(\epsilon)}(x,s\mid y)
\]

为完整过程的 Laplace resolvent 矩阵：第 \(\sigma_0\) 列对应初始门控构型 \(\sigma_0\)，第 \(\sigma\) 行对应当前门控构型 \(\sigma\)。

定义四个重启源点及其完整传播矩阵：

\[
z_{1,-}=a_1-\epsilon,\quad
z_{1,+}=a_1+\epsilon,\quad
z_{2,-}=a_2-\epsilon,\quad
z_{2,+}=a_2+\epsilon,
\]

\[
\mathsf U_{r,\pm}(x,s)
=\mathsf R^{(\epsilon)}(x,s\mid z_{r,\pm}).
\]

对每个界面定义开放后平均重启传播矩阵

\[
\overline{\mathsf U}_r
=p_{r,-}\mathsf U_{r,-}
+p_{r,+}\mathsf U_{r,+}.
\]

如果粒子从界面左侧到达，关闭状态下只能回到左侧；如果从右侧到达，关闭状态下只能回到右侧。因此定义

\[
\mathsf B_{r,-}
=\mathsf U_{r,-}P_r^C
+\overline{\mathsf U}_rP_r^O,
\]

\[
\mathsf B_{r,+}
=\mathsf U_{r,+}P_r^C
+\overline{\mathsf U}_rP_r^O.
\]

注意投影矩阵必须右乘：它筛选的是**到达界面瞬间**的门控构型。随后再乘首次到达变换 \(\mathsf F\)，以便先从初始门控状态传播到到达状态，再根据到达状态决定重启位置。

### 4.1 四个重启源点的闭合方程

\[
\boxed{
\begin{aligned}
\mathsf U_{1,-}
&=\mathsf G_1(\cdot,z_{1,-};s)
+\mathsf B_{1,-}\mathsf F_{1,1}(z_{1,-};s),\\[2mm]
\mathsf U_{1,+}
&=\mathsf G_2(\cdot,z_{1,+};s)
+\mathsf B_{1,+}\mathsf F_{2,1}(z_{1,+};s)
+\mathsf B_{2,-}\mathsf F_{2,2}(z_{1,+};s),\\[2mm]
\mathsf U_{2,-}
&=\mathsf G_2(\cdot,z_{2,-};s)
+\mathsf B_{1,+}\mathsf F_{2,1}(z_{2,-};s)
+\mathsf B_{2,-}\mathsf F_{2,2}(z_{2,-};s),\\[2mm]
\mathsf U_{2,+}
&=\mathsf G_3(\cdot,z_{2,+};s)
+\mathsf B_{2,+}\mathsf F_{3,2}(z_{2,+};s).
\end{aligned}
}
\]

这是四个 \(4\times4\) 矩阵函数构成的闭合线性更新系统。所有 \(\mathsf B\) 都由 \(\mathsf U\) 线性给出，所以对每个空间点 x，可将其向量化为一个 \(64\times64\) 线性系统。

### 4.2 任意初始位置的完整传播子

若 \(y\in I_j\)，记 \(\eta(j,r)=-\) 表示从界面左侧到达，\(\eta(j,r)=+\) 表示从界面右侧到达。则

\[
\boxed{
\mathsf R^{(\epsilon)}(x,s\mid y)
=
\mathbf 1_{x\in I_j}\mathsf G_j(x,y;s)
+
\sum_{r\in\partial I_j}
\mathsf B_{r,\eta(j,r)}(x,s)
\mathsf F_{j,r}(y;s).
}
\]

这里

\[
\partial I_1=\{1\},\quad
\partial I_2=\{1,2\},\quad
\partial I_3=\{2\}.
\]

第一项是从 y 出发、尚未碰到任何内界面的路径；积分项按首次到达的界面、到达时的门控状态和重启侧对其余路径分类。因而上述关系是有限偏移过程的精确 renewal identity。

### 4.3 显式 \(64\times64\) 块矩阵

将四个源点编号为

\[
i=1:(1,-),\quad i=2:(1,+),\quad
i=3:(2,-),\quad i=4:(2,+),
\]

并令 \(\iota(r,-),\iota(r,+)\) 表示相应源点编号。四个源点的首次到达界面集合为

\[
\mathcal N_1=\{(1,-)\},\quad
\mathcal N_2=\{(1,+),(2,-)\},
\]

\[
\mathcal N_3=\{(1,+),(2,-)\},\quad
\mathcal N_4=\{(2,+)\}.
\]

对第 i 个源点 \(z_i\)，若其首次到达界面 r 时从侧 s 到达，记对应矩阵为 \(\mathsf F_{i,r}=\mathsf F_{j_i,r}(z_i;s)\)。定义右乘系数

\[
R_{i,r,s,-}
=(\mathbf 1_{s=-}P_r^C+p_{r,-}P_r^O)\mathsf F_{i,r},
\]

\[
R_{i,r,s,+}
=(\mathbf 1_{s=+}P_r^C+p_{r,+}P_r^O)\mathsf F_{i,r}.
\]

于是四个源点方程统一写为

\[
\mathsf U_i=\mathsf G_i+
\sum_{(r,s)\in\mathcal N_i}
\left(\mathsf U_{r,-}R_{i,r,s,-}
+\mathsf U_{r,+}R_{i,r,s,+}\right).
\]

使用列优先向量化恒等式

\[
\operatorname{vec}(UR)=(R^T\otimes I_4)\operatorname{vec}(U),
\]

得到

\[
\sum_{k=1}^4\mathbb A_{ik}\operatorname{vec}(\mathsf U_k)
=\operatorname{vec}(\mathsf G_i),
\]

其中

\[
\boxed{
\mathbb A_{ik}
=\delta_{ik}I_{16}
-\sum_{(r,s)\in\mathcal N_i}
\left[
\delta_{k,\iota(r,-)}R_{i,r,s,-}^T
+\delta_{k,\iota(r,+)}R_{i,r,s,+}^T
\right]\otimes I_4.
}
\]

因此 \(\mathbb A\) 是一个 \(4\times4\) 的 \(16\times16\) 分块矩阵，总维数为 \(64\times64\)。它只依赖于 \((s,\epsilon)\) 和模型参数，不依赖观测位置 x；对固定 \((s,\epsilon)\)，可只做一次 LU 分解，再对所有空间点重复求解不同右端项。这正是数值程序采用的实现方式。

## 5. 唯一性与矩阵谱结构

对 \(\Re s>0\)，每个重启源点都位于某层内部；从该点到该层至少一个内界面的首次离开时间 \(T\) 严格为正且几乎处处有限。因此对 \(\Re s>0\)，

\[
\left|\mathbb E[e^{-sT}]\right|
\leq \mathbb E[e^{-(\Re s)T}]<1.
\]

门控转移矩阵列随机，界面重启规则的概率和为 1。故由重启源点组成的嵌入 Markov-renewal 核在 Laplace 域严格次随机；有限状态系统的谱半径小于 1。其 Neumann 级数收敛，有限偏移更新方程存在唯一解。

此外，令

\[
\lambda_r=\alpha_r+\beta_r,
\quad
E_r^{(0)}=\frac1{\lambda_r}
\begin{pmatrix}
\alpha_r&\alpha_r\\
\beta_r&\beta_r
\end{pmatrix},
\quad
E_r^{(1)}=I_2-E_r^{(0)}.
\]

则 \(Q_r=-\lambda_r E_r^{(1)}\)。对任意解析函数 h，

\[
h(M(s))=
\sum_{b_1,b_2\in\{0,1\}}
h(s+b_1\lambda_1+b_2\lambda_2)
\left(E_1^{(b_1)}\otimes E_2^{(b_2)}\right).
\]

因此每个矩阵 Green 函数和首次到达核都可由四个标量谱移位精确构造。

## 6. 零偏移极限与目标 Kolmogorov 方程

目标极限方程为

\[
\partial_t\boldsymbol\rho_j
=D_j\partial_x^2\boldsymbol\rho_j+Q\boldsymbol\rho_j,
\qquad x\in I_j.
\]

外边界反射：

\[
J_1(a_0,t)=0,\qquad J_3(a_3,t)=0,
\qquad J_j=-D_j\partial_x\boldsymbol\rho_j.
\]

在每个内部界面 \(a_r\)，目标条件为

\[
P_r^C J_r(a_r^-,t)=0,\qquad
P_r^C J_{r+1}(a_r^+,t)=0,
\]

\[
P_r^O\big[
\boldsymbol\rho_r(a_r^-,t)
-\boldsymbol\rho_{r+1}(a_r^+,t)
\big]=0,
\]

\[
P_r^O\big[
J_r(a_r^-,t)-J_{r+1}(a_r^+,t)
\big]=0.
\]

即闭合构型在界面两侧分别反射；开放构型满足密度连续和通量连续。

### 6.1 后向 resolvent 的非局部边界条件展开

有限偏移过程的后向 resolvent \(u_\sigma(x;s)\) 在每层内部满足

\[
D_j u_\sigma''+(Q^Tu)_\sigma-su_\sigma=-g_\sigma.
\]

在界面 \(a_r\)，对门控状态 \(\sigma\)：

- 若 \(\sigma_r=C\)，从左侧到达时 \(u_\sigma(a_r^-)=u_\sigma(a_r-\epsilon)\)；从右侧到达时 \(u_\sigma(a_r^+)=u_\sigma(a_r+\epsilon)\)。
- 若 \(\sigma_r=O\)，两侧边界值相等，且
  \[
  u_\sigma(a_r^-)=u_\sigma(a_r^+)
  =p_{r,-}u_\sigma(a_r-\epsilon)
  +p_{r,+}u_\sigma(a_r+\epsilon).
  \]

假设各层内的后向解在界面单侧具有足够的正则性，展开

\[
u_\sigma(a_r-\epsilon)
=u_{\sigma,-}-\epsilon u'_{\sigma,-}
+\frac{\epsilon^2}{2}u''_{\sigma,-}+O(\epsilon^3),
\]

\[
u_\sigma(a_r+\epsilon)
=u_{\sigma,+}+\epsilon u'_{\sigma,+}
+\frac{\epsilon^2}{2}u''_{\sigma,+}+O(\epsilon^3).
\]

关闭状态直接给出

\[
u'_{\sigma,-}(a_r)=0,\qquad
u'_{\sigma,+}(a_r)=0
\]

的极限条件。开放状态的两侧边界值先给出

\[
u_{\sigma,-}=u_{\sigma,+},
\]

再代入重启平均式，得到

\[
p_{r,-}u'_{\sigma,-}
=p_{r,+}u'_{\sigma,+}.
\]

利用 \(p_{r,-}/p_{r,+}=D_r/D_{r+1}\)，得到后向通量匹配

\[
D_r u'_{\sigma,-}=D_{r+1}u'_{\sigma,+}.
\]

这些正是目标前向条件的伴随边界条件。\(Q^T\) 是层内有界零阶耦合项，不改变上述局部空间 Taylor 系数。

上述局部展开确定了每个界面的目标伴随条件。所有界面同时施加时的全局一致估计由第 10.3 节的一般有限 \(N\) 边界系数矩阵证明给出：先对每个界面的边界行作可逆变换，再利用极限边界矩阵的唯一性控制其逆。

### 6.2 目标后向 resolvent 的唯一性

每个两态门控链的平稳分布为

\[
\pi_r=
\begin{pmatrix}
\alpha_r/\lambda_r\\
\beta_r/\lambda_r
\end{pmatrix},
\qquad \lambda_r=\alpha_r+\beta_r,
\]

联合平稳分布为 \(\pi=\pi_1\otimes\pi_2\)。由于两个门控链均满足 detailed balance，\(Q^T\) 在加权内积

\[
\langle u,v\rangle_\pi
=\sum_{\sigma\in\mathcal S}\pi_\sigma
\sum_{j=1}^3\int_{I_j}
\overline{u_\sigma(x)}v_\sigma(x)\,dx
\]

下是非正的。其 Dirichlet form 为

\[
-\Re\langle u,Q^Tu\rangle_\pi
=\frac12\sum_{\sigma,\tau}
\pi_\sigma(Q^T)_{\sigma\tau}
\sum_j\int_{I_j}|u_\tau-u_\sigma|^2\,dx
\ge0.
\]

对空间扩散项分部积分。外边界 Neumann 项消失；在内界面，关闭状态因两侧导数分别为零而无边界项，开放状态因

\[
u_\sigma(a_r^-)=u_\sigma(a_r^+),\qquad
D_r u'_\sigma(a_r^-)=D_{r+1}u'_\sigma(a_r^+)
\]

而左右边界项抵消。因此

\[
\Re\langle u,A_0u\rangle_\pi
=
-\sum_{j,\sigma}\pi_\sigma D_j
\int_{I_j}|u_\sigma'|^2dx
+\Re\langle u,Q^Tu\rangle_\pi
\le0.
\]

若 \((s-A_0)u=0\) 且 \(\Re s>0\)，则

\[
(\Re s)\|u\|_\pi^2
\le \Re\langle u,A_0u\rangle_\pi\le0,
\]

从而 \(u=0\)。因此目标后向 resolvent 在 \(\Re s>0\) 唯一。

这一唯一性结果保证第 6.3 节和第 10.3 节的极限边界系数矩阵可逆；紧集上一致的逆矩阵界由有限维连续性直接得到。

### 6.3 固定 Laplace 参数下的 resolvent 收敛定理

前两节给出了目标后向界面条件及其唯一性。现在可把 \(\epsilon\to0\) 收敛归约为一个有限维边界系数矩阵的收敛问题。

**有限偏移后向边值问题。** 对每个门控构型 \(\sigma\)，在层 \(I_j\) 内求解

\[
D_j u_{\epsilon,\sigma}''
+(Q^Tu_\epsilon)_\sigma-su_{\epsilon,\sigma}
=-g_\sigma.
\]

外边界为 Neumann 条件。对内界面 \(a_r\)：

- 若 \(\sigma_r=C\)，
  \[
  u_{\epsilon,\sigma}(a_r^-)
  =u_{\epsilon,\sigma}(a_r-\epsilon),\qquad
  u_{\epsilon,\sigma}(a_r^+)
  =u_{\epsilon,\sigma}(a_r+\epsilon).
  \]
- 若 \(\sigma_r=O\)，
  \[
  u_{\epsilon,\sigma}(a_r^-)
  =u_{\epsilon,\sigma}(a_r^+)
  =p_{r,-}u_{\epsilon,\sigma}(a_r-\epsilon)
  +p_{r,+}u_{\epsilon,\sigma}(a_r+\epsilon).
  \]

这是有限偏移重启过程的后向 resolvent 条件。具体地，在首次到达界面时应用强 Markov 性质：若门控状态为 \(\sigma\)，则后续折现期望等于按该状态对应的重启位置分布对 \(u_{\epsilon,\sigma}\) 求平均；重启瞬间不经过时间，因此门控状态在该瞬间保持不变。对首次到达事件作分解，得到第 4 节的前向矩阵 renewal equation；两者互为伴随表示。

**定理（两内界面有限偏移 resolvent 收敛）。** 假设 \(D_j>0\)、\(\alpha_r,\beta_r>0\)，各层长度严格为正，且开放界面采用

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

令 \(u_\epsilon\) 为上述有限偏移后向 resolvent 解，\(u_0\) 为满足第 6 节目标局部界面条件的后向 resolvent 解。对每个紧集

\[
K\Subset\{s\in\mathbb C:\Re s>0\},
\]

以及逐层 \(C^1\) 的源项 g，存在常数 \(C_K\) 和 \(\epsilon_K>0\)，使得

\[
\boxed{
\max_{j=1,2,3}
\|u_{\epsilon,j}-u_{0,j}\|_{C^1(\overline I_j)}
\le C_K\epsilon\|g\|_{C^1},
\qquad 0<\epsilon<\epsilon_K.
}
\]

**证明。**

1. 每层的方程是四维常系数二阶线性 ODE。固定 \(s\) 后，每层有 8 个齐次解系数，三层共 24 个未知系数。
2. 外边界提供 8 个条件；两个内界面各有 8 个门控状态条件。因此有限偏移问题可写为一个 \(24\times24\) 的边界系数系统
   \[
   C_\epsilon(s)c_\epsilon=b_\epsilon(g).
   \]
3. 对关闭状态的非局部边界条件作 Taylor 展开并除以 \(\epsilon\)，得到
   \[
   u'_{\epsilon,\sigma}(a_r^\pm)=O(\epsilon).
   \]
   对开放状态，先把两条边界方程
   \(u_-=p_-u(a_r-\epsilon)+p_+u(a_r+\epsilon)\) 和
   \(u_+=p_-u(a_r-\epsilon)+p_+u(a_r+\epsilon)\)
   线性组合为连续性行 \(u_--u_+=0\)，以及平均行减去 \(p_+\) 倍连续性行。后一行恰为
   \[
   p_-[u_--u(a_r-\epsilon)]
   +p_+[u_+-u(a_r+\epsilon)]=0.
   \]
   将平均行除以 \(\epsilon\) 并作 Taylor 展开，得到
   \[
   p_{r,-}u'_{\epsilon,\sigma}(a_r^-)
   -p_{r,+}u'_{\epsilon,\sigma}(a_r^+)
   =O(\epsilon).
   \]
   因为 \(p_{r,-}/p_{r,+}=D_r/D_{r+1}\)，极限条件正是
   \[
   D_r u'_{\sigma}(a_r^-)
   =D_{r+1}u'_{\sigma}(a_r^+).
   \]
4. 各层基本解在固定 \(K\) 上对 \(s\) 一致解析；上述 Taylor 展开给出
   \[
   C_\epsilon(s)=C_0(s)+O_K(\epsilon),\qquad
   b_\epsilon(g)=b_0(g)+O_K(\epsilon)\|g\|_{C^1}.
   \]
5. 第 6.2 节的耗散恒等式证明 \(C_0(s)\) 对 \(\Re s>0\) 可逆。由紧性和连续性，\(C_\epsilon(s)^{-1}\) 在充分小的 \(\epsilon\) 下对 \(s\in K\) 一致有界。因此
   \[
   c_\epsilon-c_0=O_K(\epsilon)\|g\|_{C^1}.
   \]
   代回各层基本解表示，即得到所述逐层 \(C^1\) 误差估计。证毕。

**推论。** 有限偏移后向 resolvent 在每个 \(\Re s>0\) 的紧集上一致收敛到目标 switching-diffusion resolvent；其前向伴随 resolvent 对逐层光滑初始密度弱收敛。前向极限方程正是第 6 节所列的三层 Kolmogorov 方程及开放/闭合界面条件。

## 7. 概率守恒与非负性

有限偏移更新过程每次界面到达后恰好重启一次；关闭状态回到原侧，开放状态按 \(p_{r,-}+p_{r,+}=1\) 选择一侧。因此它是保守的 Markov-renewal 过程，且其核非负。

目标 PDE 的守恒也可直接检查。对所有层和门控状态求和积分，利用

\[
\mathbf 1^TQ=0,
\]

外边界无通量，以及每个界面开放状态通量连续、关闭状态两侧通量分别为零，得到

\[
\frac{d}{dt}
\sum_{j=1}^3\int_{I_j}
\mathbf 1^T\boldsymbol\rho_j(x,t)\,dx=0.
\]

非负性由有限偏移 Markov-renewal 构造给出；极限过程的非负性应由 resolvent/半群收敛继承。

## 8. 已完成的数值代数检查

脚本：code/validate_two_gate_renewal.py  
原生输出：data/two_gate_renewal_validation.json  
Provenance：provenance/two_gate_renewal_validation_provenance.json

基准参数：

\[
(a_0,a_1,a_2,a_3)=(0,0.4,0.7,1),
\]

\[
(D_1,D_2,D_3)=(0.7,1.2,0.5),
\]

\[
(\alpha_1,\beta_1)=(1.3,0.8),\qquad
(\alpha_2,\beta_2)=(0.6,1.1),\qquad s=0.7.
\]

有限偏移取 \(\epsilon=0.04,0.02,0.01\)。每层按源点和初始点处分段后使用 36 点 Gauss–Legendre 积分。

| \(\epsilon\) | 质量守恒最大残差 | 最小 resolvent 矩阵元 |
|---:|---:|---:|
| 0.04 | \(6.44\times10^{-15}\) | \(6.19\times10^{-5}\) |
| 0.02 | \(4.86\times10^{-14}\) | \(5.94\times10^{-5}\) |
| 0.01 | \(5.37\times10^{-14}\) | \(5.82\times10^{-5}\) |

对四种初始门控状态，积分后的总质量均为

\[
\frac1s=1.4285714285714286
\]

至表中残差精度。生成矩阵列和、四个张量谱投影之和及谱重构也通过数值检查。

这些结果验证了有限偏移矩阵更新系统的代数实现、非负性和总质量守恒。它们不构成 \(\epsilon\to0\) 收敛证明，也不替代与独立 PDE 离散解的交叉验证。

## 9. 第一阶段定理与验收状态

第一阶段的数学核心已经完成：

1. 有限偏移 Markov-renewal 过程的精确矩阵值更新方程；
2. 任意固定有限 \(N\) 的 \(2N\) 个重启源点方程及块三对角结构；
3. 从 \(2Nm^2\) 维完整向量化系统到 \(2Nm\) 维多右端系统的精确行因子化；
4. 独立门控生成矩阵的 \(2^N\) 项张量谱分解；
5. 任意固定有限 \(N\) 的后向 resolvent 一致 \(O_K(\epsilon)\) 收敛定理；
6. N=2、N=3 的概率守恒、正性、完整/约简系统对照和独立有限体积验证。

一般有限 \(N\) 的收敛定理及完整证明见第 10.3 节。第一阶段剩余事项属于 PR 审查、文档归档和合并流程，不再列为待证明的数学命题。

## 10. 任意有限个独立 Markov 门控界面的推广

前述构造不依赖 \(N=2\) 的特殊性质。令

\[
I_j=(a_{j-1},a_j),\quad j=1,\ldots,N+1,
\]

内部界面为 \(a_1,\ldots,a_N\)，每个界面有独立两态 Markov 门控。门控状态空间为 \(\mathcal S=\{C,O\}^N\)，维数 \(m=2^N\)，生成矩阵为

\[
Q_N=\sum_{r=1}^N
I_2^{\otimes(r-1)}\otimes Q_r\otimes
I_2^{\otimes(N-r)}.
\]

令 \(P_r^C,P_r^O\) 为第 r 个门控状态的对角投影，\(M_N(s)=sI_m-Q_N\)。矩阵 Green 函数和首次到达核仍由对应标量层内核在 \(M_N(s)\) 上的解析函数演算得到。

对每个界面定义两个重启源点

\[
z_{r,-}=a_r-\epsilon,\qquad z_{r,+}=a_r+\epsilon,
\]

及其传播矩阵

\[
U_{r,\pm}(x,s)=R^{(\epsilon)}(x,s\mid z_{r,\pm}).
\]

开放重启平均和两侧重启算子仍为

\[
\bar U_r=p_{r,-}U_{r,-}+p_{r,+}U_{r,+},
\]

\[
B_{r,-}=U_{r,-}P_r^C+\bar U_rP_r^O,\qquad
B_{r,+}=U_{r,+}P_r^C+\bar U_rP_r^O.
\]

记 \(F_{j,r}(y;s)\) 为从层 j 内部点 y 首次到达相邻界面 \(a_r\) 的矩阵变换。则 \(2N\) 个源点满足

\[
\boxed{
\begin{aligned}
U_{r,-}
={}&G_r(\cdot,z_{r,-};s)
+\mathbf 1_{r>1}B_{r-1,+}F_{r,r-1}(z_{r,-};s)\\
&+B_{r,-}F_{r,r}(z_{r,-};s),\\[1mm]
U_{r,+}
={}&G_{r+1}(\cdot,z_{r,+};s)
+B_{r,+}F_{r+1,r}(z_{r,+};s)\\
&+\mathbf 1_{r<N}B_{r+1,-}F_{r+1,r+1}(z_{r,+};s).
\end{aligned}
}
\]

其中 \(r=1,\ldots,N\)，不存在的外边界项按零处理。按界面 r 将 \((U_{r,-},U_{r,+})\) 成对排列后，更新矩阵是块三对角结构：第 r 组只与第 \(r-1,r,r+1\) 组耦合。

### 10.1 行因子化：从全向量化系统到多右端系统

每个 \(U_{r,\pm}\) 是 \(m\times m\) 矩阵，完整向量化系统的维数为 \(2Nm^2\)。但更新方程中的未知矩阵始终通过右乘核矩阵出现：

\[
U_i=G_i+\sum_k U_kR_{ik}.
\]

因此不同的当前门控状态对应的矩阵行彼此独立。固定当前状态 \(\ell\)，令

\[
u_i^{(\ell)}=(e_\ell^TU_i)^T\in\mathbb C^m.
\]

令 \(R_{ik}\) 表示源点方程中 \(U_k\) 右乘的系数矩阵，并定义

\[
(\mathbb H_N)_{ik}
=\delta_{ik}I_m-R_{ik}^T,\qquad
g_i^{(\ell)}=(e_\ell^TG_i)^T.
\]

则所有源点的行向量满足同一个 \(2Nm\times2Nm\) 线性系统

\[
\mathbb H_N(s,\epsilon)\,
\begin{pmatrix}
u_1^{(\ell)}\\ \vdots\\ u_{2N}^{(\ell)}
\end{pmatrix}
=
\begin{pmatrix}
g_1^{(\ell)}\\ \vdots\\ g_{2N}^{(\ell)}
\end{pmatrix}.
\]

矩阵 \(\mathbb H_N\) 与 \(\ell\) 无关。因此只需分解一次 \(2N2^N\) 阶矩阵，再对 \(m=2^N\) 个当前门控状态使用多右端求解。完整 \(2Nm^2\) 维向量化矩阵在固定置换下分解为 m 个相同的 \(\mathbb H_N\) 系统。

对 \(N=2\)，完整表示是 \(64\times64\)，而其实际独立核心是一个 \(16\times16\) 系统、四个右端。这一结构可用于后续求解器优化；当前数值验证脚本采用完整向量化形式。

### 10.2 一般 N 的张量谱分解

令

\[
\lambda_r=\alpha_r+\beta_r,\quad
E_r^{(0)}=\frac1{\lambda_r}
\begin{pmatrix}
\alpha_r&\alpha_r\\
\beta_r&\beta_r
\end{pmatrix},
\quad E_r^{(1)}=I_2-E_r^{(0)}.
\]

对任意解析函数 h，

\[
\boxed{
h(M_N(s))
=\sum_{\boldsymbol b\in\{0,1\}^N}
h\left(s+\sum_{r=1}^N b_r\lambda_r\right)
\bigotimes_{r=1}^N E_r^{(b_r)}.
}
\]

因此门控矩阵函数精确化为 \(2^N\) 个标量谱移位。该分解与上述按界面排列的块三对角更新结构可以同时使用。

### 10.3 一般有限 N 的 resolvent 极限定理

令 \(m=2^N\)，并固定外边界为反射边界。对每层源项 \(g_j\in C^1(\overline I_j;\mathbb C^m)\)，考虑有限偏移后向 resolvent

\[
D_j u_{\epsilon,j}''+(Q_N^T-sI_m)u_{\epsilon,j}=-g_j,
\qquad j=1,\ldots,N+1.
\]

在外边界施加

\[
u_{\epsilon,1}'(a_0)=0,\qquad
u_{\epsilon,N+1}'(a_{N+1})=0.
\]

在界面 \(a_r\)，对门控状态 \(\sigma\) 施加第 6.3 节的有限偏移重启条件：若 \(\sigma_r=C\)，左右两侧分别重启回原侧；若 \(\sigma_r=O\)，两侧边界值均等于按 \(p_{r,-},p_{r,+}\) 加权的两侧偏移值。取

\[
0<\epsilon<\frac12\min_{1\le j\le N+1}(a_j-a_{j-1}).
\]

目标极限 \(u_0\) 满足层内同一后向方程，以及每个界面的局部条件

\[
u_{0,C_r}'(a_r^-)=u_{0,C_r}'(a_r^+)=0,
\]

\[
u_{0,O_r}(a_r^-)=u_{0,O_r}(a_r^+),
\qquad
D_r u_{0,O_r}'(a_r^-)
=D_{r+1}u_{0,O_r}'(a_r^+).
\]

**定理（一般有限 \(N\) 的后向 resolvent 收敛）。** 假设 \(D_j>0\)、\(\alpha_r,\beta_r>0\)、所有层宽严格为正，并取

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

对任意紧集

\[
K\Subset\{s\in\mathbb C:\Re s>0\},
\]

存在 \(C_{K,N}<\infty\) 和 \(\epsilon_{K,N}>0\)，使得对所有 \(s\in K\) 及 \(0<\epsilon<\epsilon_{K,N}\)，

\[
\boxed{
\max_{1\le j\le N+1}
\|u_{\epsilon,j}(\cdot;s)-u_{0,j}(\cdot;s)\|_{C^1(\overline I_j)}
\le
C_{K,N}\epsilon
\max_j\|g_j\|_{C^1(\overline I_j)}.
}
\]

常数允许依赖固定的 \(N\)、层几何、扩散系数、门控速率和紧集 \(K\)，但与 \(\epsilon\)、\(s\in K\) 和源项 \(g\) 无关。

**证明。**

**(i) 有限维边界系数系统。** 令 \(Y_j=(u_j,u_j')^T\in\mathbb C^{2m}\)，并定义

\[
\mathcal A_j(s)=
\begin{pmatrix}
0&I_m\\
D_j^{-1}(sI_m-Q_N^T)&0
\end{pmatrix},
\qquad
b_j(x)=
\begin{pmatrix}
0\\-D_j^{-1}g_j(x)
\end{pmatrix}.
\]

每层解可写为

\[
Y_j(x)=e^{(x-a_{j-1})\mathcal A_j(s)}c_j
+\int_{a_{j-1}}^x
e^{(x-\xi)\mathcal A_j(s)}b_j(\xi)\,d\xi,
\]

其中 \(c_j=Y_j(a_{j-1}^+)\in\mathbb C^{2m}\)。全部层共有 \(2(N+1)m\) 个待定系数。两个外边界给出 \(2m\) 条条件；每个内部界面、每个门控状态给出两条条件，共 \(2Nm\) 条。因此边界系统是一个 \(2(N+1)m\) 阶方阵系统。

**(ii) 有限偏移边界行的可逆变换。** 固定界面 \(a_r\)。对关闭状态，将两条重启条件分别除以 \(\epsilon\)，其极限行是

\[
u_{C_r}'(a_r^-)=0,\qquad
u_{C_r}'(a_r^+)=0.
\]

对开放状态，记原始两行残差为

\[
r_-=
u(a_r^-)-p_{r,-}u(a_r-\epsilon)-p_{r,+}u(a_r+\epsilon),
\]

\[
r_+=
u(a_r^+)-p_{r,-}u(a_r-\epsilon)-p_{r,+}u(a_r+\epsilon).
\]

以 \(r_--r_+\) 和 \(p_{r,-}r_-+p_{r,+}r_+\) 替换原来的两行。这是可逆行变换，因为其变换矩阵行列式为 \(p_{r,-}+p_{r,+}=1\)。两行分别为

\[
u(a_r^-)-u(a_r^+)=0
\]

和

\[
p_{r,-}[u(a_r^-)-u(a_r-\epsilon)]
+p_{r,+}[u(a_r^+)-u(a_r+\epsilon)]=0.
\]

将第二行除以 \(\epsilon\)，其极限为

\[
p_{r,-}u'(a_r^-)-p_{r,+}u'(a_r^+)=0.
\]

利用 \(p_{r,-}/p_{r,+}=D_r/D_{r+1}\)，这正是目标通量匹配条件。由于每层长度严格为正，所有偏移点均位于对应层内；有限层基本矩阵的指数表示对 \(s\in K\) 一致解析，且对 \(\epsilon\) 一致光滑。因此，经上述可逆行变换后，有限偏移边界系数矩阵满足

\[
C_\epsilon(s)=C_0(s)+O_{K,N}(\epsilon).
\]

对逐层 \(C^1\) 源项，相应的非齐次边界向量满足

\[
b_\epsilon(s;g)=b_0(s;g)
+O_{K,N}(\epsilon)\max_j\|g_j\|_{C^1}.
\]

**(iii) 极限边界矩阵的可逆性。** 联合门控平稳分布为

\[
\pi=\bigotimes_{r=1}^N
\left(\frac{\alpha_r}{\lambda_r},
\frac{\beta_r}{\lambda_r}\right),
\qquad \lambda_r=\alpha_r+\beta_r.
\]

各门控链满足 detailed balance，因此 \(Q_N^T\) 在 \(\pi\)-加权内积下耗散。对满足齐次目标界面条件的分段光滑函数 \(v\)，令 \(L_0\) 表示目标后向生成元，其第 j 层分量为 \(D_jv_j''+Q_N^Tv_j\)。分部积分给出

\[
\Re\langle v,L_0v\rangle_\pi
=
-\sum_{j,\sigma}\pi_\sigma D_j
\int_{I_j}|v_\sigma'(x)|^2\,dx
+\Re\langle v,Q_N^Tv\rangle_\pi
\le0.
\]

外边界 Neumann 项为零；每个界面上，关闭状态的导数分别为零，开放状态的函数值与扩散通量连续，因此界面边界项逐状态消去。若

\[
(s-L_0)v=0,\qquad \Re s>0,
\]

则

\[
(\Re s)\|v\|_\pi^2
\le \Re\langle v,L_0v\rangle_\pi\le0,
\]

从而 \(v=0\)。所以极限边值问题唯一，有限维边界矩阵 \(C_0(s)\) 可逆。

矩阵 \(C_0(s)\) 关于 \(s\) 连续，且在紧集 \(K\) 上处处可逆，故

\[
\sup_{s\in K}\|C_0(s)^{-1}\|<\infty.
\]

结合 \(C_\epsilon=C_0+O_{K,N}(\epsilon)\)，对充分小的 \(\epsilon\)，\(C_\epsilon(s)^{-1}\) 在 \(s\in K\) 上一致有界。

**(iv) 解的误差估计。** 由

\[
c_\epsilon=C_\epsilon^{-1}b_\epsilon,\qquad
c_0=C_0^{-1}b_0,
\]

以及前述矩阵和右端估计，得到

\[
\|c_\epsilon-c_0\|
\le C_{K,N}\epsilon\max_j\|g_j\|_{C^1}.
\]

代回各层的矩阵指数解表示，并对其一阶空间导数使用同一紧集上的一致界，即得定理中的逐层 \(C^1\) 误差估计。证毕。

**推论（前向 resolvent 的弱收敛）。** 由有限偏移 Markov-renewal 传播子与上述后向 resolvent 的伴随关系，对逐层光滑初始密度，前向 resolvent 在测试函数意义下收敛到目标 switching-diffusion Kolmogorov resolvent。其极限界面条件正是第 6 节给出的开放状态密度/通量连续和关闭状态两侧零通量条件。

该定理对每个固定有限 \(N\) 成立；本证明不声称误差常数对 \(N\) 一致。N=2、N=3 的数值验证分别见第 8 节及第 10.4 节。

### 10.4 \(N=3\) 四层三门控的独立数值验证

取四层区间

\[
(0,0.25),\quad(0.25,0.50),\quad(0.50,0.75),\quad(0.75,1),
\]

扩散系数

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),
\]

门控速率

\[
(\alpha_1,\alpha_2,\alpha_3)=(1.3,0.6,0.9),
\qquad
(\beta_1,\beta_2,\beta_3)=(0.8,1.1,0.4).
\]

门控状态顺序为

\[
(CCC,CCO,COC,COO,OCC,OCO,OOC,OOO).
\]

**完整矩阵与约简矩阵对照。**

完整系统维数为

\[
2N(2^N)^2=384,
\]

行因子化系统维数为

\[
2N2^N=48,
\]

并有八个右端。在四个空间探针和两个偏移量上，两种实现的最大源矩阵绝对差小于

\[
6.5\times10^{-14}.
\]

**概率守恒与正性。**

在 \(s=0.7\) 下，八种初始门控状态的总质量均为 \(1/s\)。最大质量残差为

\[
1.20\times10^{-13}.
\]

所有采样的 renewal resolvent 元素为正。

**独立有限体积 PDE 验证。**

独立有限体积程序使用开门时的 harmonic Fick conductance、关门时的零通量条件。网格依次取

\[
h=0.01,\quad0.005,\quad0.0025,\quad0.00125.
\]

最细网格下质量残差为 \(4.45\times10^{-12}\)，最小 resolvent 元素为正。有限偏移 renewal 与有限体积 resolvent 在六个空间探针处的最大相对 Frobenius 误差为：

| \(\epsilon\) | 最大相对误差 |
|---:|---:|
| 0.01 | \(3.6283\times10^{-2}\) |
| 0.005 | \(1.7855\times10^{-2}\) |
| 0.0025 | \(8.8572\times10^{-3}\) |
| 0.00125 | \(4.4112\times10^{-3}\) |

经验 log-log 收敛斜率为

\[
p_{\rm emp}=1.0131545.
\]

这与固定频域 \(O(\epsilon)\) 极限误差一致。

源码、原生结果和完整 provenance：

- [N=3 完整/约简系统验证](../code/validate_n3_renewal.py)
- [N=3 更新验证原生 JSON](../data/n3_renewal_validation.json)
- [N=3 独立有限体积对照](../code/compare_n3_renewal_to_fv.py)
- [N=3 PDE 对照原生 JSON](../data/n3_renewal_fv_comparison.json)
- [N=3 provenance](../provenance/n3_renewal_provenance.md)


### 10.5 \(N=3\) 独立 Gillespie Monte Carlo 验证

为独立检查有限体积 switching-diffusion 生成矩阵，另行实现连续时间 Markov 链的 Gillespie 轨迹模拟。该模拟不调用 renewal solver 或有限体积线性方程求解器。

空间网格取 \(h=0.0625\)，每层四个 cell。层内跳跃率为 \(D_j/h^2\)；开放界面的跨层跳跃率为

\[
\frac{g}{h}
=\frac{1}{h\left(h/(2D_-)+h/(2D_+)\right)};
\]

关闭界面跨越率为零。三个门控独立按 \(\beta_r,\alpha_r\) 切换。每个 holding interval 的折现占据时间使用精确积分

\[
\int_t^{t+\Delta t}e^{-su}\,du
=\frac{e^{-st}-e^{-s(t+\Delta t)}}{s}.
\]

取 \(s=0.7\)、\(T_{\max}=12\)、固定随机种子 20261207。对八种初始门控状态各模拟 5,000 条轨迹，共 40,000 条。

Monte Carlo 与同网格确定性有限体积 resolvent 的对照结果：

| 指标 | 结果 |
|---|---:|
| 全部 cell/gate 矩阵的相对 Frobenius 误差 | 1.7355% |
| 最大绝对元素误差 | 0.030284 |
| 平均绝对 z-score | 0.773 |
| 中位绝对 z-score | 0.654 |
| 落在 2 个 Monte Carlo 标准误以内的元素比例 | 95.51% |

八种初始门控状态的总折现占据量均为

\[
\frac{1-e^{-sT_{\max}}}{s}
=1.428250189536887\ldots,
\]

最大质量残差为 \(8.88\times10^{-16}\)。有限体积生成矩阵列和残差为 \(8.53\times10^{-14}\)，所有确定性和 Monte Carlo 密度估计均为正。

该检验独立验证了有限体积 switching-diffusion 生成矩阵及其 resolvent。它与前述 renewal-to-FV 的偏移收敛结果共同形成两条独立数值验证链。

源码和结果：

- [Gillespie C++ 模拟器](../code/n3_gate_mc.cpp)
- [Monte Carlo/FV 比较程序](../code/compare_n3_mc_to_fv.py)
- [Monte Carlo 比较原生 JSON](../data/n3_mc_fv_comparison.json)
- [Monte Carlo provenance](../provenance/n3_monte_carlo_provenance.md)

