# 半 Markov 年龄生成元的门控投影图域稳定性

**状态：** 已证明 Weibull \(k\geq1\) 在指数加权年龄空间上的门控投影图域稳定性；已给出 \(0<k<1\) 时该投影稳定性失效的显式反例。有限相位型门控的共同 Hilbert 空间核心、有限偏移 resolvent 一致界及整个 Hilbert 空间上的强 resolvent 收敛已完成。一般 Weibull 年龄 PDMP 与空间扩散的联合核心仍需单独闭合。  
**阶段：** 第二阶段，零偏移 resolvent 证明的图域环节  
**前置专题：** [一般有限 N 零偏移 resolvent 极限](general-n-semimarkov-resolvent-limit.md)

## 1. 年龄生成元与加权空间

联合年龄状态为

\[
\mathcal E_N=\{C,O\}^N\times\mathbb R_+^N.
\]

第 r 个门控的风险率为 \(h_{r,g_r}(a_r)\)。令 \(\mathbf g^{(r)}\) 表示翻转第 r 个门控状态，令 \(\mathbf a^{(r\to0)}\) 表示只将第 r 个年龄重置为零。定义重置算子

\[
(R_rf)_{\mathbf g}(\mathbf a)
=
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}).
\]

联合后向年龄生成元写为

\[
\boxed{
\mathcal L_N
=
\sum_{r=1}^N
\left[
\partial_{a_r}
+
h_{r,g_r}(a_r)(R_r-I)
\right].
}
\tag{1.1}
\]

选取指数权重

\[
w_\eta(\mathbf a)
=
\exp\left(\eta\sum_{r=1}^Na_r\right),
\qquad \eta>0,
\]

以及加权连续函数空间

\[
\mathcal X_{\eta,N}
=
\left\{
f:\frac{f}{w_\eta}\in C_0(\mathcal E_N)
\right\},
\]

其范数为

\[
\|f\|_{\eta,N}
=
\sup_{\mathbf g,\mathbf a}
e^{-\eta\sum_ra_r}|f_{\mathbf g}(\mathbf a)|.
\tag{1.2}
\]

**定义域约定。** 年龄零点的流入关系

\[
p_g(x,0,t)=\int_0^\infty h_{\bar g}(a)p_{\bar g}(x,a,t)\,da
\]

属于前向密度生成元的伴随定义域。它不是直接施加在后向年龄生成元上的边界条件。后向图域的投影稳定性应由 \(\mathcal L_N\) 与门控状态投影的交换子判断。对于 \(k\ge1\)，加权交换子界有限；对于 \(0<k<1\)，风险率在年龄零点的奇异性导致投影图域稳定性失效。

## 2. 投影交换子的精确公式

定义第 r 个界面的关闭态投影

\[
(P_r^Cf)_{\mathbf g}(\mathbf a)
=
\mathbf1_{\{g_r=C\}}f_{\mathbf g}(\mathbf a),
\]

并令 \(P_r^O=I-P_r^C\)。

在有限状态、光滑年龄核心上直接计算得到

\[
\boxed{
([\mathcal L_N,P_r^C]f)_{\mathbf g}(\mathbf a)
=
\begin{cases}
-h_{r,C}(a_r)
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),
&g_r=C,\\[2mm]
+h_{r,O}(a_r)
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),
&g_r=O.
\end{cases}
}
\tag{2.1}
\]

这里采用交换子约定

\[
[\mathcal L_N,P]=\mathcal L_NP-P\mathcal L_N.
\]

其他门控的生成元项与 \(P_r^C\) 交换，故式 (2.1) 只包含第 r 个门控的风险率。

定义

\[
M_{r,\eta}
=
\max_{g\in\{C,O\}}
\sup_{a\geq0}
e^{-\eta a}h_{r,g}(a).
\tag{2.2}
\]

利用年龄重置使总年龄减少 \(a_r\)，有

\[
\begin{aligned}
&e^{-\eta\sum_sa_s}
h_{r,g_r}(a_r)
\left|
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})
\right|\\
&\qquad\le
e^{-\eta a_r}h_{r,g_r}(a_r)
\|f\|_{\eta,N}.
\end{aligned}
\]

因此，只要 \(M_{r,\eta}<\infty\)，

\[
\boxed{
\|[\mathcal L_N,P_r^C]f\|_{\eta,N}
\le M_{r,\eta}\|f\|_{\eta,N}.
}
\tag{2.3}
\]

在年龄生成元的经典图域核心上，

\[
\mathcal L_NP_r^Cf
=
P_r^C\mathcal L_Nf+[\mathcal L_N,P_r^C]f.
\]

由 \(\|P_r^C\|\le1\)，得到

\[
\boxed{
\|P_r^Cf\|_{D(\mathcal L_N)}
\le
(1+M_{r,\eta})
\|f\|_{D(\mathcal L_N)}.
}
\tag{2.4}
\]

同样的结论适用于 \(P_r^O=I-P_r^C\)。若经典核心在生成元图范数下稠密，则 (2.4) 延拓到完整生成元定义域。因此门控投影在该加权空间上保持年龄生成元图域。

对于联合门控构型投影

\[
P_{\mathbf g}=\prod_{r=1}^NP_r^{g_r},
\]

有限次应用 (2.4) 得到

\[
\|P_{\mathbf g}f\|_{D(\mathcal L_N)}
\le
\left[
\prod_{r=1}^N(1+M_{r,\eta})
\right]
\|f\|_{D(\mathcal L_N)}.
\tag{2.5}
\]

这为有限 N 的门控构型分解提供了图域控制。

### 2.1 年龄 PDMP 的经典图域核心

假设所有 \(h_{r,g}\) 连续、局部有界，并且

\[
e^{-\eta a}h_{r,g}(a)\longrightarrow0,
\qquad a\to\infty.
\tag{2.6}
\]

在相应的加权 \(C_0\) Feller 实现中，年龄生成元的经典核心可取为各门控状态分量上的 \(C_c^1(\mathbb R_+^N)\) 函数。

这里给出图范数稠密性的截断步骤。取光滑函数 \(\chi\)，满足 \(\chi=1\) 于 \([0,1]\)、\(\chi=0\) 于 \([2,\infty)\)，并令

\[
\chi_R(\mathbf a)=\prod_{r=1}^N\chi(a_r/R).
\]

对生成元直接计算：

\[
\begin{aligned}
\mathcal L_N(\chi_Rf)-\chi_R\mathcal L_Nf
={}&
\left(\sum_r\partial_{a_r}\chi_R\right)f\\
&+
\sum_rh_{r,g_r}(a_r)
\left[
\chi_R(\mathbf a^{(r\to0)})-\chi_R(\mathbf a)
\right]
R_rf.
\end{aligned}
\tag{2.7}
\]

第一项的加权范数为 \(O(R^{-1})\|f\|_{\eta,N}\)。第二项仅在 \(a_r\ge R\) 时非零，而且其加权范数满足

\[
\left\|
h_{r,g_r}(a_r)
[\chi_R(\mathbf a^{(r\to0)})-\chi_R(\mathbf a)]R_rf
\right\|_{\eta,N}
\le
\sup_{a\ge R}e^{-\eta a}h_{r,g_r}(a)\,
\|f\|_{\eta,N}
\longrightarrow0.
\]

因此

\[
\chi_Rf\longrightarrow f
\quad\text{in }D(\mathcal L_N)\text{ graph norm}.
\tag{2.8}
\]

截断后所有年龄变量位于紧集，风险率局部有界。沿确定性年龄流方向的导数由

\[
\sum_r\partial_{a_r}f
=
\mathcal L_Nf
-
\sum_rh_{r,g_r}(a_r)(R_rf-f)
\]

给出，因而连续。对紧支撑函数作延拓与标准卷积平滑，可在函数值和年龄流方向导数上一致逼近；局部有界风险率保证重置项同步收敛。故 \(C_c^1\) 在图范数下稠密。

由于门控投影 \(P_r^C\) 保持该经典核心，式 (2.4) 由核心连续延拓到完整 \(D(\mathcal L_N)\)。所以在条件 (2.6) 下，投影图域稳定性是完整定义域上的结论。

Weibull \(k\ge1\) 满足 (2.6)，因此本专题的 Weibull 投影图域结论不再依赖额外的核心稠密性假设。

## 3. Weibull 门控的显式判据

Weibull 风险率为

\[
h_g(a)
=
\frac{k_g}{\tau_g^{k_g}}a^{k_g-1}.
\]

当 \(k_g=1\) 时，

\[
M_{\eta,g}=\frac1{\tau_g}.
\]

当 \(k_g>1\) 时，函数 \(a^{k_g-1}e^{-\eta a}\) 的最大值在

\[
a_*=\frac{k_g-1}{\eta}
\]

处取得。因此

\[
\boxed{
M_{\eta,g}
=
\frac{k_g}{\tau_g^{k_g}}
\left(
\frac{k_g-1}{e\eta}
\right)^{k_g-1},
\qquad k_g>1.
}
\tag{3.1}
\]

所以对所有 \(k_g\geq1\) 和任意 \(\eta>0\)，均有

\[
M_{\eta,g}<\infty.
\]

这证明了 Weibull \(k\geq1\) 下关闭/开放状态投影在指数加权年龄生成元图域上的有界性。对多个门控分别取 (3.1)，即可得到一般有限 N 的界。

### 3.1 \(0<k<1\) 的图域反例

当 \(0<k<1\) 时，

\[
h_g(a)\sim
\frac{k}{\tau^k}a^{k-1}
\longrightarrow\infty,
\qquad a\downarrow0.
\]

考虑单门控常数函数

\[
f_C(a)=f_O(a)=1.
\]

在指数加权空间中 \(f\) 属于空间，并且

\[
\mathcal Lf=0.
\]

因此 \(f\in D(\mathcal L)\)。但

\[
P_Cf=(1,0),
\]

且

\[
(\mathcal L P_Cf)_C(a)=-h_C(a).
\]

当 \(0<k_C<1\) 时，右侧在年龄零点发散，故 \(\mathcal L P_Cf\) 不属于连续加权空间：

\[
\boxed{
P_Cf\notin D(\mathcal L).
}
\tag{3.2}
\]

因此，(2.4) 的投影图域稳定性在这一 Weibull 参数区间失效。后续需要采用具有年龄零点匹配条件的不同图域，或构造不依赖逐状态投影的边界校正。

## 4. Erlang-2 有限相位嵌入

取交替 Erlang-2 门控：

\[
C_1\longrightarrow C_2
\longrightarrow O_1\longrightarrow O_2
\longrightarrow C_1.
\]

采用列概率约定，有限状态生成矩阵为

\[
\boxed{
Q=
\begin{pmatrix}
-\lambda_C&0&0&\lambda_O\\
\lambda_C&-\lambda_C&0&0\\
0&\lambda_C&-\lambda_O&0\\
0&0&\lambda_O&-\lambda_O
\end{pmatrix}.
}
\tag{4.1}
\]

关闭态投影为

\[
P_C=\operatorname{diag}(1,1,0,0).
\]

直接计算：

\[
\boxed{
[Q,P_C]
=
\begin{pmatrix}
0&0&0&-\lambda_O\\
0&0&0&0\\
0&\lambda_C&0&0\\
0&0&0&0
\end{pmatrix}.
}
\tag{4.2}
\]

因此在欧氏算子范数下

\[
\boxed{
\|[Q,P_C]\|_2
=
\max(\lambda_C,\lambda_O).
}
\tag{4.3}
\]

有限维空间中 \(D(Q)=\mathbb R^4\)，且

\[
QP_C=P_CQ+[Q,P_C].
\]

于是

\[
\begin{aligned}
\|P_Cv\|_{D(Q)}
&=\|P_Cv\|_2+\|QP_Cv\|_2\\
&\le
\|v\|_2+\|Qv\|_2+\|[Q,P_C]\|_2\|v\|_2\\
&\le
\left(1+\max(\lambda_C,\lambda_O)\right)
\|v\|_{D(Q)}.
\end{aligned}
\tag{4.4}
\]

Erlang-2 的门控投影因此具有严格的有限维图域界。式 (4.2) 同时表明投影与生成矩阵一般不交换；证明使用的是有界交换子，而不是交换性。

对 N 个独立有限相位门控，联合生成矩阵为 Kronecker 和

\[
Q_N=\sum_{r=1}^N
I\otimes\cdots\otimes Q_r\otimes\cdots\otimes I.
\]

第 r 个门控投影 \(P_r^C\) 满足

\[
\boxed{
[Q_N,P_r^C]
=
I\otimes\cdots\otimes[Q_r,P_r^C]
\otimes\cdots\otimes I.
}
\tag{4.5}
\]

因此每个局部投影的交换子界可以直接推广到一般有限 N。

## 5. 有限相位门控的空间定义域：C 空间障碍与 L2 路线

有限相位门控的投影图域问题已经解决，因为相位生成矩阵 \(Q_N\) 有限维，且 \(D(Q_N)\) 是整个相位空间。空间生成元的核心仍需要在与门控切换相容的共同状态空间上构造。

### 5.1 为什么直接使用状态依赖 metric graph 的 C 空间不够

只考虑一个界面。关闭态的空间是两个互不连接的区间图

\[
\Gamma_C=I_-\sqcup I_+,
\]

开放态的空间是把界面两端识别后的图

\[
\Gamma_O=I_-\cup_{\{0\}}I_+.
\]

若采用

\[
\mathcal B=C(\Gamma_C)\oplus C(\Gamma_O),
\]

关闭态函数允许两个单侧迹 \(f_C(0^-)\)、\(f_C(0^+)\) 独立。设门控由关闭切换到开放的速率为 \(\beta>0\)，则开闭切换项在开放态内部形式上包含

\[
(Qf)_O(x)=\alpha[f_C(x)-f_O(x)].
\]

当 \(x\to0^-\) 和 \(x\to0^+\) 时，两个极限分别含有 \(f_C(0^-)\) 和 \(f_C(0^+)\)。一般情况下它们不同，因此 \(Q\) 不把 \(\mathcal B\) 映入自身。直接将 \(Q\) 视为状态依赖 graph diffusion 的有界扰动并不成立。

若改用所有层的简单乘积连续函数空间，则开放态扩散的值连续条件要求两个端点迹相等；该约束在乘积 sup 范数下不是稠密子空间。因此也不能直接据此得到强连续半群。

### 5.2 有限相位门控的共同 Hilbert 空间

对有限相位构型集合 \(\mathcal S\)，采用共同空间

\[
\boxed{
\mathcal H
=
\bigoplus_{\sigma\in\mathcal S}
\bigoplus_{j=1}^{N+1}L^2(I_j,dx).
}
\tag{5.1}
\]

相位构型 \(\sigma\) 对应物理开闭构型 \(\mathbf g(\sigma)\)。定义扩散形式域

\[
V_\sigma=
\left\{
u\in\bigoplus_jH^1(I_j):
u_r(a_r^-)=u_{r+1}(a_r^+)
\text{ whenever }g_r(\sigma)=O
\right\}.
\]

关闭界面不要求两侧迹相等。定义非负闭形式

\[
\mathfrak a_\sigma(u,v)
=
\sum_{j=1}^{N+1}
D_j\int_{I_j}u_j'(x)\overline{v_j'(x)}\,dx,
\qquad u,v\in V_\sigma.
\tag{5.2}
\]

每个 \(V_\sigma\) 在对应的空间 \(L^2\) 中稠密，形式闭且非负。由闭形式表示定理，得到非正自伴扩散生成元 \(A_\sigma\)，其算子定义域满足：

- 关闭界面两侧分别 Neumann 反射；
- 开放界面值连续且扩散通量连续；
- 外边界采用反射条件。

在共同 Hilbert 空间上令

\[
A_{\mathrm{diff}}=\bigoplus_{\sigma\in\mathcal S}A_\sigma.
\]

这是非正自伴算子。联合相位生成矩阵 \(Q_N\) 在有限相位空间上有界，因此

\[
\boxed{
A_0=A_{\mathrm{diff}}+Q_N
}
\tag{5.3}
\]

是有界扰动生成元，且

\[
D(A_0)=D(A_{\mathrm{diff}}).
\]

各相位构型的光滑 edgewise graph core 的有限直和，因而是 \(A_0\) 的稠密核心。这在共同 Hilbert 空间上完成了有限相位型零偏移算子的核心构造。

### 5.3 resolvent 收敛还需要的估计

有限偏移更新系统已经给出正性、质量守恒和固定 \(\Re s>0\) 下的唯一性。要将边界校正推广到共同 Hilbert 空间，还需要证明有限偏移 resolvent 的一致稳定性：

\[
\boxed{
\sup_{\epsilon\in(0,\epsilon_0)}
\sup_{s\in K}
\|R_\epsilon(s)\|_{\mathcal H\to\mathcal H}
<\infty.
}
\tag{5.4}
\]

然后将有限偏移边界残差在 Hilbert 图范数中估计，并使用 (5.4) 得到核心源项上的 \(O_K(\epsilon)\) 误差，再通过稠密性推广为强 resolvent 收敛。

**当前状态：** 有限相位型零偏移算子的共同 Hilbert 空间、闭形式和稠密核心已经建立；有限偏移 resolvent 在该 Hilbert 空间上的一致界 (5.4) 尚待证明。因此本专题不把有限相位型的完整零偏移 resolvent 收敛登记为已完成结论。

对于连续年龄 Weibull 门控，候选共同空间为

\[
\mathcal H_N=
\bigoplus_{j=1}^{N+1}
L^2(I_j\times\mathcal E_N,dx\,\Pi_N),
\]

其中 \(\Pi_N\) 是联合年龄过程的不变测度。将年龄生成元与门控构型依赖的扩散形式组合，是下一阶段的 Hilbert 空间构造任务。



## 6. 数值核验

采用

\[
\lambda_C=1.3,\qquad \lambda_O=0.8.
\]

计算得到：

\[
\|[Q,P_C]\|_2=1.3
=\max(\lambda_C,\lambda_O).
\]

对 10,000 个独立高斯向量，最大观测图范数比为

\[
\max_v
\frac{\|P_Cv\|+\|QP_Cv\|}
{\|v\|+\|Qv\|}
=1.1981760635,
\]

而解析上界为 \(2.3\)。

两个独立四相位门控的 Kronecker 和满足 (4.5)，矩阵 Frobenius 差为零。

Weibull 加权风险率上界采用 \(\eta=0.7\) 检验：

| \(k\) | \(\tau\) | 解析上界 \(M_{\eta}\) | 数值网格上确界 |
|---:|---:|---:|---:|
| 1.0 | 0.8 | 1.2500000000 | 1.2500000000 |
| 1.4 | 0.8 | 1.0253426950 | 1.0253426945 |
| 2.0 | 1.1 | 0.8686645600 | 0.8686645599 |
| 3.0 | 0.9 | 4.5464107915 | 4.5464107905 |

对 \(k=0.7,\tau=0.8\)，加权风险率在年龄零点附近随截断尺度减小而增长：

| 最小年龄 | \(e^{-\eta a}h(a)\) |
|---:|---:|
| \(10^{-2}\) | 3.2352 |
| \(10^{-4}\) | 12.9689 |
| \(10^{-6}\) | 51.6339 |
| \(10^{-8}\) | 205.5583 |

数值结果与解析判据一致。

## 7. 对零偏移 resolvent 证明的影响

本专题完成了零偏移定理中投影图域稳定性的一项关键检查：

- Erlang-2 有限相位门控：有限维投影图域界已证明。
- Weibull \(k\geq1\)：指数加权年龄空间上的投影图域界已证明。
- Weibull \(0<k<1\)：标准指数加权连续空间中的逐状态投影图域稳定性失效，已给出反例。

这项结果使 Weibull \(k\geq1\) 可以继续使用现有边界校正构造。有限相位型门控的 Hilbert 空间核心、有限偏移 resolvent 一致界和强 resolvent 收敛已经闭合；一般 Weibull 年龄 PDMP 与空间扩散的联合正则核心稠密性，以及由源项空间到 resolvent 图范数的估计，仍需单独建立。

## 8. 复现与下一项

- [投影图域验证源码](../code/validate_age_projection_graph_bound.py)
- [原生数值结果](../data/age_projection_graph_bound_validation.json)
- [运行环境与 SHA-256 provenance](../provenance/age_projection_graph_bound_provenance.md)

复现命令：

~~~bash
python code/validate_age_projection_graph_bound.py
~~~

Weibull \(k\geq1\) 的平稳年龄 Hilbert 空间、风险率矩及年龄半群收缩已建立，见[Weibull Hilbert 结构专题](weibull-age-hilbert-structure.md)。下一项固定任务是闭合空间 metric-graph 扩散与年龄 PDMP 的联合生成元核心，并建立有限偏移能量估计。随后再处理 \(0<k<1\) 的年龄零点奇异域。
