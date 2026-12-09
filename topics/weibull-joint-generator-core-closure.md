# 连续 Weibull 门控联合生成元的 Hilbert 核心闭包与交换子估计

**状态：** 对有限 N、所有 Weibull shape 参数 \(k_{r,g}\geq1\)，零偏移联合生成元在自然平稳 Hilbert 空间中的核心闭包已经证明；年龄重置与门控构型投影的交换子已有精确公式和 Hilbert 图范数估计。有限偏移 resolvent 一致界及整个自然平稳 Hilbert 空间上的强收敛已由[有限偏移定理](weibull-finite-offset-hilbert-resolvent.md)完成；自然平稳空间中的直接年龄迹估计见[迹估计专题](weibull-stationary-age-trace-estimate.md)。

**范围：** 有限 N、有限分层区间；每个固定门控构型对应反射/连续-通量连续 metric-graph 扩散；交替 Weibull 门控，\(k_{r,g}\geq1\)。

## 1. 目标与结论

令

\[
\mathsf H_x=\bigoplus_{j=1}^{N+1}L^2(I_j,dx).
\]

对每个门控构型 \(\mathbf g\in\{C,O\}^N\)，令 \(A_{\mathbf g}\) 是相应空间 metric-graph 扩散算子：开放界面施加值连续和扩散通量连续条件，关闭界面两侧分别施加 Neumann 反射条件。每个 \(A_{\mathbf g}\) 都是 \(\mathsf H_x\) 上的非正自伴算子。

联合年龄生成元为

\[
(\mathcal L_N f)_{\mathbf g}(\mathbf a)
=\sum_{r=1}^N\left[
\partial_{a_r}f_{\mathbf g}(\mathbf a)
+h_{r,g_r}(a_r)\left(
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})-f_{\mathbf g}(\mathbf a)
\right)\right].
\]

自然平稳年龄测度为

\[
\Pi_N(\mathbf g,d\mathbf a)
=\prod_{r=1}^N\frac{\Psi_{r,g_r}(a_r)}{T_r}\,da_r,
\qquad T_r=\mu_{r,C}+\mu_{r,O},
\]

其中

\[
\Psi_{r,g}(a)=\exp\!\left[-\left(\frac{a}{\tau_{r,g}}\right)^{k_{r,g}}\right].
\]

自然平稳联合空间为

\[
\mathcal H_\Pi=L^2(\Pi_N;\mathsf H_x).
\]

本专题证明：存在按当前门控构型施加各自空间图边界条件的共同核心 \(\mathscr C_0\)，使得

\[
\boxed{\overline{(A_{\mathrm{diff}}+\mathcal L_N)|_{\mathscr C_0}}=\mathcal G_0,}
\]

其中 \(\mathcal G_0\) 是零偏移 interlacing 过程在 \(\mathcal H_\Pi\) 上的 m-dissipative 生成元。核心构造不要求取所有 \(D(A_{\mathbf g})\) 的共同 graph core。

## 2. 辅助指数加权 Hilbert 空间

取 \(\eta>0\)，定义

\[
d\nu_\eta(\mathbf g,\mathbf a)
=e^{-2\eta\sum_r a_r}\,d\mathbf a,
\qquad
\mathcal K_\eta=L^2(\nu_\eta;\mathsf H_x),
\]

其中门控构型采用有限计数测度。

对 \(k>1\)，有

\[
\sup_{a\geq0}e^{2\eta a}\Psi_{r,g}(a)<\infty
\]

且任意 \(\eta>0\) 都成立。对 \(k=1\)，只需 \(2\eta<1/\tau_{r,g}\)。因此可以选择共同 \(\eta\)，使

\[
\frac{d\Pi_N}{d\nu_\eta}
=\prod_{r=1}^N\frac{e^{2\eta a_r}\Psi_{r,g_r}(a_r)}{T_r}
\]

一致有界。于是

\[
\mathcal K_\eta\hookrightarrow\mathcal H_\Pi
\]

连续嵌入。紧年龄支撑函数属于 \(\mathcal K_\eta\) 且在 \(\mathcal H_\Pi\) 中稠密，所以该嵌入也是稠密的。

\(\mathcal K_\eta\) 仅用于证明核心和值域稠密性；最终核心结论位于自然平稳空间 \(\mathcal H_\Pi\)。

## 3. 年龄生成元的 killed-transport 分解

记

\[
V=\sum_{r=1}^N\partial_{a_r},
\qquad
H_{\mathbf g}(\mathbf a)=\sum_{r=1}^Nh_{r,g_r}(a_r).
\]

定义

\[
(K_Nf)_{\mathbf g}(\mathbf a)
=Vf_{\mathbf g}(\mathbf a)-H_{\mathbf g}(\mathbf a)f_{\mathbf g}(\mathbf a),
\]

以及重置注入算子

\[
(B_Nf)_{\mathbf g}(\mathbf a)
=\sum_{r=1}^Nh_{r,g_r}(a_r)
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}).
\]

则

\[
\boxed{\mathcal L_N=K_N+B_N.}
\]

\(K_N\) 的半群有显式表达式

\[
(S_t^Kf)_{\mathbf g}(\mathbf a)
=\exp\!\left[-\int_0^tH_{\mathbf g}(\mathbf a+s\mathbf1)\,ds\right]
f_{\mathbf g}(\mathbf a+t\mathbf1).
\]

由指数权重和 killing 因子不超过 \(1\)，

\[
\boxed{\|S_t^K\|_{\mathcal K_\eta\to\mathcal K_\eta}\leq e^{\eta Nt}.}
\]

因此 \(K_N\) 是增长界不超过 \(\eta N\) 的准耗散生成元。每个固定 \(\mathbf g\) 分量上的 \(C_c^1(\overline{\mathbb R_+^N})\) 是 \(K_N\) 的核心：先用年龄截断 \(\chi_R\)，注意

\[
K_N(\chi_Rf)-\chi_RK_Nf=(V\chi_R)f,
\qquad \|V\chi_R\|_\infty=O(R^{-1});
\]

截断后 \(H_{\mathbf g}\) 局部有界，再作标准 Sobolev 平滑即可。

## 4. 年龄零点迹估计

定义

\[
\gamma_{r,g}f(\mathbf a_{-r},x)
=f_{(\mathbf g_{-r},g)}(a_1,\ldots,a_r=0,\ldots,a_N,x).
\]

固定 \(r,\mathbf g\) 和 \(\mathbf b=\mathbf a_{-r}\)。沿特征线

\[
a_r=t,\qquad \mathbf a_{-r}=\mathbf b+t\mathbf1,
\]

令 \(H_t=H_{\mathbf g}(t,\mathbf b+t\mathbf1)\)，可得

\[
\begin{aligned}
f_{\mathbf g}(0,\mathbf b)
={}&e^{-\int_0^tH_s\,ds}f_{\mathbf g}(t,\mathbf b+t\mathbf1)\\
&-\int_0^te^{-\int_0^sH_q\,dq}
(K_Nf)_{\mathbf g}(s,\mathbf b+s\mathbf1)\,ds.
\end{aligned}
\]

对 \(t\in[0,\delta]\) 平均，使用 Cauchy–Schwarz 以及

\[
e^{-2\eta\sum_{s\ne r}b_s}
\leq e^{2\eta N\delta}
e^{-2\eta\sum_sa_s(t)},
\]

并作变量替换 \((t,\mathbf b)\mapsto\mathbf a\)，得到

\[
\boxed{
\begin{aligned}
\|\gamma_{r,g}f\|^2_{L^2(e^{-2\eta\sum_{s\ne r}a_s}d\mathbf a_{-r};\mathsf H_x)}
\leq{}&2e^{2\eta N\delta}\left[
\delta^{-1}\|f_{\mathbf g}\|^2_{\mathcal K_\eta}
+\delta\|(K_Nf)_{\mathbf g}\|^2_{\mathcal K_\eta}
\right].
\end{aligned}}
\tag{4.1}
\]

该不等式先在光滑核心上成立，再由闭性延拓到 \(D(K_N)\)。它是跨构型重置源项的关键迹估计。

## 5. 重置注入项是相对界为零的扰动

对每个 \(r,g\) 定义

\[
J_{r,g}(\eta)=\int_0^\infty e^{-2\eta a}h_{r,g}(a)^2\,da.
\]

Weibull 风险率

\[
h_{r,g}(a)=\frac{k_{r,g}}{\tau_{r,g}^{k_{r,g}}}a^{k_{r,g}-1}
\]

给出精确公式

\[
\boxed{
J_{r,g}(\eta)
=\frac{k_{r,g}^{\,2}\Gamma(2k_{r,g}-1)}
{\tau_{r,g}^{\,2k_{r,g}}(2\eta)^{2k_{r,g}-1}}.
}
\tag{5.1}
\]

故 \(k_{r,g}\geq1\) 时 \(J_{r,g}(\eta)\) 有限。

对第 \(r\) 个重置注入项 \(B_{N,r}\)，分离 \(a_r\) 积分和其余年龄变量，得到

\[
\|B_{N,r}f\|^2_{\mathcal K_\eta}
\leq \max_gJ_{r,g}(\eta)
\sum_{\mathbf g}\|\gamma_{r,g^{(r)}}f\|^2_{\mathcal K_{\eta,-r}}.
\]

结合 (4.1) 并对有限个 \(r\) 求和，存在 \(C_{\eta,N}\) 使

\[
\boxed{
\|B_Nf\|_{\mathcal K_\eta}
\leq C_{\eta,N}e^{\eta N\delta}
\left[
\delta^{-1/2}\|f\|_{\mathcal K_\eta}
+\delta^{1/2}\|K_Nf\|_{\mathcal K_\eta}
\right].
}
\tag{5.2}
\]

令 \(\delta\downarrow0\)，(5.2) 中 \(\|K_Nf\|\) 的相对系数趋于零。因此 \(B_N\) 对 \(K_N\) 是相对界为零的扰动。

## 6. 联合空间—年龄生成元及其核心

令

\[
A_{\mathrm{diff}}=\bigoplus_{\mathbf g}A_{\mathbf g}.
\]

在 \(\mathcal K_\eta\) 中，\(A_{\mathrm{diff}}\) 非正自伴。对每个固定 \(\mathbf g\)，\(A_{\mathbf g}\) 作用于 \(x\)，\(K_N\) 的 \(\mathbf g\) 分量作用于年龄变量，二者强交换。故

\[
G_{\mathrm{base}}=A_{\mathrm{diff}}+K_N
\]

生成增长界不超过 \(\eta N\) 的强连续半群。其定义域为 \(D(A_{\mathrm{diff}})\cap D(K_N)\)，且核心可取有限直和

\[
\mathscr C_0
=\bigoplus_{\mathbf g}
\left[C_c^1(\overline{\mathbb R_+^N})\otimes\mathscr C_{\mathbf g}\right],
\]

其中 \(\mathscr C_{\mathbf g}\) 是 \(A_{\mathbf g}\) 的光滑 metric-graph graph core，例如有限线性组合的图 Laplacian 特征函数。

还需要将 \(K_N\) 图范数控制在 \(G_{\mathrm{base}}\) 图范数之下。令 \(B=-A_{\mathrm{diff}}\geq0\)。由强交换性和 \(K_N\) 的准耗散性，

\[
\operatorname{Re}\langle A_{\mathrm{diff}}f,K_Nf\rangle
=-\operatorname{Re}\langle B^{1/2}f,K_NB^{1/2}f\rangle
\geq-\eta N\|B^{1/2}f\|^2.
\]

展开 \(\|(A_{\mathrm{diff}}+K_N)f\|^2\)，并使用

\[
2\eta N\langle f,Bf\rangle
\leq\frac12\|Bf\|^2+2(\eta N)^2\|f\|^2,
\]

得到

\[
\boxed{
\|K_Nf\|^2
\leq\|G_{\mathrm{base}}f\|^2+2(\eta N)^2\|f\|^2.
}
\tag{6.1}
\]

将 (6.1) 代入 (5.2)，\(B_N\) 相对于 \(G_{\mathrm{base}}\) 的相对界仍为零。取足够小的 \(\delta\) 使相对界小于 \(1\)，由生成元相对有界扰动定理，

\[
G_\eta=G_{\mathrm{base}}+B_N
\]

生成强连续半群，\(D(G_\eta)=D(G_{\mathrm{base}})\)，且 \(\mathscr C_0\) 仍是 \(G_\eta\) 的核心。

这一步完成了辅助 Hilbert 空间上的联合生成元核心闭包。

## 7. 回到自然平稳 Hilbert 空间

零偏移 interlacing 过程保持 \(\Pi_N\otimes dx\)：每个固定构型的 graph diffusion 保持 \(dx\)，年龄门控过程保持 \(\Pi_N\)，门控切换时空间层坐标不变。因此其转移半群在 \(\mathcal H_\Pi\) 上为收缩半群。

在 \(\mathscr C_0\) 上，过程生成元由 Dynkin 公式给出

\[
T_0f=(A_{\mathrm{diff}}+\mathcal L_N)f.
\]

\(T_0\) 在 \(\mathcal H_\Pi\) 上耗散，因为 \(A_{\mathrm{diff}}\) 非正自伴，\(\mathcal L_N\) 是平稳年龄 Markov 收缩半群的生成元。

另一方面，\(\mathscr C_0\) 是 \(G_\eta\) 的核心，所以对任意大于 \(G_\eta\) 增长界的 \(\lambda\)，

\[
(\lambda-T_0)\mathscr C_0
\]

在 \(\mathcal K_\eta\) 中稠密。由于 \(\mathcal K_\eta\) 连续稠密嵌入 \(\mathcal H_\Pi\)，该值域在 \(\mathcal H_\Pi\) 中也稠密。

耗散算子的值域稠密性给出其闭包的 m-dissipativity。零偏移 interlacing 过程的 \(\mathcal H_\Pi\) 收缩生成元延伸 \(T_0\)；极大耗散性于是迫使二者相等：

\[
\boxed{\overline{T_0}=\mathcal G_0.}
\]

因此 \(\mathscr C_0\) 是自然平稳 Hilbert 空间 \(\mathcal H_\Pi\) 中零偏移联合生成元 \(\mathcal G_0\) 的核心。

## 8. 年龄重置与门控构型投影的交换子

定义关闭态投影

\[
(P_r^Cf)_{\mathbf g}(\mathbf a)
=\mathbf1_{\{g_r=C\}}f_{\mathbf g}(\mathbf a),
\]

并采用 \([L,P]=LP-PL\)。对光滑核心直接计算：

\[
([ \mathcal L_N,P_r^C]f)_{\mathbf g}(\mathbf a)
=
\begin{cases}
-h_{r,C}(a_r)f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=C,\\[1mm]
+h_{r,O}(a_r)f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=O.
\end{cases}
\tag{8.1}
\]

其余门控生成元项与 \(P_r^C\) 交换。

在自然平稳空间中，令 \(\gamma_{r,g}\) 为年龄零点迹，则有精确范数恒等式

\[
\begin{aligned}
\|[\mathcal L_N,P_r^C]f\|^2_{\mathcal H_\Pi}
={}&\alpha_{r,C}^2\|\gamma_{r,O}f\|^2_{L^2(\Pi_{-r};\mathsf H_x)}\\
&+\alpha_{r,O}^2\|\gamma_{r,C}f\|^2_{L^2(\Pi_{-r};\mathsf H_x)},
\end{aligned}
\]

其中

\[
\boxed{
\alpha_{r,g}^2
=\int_0^\infty h_{r,g}(a)^2\frac{\Psi_{r,g}(a)}{T_r}\,da
=\frac{k_{r,g}\Gamma(2-1/k_{r,g})}{T_r\tau_{r,g}}.
}
\tag{8.2}
\]

在辅助空间 \(\mathcal K_\eta\) 中，相同交换子的平方范数由 \(J_{r,g}(\eta)\) 与迹范数组成。由 (4.1)、(5.1)，对任意 \(\delta>0\)，

\[
\boxed{
\|[\mathcal L_N,P_r^C]f\|_{\mathcal K_\eta}
\leq C_{r,\eta,N}e^{\eta N\delta}
\left[
\delta^{-1/2}\|f\|_{\mathcal K_\eta}
+\delta^{1/2}\|K_Nf\|_{\mathcal K_\eta}
\right].
}
\tag{8.3}
\]

因此该交换子对 \(G_{\mathrm{base}}\) 的相对界为零。由于 \(A_{\mathrm{diff}}\) 和 \(K_N\) 均与 \(P_r^C\) 交换，(8.3) 正是年龄重置与空间图拓扑投影之间所需的 Hilbert 图范数控制。

对一般构型投影 \(P_{\mathbf g}=\prod_rP_r^{g_r}\)，使用有限次交换子展开即可得到同类估计。特别地，\(P_{\mathbf g}\) 保持辅助联合生成元的图域，并且

\[
[A_{\mathrm{diff}},P_{\mathbf g}]=0.
\]

这使得共同核心可按当前门控构型分解，而不要求不同 metric-graph 算子具有共同 graph core。

## 9. 为什么不要求重置迹满足目标构型边界条件

在 \(\mathbf g\) 方程中，年龄重置项包含

\[
h_{r,g_r}(a_r)f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)},x).
\]

它是 \(\mathsf H_x\) 中的源项。空间扩散算子 \(A_{\mathbf g}\) 只作用于当前构型分量 \(f_{\mathbf g}\)，并要求 \(f_{\mathbf g}(\mathbf a,\cdot)\in D(A_{\mathbf g})\)；重置源项本身不需要属于 \(D(A_{\mathbf g})\)。

因此正确核心为

\[
\operatorname{span}\left\{
\mathbf1_{\{\mathbf g\}}\phi_{\mathbf g}(\mathbf a)\psi_{\mathbf g}(x):
\phi_{\mathbf g}\in C_c^1,\ \psi_{\mathbf g}\in\mathscr C_{\mathbf g}
\right\},
\]

而不是将 \(\psi\) 同时限制在所有 \(D(A_{\mathbf g})\) 的交集。后者会把开闭状态的不同顶点条件不必要地叠加，并破坏各状态 graph core 的稠密性。

## 10. 数值核验与可复现归档

年龄零点迹与平稳测度恒等式的独立数值验证见：

- [验证源码](../code/validate_weibull_stationary_trace_identities.py)
- [固定输入](../data/weibull_stationary_trace_inputs.json)
- [原生结果](../data/weibull_stationary_trace_validation.json)
- [Provenance](../provenance/weibull_stationary_trace_provenance.md)

有限偏移证明所需的指数倾斜 Weibull 风险率二阶矩、边界能量恒等式和范数桥接验证见：

- [有限偏移验证源码](../code/validate_weibull_finite_offset_weighted_energy.py)
- [固定输入](../data/weibull_finite_offset_weighted_energy_inputs.json)
- [原生结果](../data/weibull_finite_offset_weighted_energy_validation.json)
- [Provenance](../provenance/weibull_finite_offset_weighted_energy_provenance.md)

两个验证任务均使用本地 CPU 运行，并保存源码、输入、原生结果和 SHA-256 指纹。

## 11. 与有限偏移定理的关系

本专题完成连续年龄 Weibull 门控的零偏移联合生成元核心闭包，以及年龄重置—构型投影交换子估计。有限偏移 Hilbert-resolvent 一致界和整个自然平稳 Hilbert 空间上的强收敛，已由[Weibull 有限偏移定理](weibull-finite-offset-hilbert-resolvent.md)完成。该定理使用共同 V 形不变权重、精确加权能量恒等式和自然 Hilbert 范数桥接。

## 12. 生成元核心的审查补充：Miyadera–Voigt 条件

本节明确给出生成元扰动步骤所使用的条件。相对界为零的图范数估计用于控制定义域范数；生成元性质由以下 Miyadera–Voigt 积分估计保证。

令 \(T_{\mathrm{base}}(t)=S_A(t)S_K(t)\)，其中 \(S_A\) 是按门控构型直和的空间扩散半群，\(S_K\) 是 killed-transport 半群。对每个重置分量 \(B_{N,r}\)，利用
\[
J_{r,g}(\eta)=\int_0^\infty e^{-2\eta a}h_{r,g}(a)^2da<\infty
\]
先积分重置前的当前年龄 \(a_r\)，再对 \(t\in[0,t_0]\) 积分并作变量替换
\[
a_r'=t,\qquad a_s'=a_s+t\quad(s\ne r).
\]
空间半群在相应空间 Hilbert 范数中收缩，killing 因子不超过 1，因此
\[
\int_0^{t_0}\|B_NT_{\mathrm{base}}(t)f\|_{\mathcal K_\eta}^2dt
\le C_{\eta,N}e^{2\eta Nt_0}\|f\|_{\mathcal K_\eta}^2.
\]
于是
\[
\int_0^{t_0}\|B_NT_{\mathrm{base}}(t)f\|_{\mathcal K_\eta}dt
\le C_{\eta,N}e^{\eta Nt_0}\sqrt{t_0}\|f\|_{\mathcal K_\eta}.
\]
取充分小的 \(t_0\)，积分系数小于 1，故 \(B_N\) 满足 Miyadera–Voigt 条件。由此得到 \(G_{\mathrm{base}}+B_N\) 的生成元性质，并且 \(D(G_{\mathrm{base}})\) 是其核心。这个论证同样适用于有限偏移空间半群，只需把 \(dx\) 换为 \(q_\epsilon dx\)。

因此，本专题的零偏移核心闭包与新有限偏移联合生成元核心均有明确的积分扰动依据。
