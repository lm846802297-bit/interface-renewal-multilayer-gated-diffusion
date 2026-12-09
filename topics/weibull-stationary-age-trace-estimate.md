# Weibull 平稳年龄空间中的联合输运迹估计与重置算子相对界

**状态：** 已证明 Weibull 门控参数 \(k_{r,g}\geq1\)、有限 \(N\) 下，单坐标年龄零点迹由自然平稳 Hilbert 图范数控制，且具有任意小的生成元相对界。由此，年龄重置注入项及其与门控构型投影的交换子均为 \(\mathcal L_N\)-相对界为零的算子。

**本轮解决的问题：**
\[
\|\gamma_r u\|_{L^2(\Pi_{-r};\mathsf H_x)}
\le C\bigl(\|u\|_{\mathcal H_\Pi}+\|\mathcal L_Nu\|_{\mathcal H_\Pi}\bigr).
\]

## 1. 模型与记号

对第 \(r\) 个交替门控，令
\[
\Psi_{r,g}(a)=\exp[-(a/\tau_{r,g})^{k_{r,g}}],\qquad
h_{r,g}(a)=-\partial_a\log\Psi_{r,g}(a),
\]
以及
\[
T_r=\mu_{r,C}+\mu_{r,O},\qquad
\pi_{r,g}(a)=\frac{\Psi_{r,g}(a)}{T_r}.
\]
联合平稳测度为
\[
\Pi_N(\mathbf g,d\mathbf a)=\prod_{r=1}^N\pi_{r,g_r}(a_r)\,da_r.
\]
空间 Hilbert 纤维记为
\[
\mathsf H_x=\bigoplus_{j=1}^{N+1}L^2(I_j,dx),\qquad
\mathcal H_\Pi=L^2(\Pi_N;\mathsf H_x).
\]

定义总年龄输运、总风险率、killed-transport 算子和重置注入算子：
\[
V=\sum_{r=1}^N\partial_{a_r},\qquad
H_{\mathbf g}(\mathbf a)=\sum_{r=1}^Nh_{r,g_r}(a_r),
\]
\[
(K_Nu)_{\mathbf g}=Vu_{\mathbf g}-H_{\mathbf g}u_{\mathbf g},
\]
\[
(B_Nu)_{\mathbf g}(\mathbf a)=\sum_{r=1}^Nh_{r,g_r}(a_r)
 u_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}).
\]
于是光滑核心上
\[
\boxed{\mathcal L_N=K_N+B_N.}
\]

令
\[
\gamma_{r,\mathbf g}u(\mathbf a_{-r},x)
=u_{\mathbf g}(a_1,\ldots,a_r=0,\ldots,a_N,x),
\]
并定义总迹范数
\[
\mathfrak T(u)^2=\sum_{r=1}^N\sum_{\mathbf g}
\|\gamma_{r,\mathbf g}u\|^2_{L^2(\Pi_{-r,\mathbf g_{-r}};\mathsf H_x)}.
\]
记
\[
X=\|u\|_{\mathcal H_\Pi},\qquad L=\|\mathcal L_Nu\|_{\mathcal H_\Pi}.
\]

## 2. Weibull 生存因子与平稳测度的精确关系

固定 \(r,\mathbf g\) 和 \(\mathbf b=(b_j)_{j\ne r}\)。沿联合年龄特征线定义
\[
a_r(s)=s,\qquad a_j(s)=b_j+s\quad(j\ne r),
\]
以及
\[
S_{r,\mathbf g}(s;\mathbf b)
=\exp\left[-\int_0^sH_{\mathbf g}(\mathbf a(q))\,dq\right].
\]
由 \(h=-\partial_a\log\Psi\) 和 \(\Psi(0)=1\)，
\[
\boxed{
S_{r,\mathbf g}(s;\mathbf b)
=\Psi_{r,g_r}(s)\prod_{j\ne r}
\frac{\Psi_{j,g_j}(b_j+s)}{\Psi_{j,g_j}(b_j)}.
}
\tag{2.1}
\]
因此 \(0<S\le1\)。把平稳密度逐项代入，可得精确测度恒等式
\[
\boxed{
S_{r,\mathbf g}(s;\mathbf b)^2\Pi_{-r,\mathbf g_{-r}}(d\mathbf b)
=T_rS_{r,\mathbf g}(s;\mathbf b)
\Pi_{\mathbf g}(d\mathbf a(s)).
}
\tag{2.2}
\]
特别地，左侧不超过 \(T_r\Pi_{\mathbf g}(d\mathbf a(s))\)。这里的 \(T_r\) 因子来自 \(\Pi_{-r}\) 中缺少第 \(r\) 个门控的平稳归一化因子。

## 3. 单坐标零点迹定理

对光滑函数，沿特征线有
\[
\frac{d}{ds}\left[S_{r,\mathbf g}(s;\mathbf b)
 u_{\mathbf g}(\mathbf a(s),x)\right]
=S_{r,\mathbf g}(s;\mathbf b)(K_Nu)_{\mathbf g}(\mathbf a(s),x).
\]
积分至任意 \(t>0\)：
\[
\begin{aligned}
\gamma_{r,\mathbf g}u(\mathbf b,x)
={}&S_{r,\mathbf g}(t;\mathbf b)u_{\mathbf g}(\mathbf a(t),x)\\
&-\int_0^tS_{r,\mathbf g}(s;\mathbf b)
(K_Nu)_{\mathbf g}(\mathbf a(s),x)\,ds.
\end{aligned}
\tag{3.1}
\]
利用 \(|a+b|^2\le2|a|^2+2|b|^2\)、Cauchy--Schwarz 以及 (2.2)，得到
\[
\boxed{
\begin{aligned}
\|\gamma_{r,\mathbf g}u\|^2_{L^2(\Pi_{-r,\mathbf g_{-r}};\mathsf H_x)}
\le{}&2T_r\|u_{\mathbf g}\|^2_{L^2(\Pi_{\mathbf g};\mathsf H_x)}\\
&+2T_rt^2\|(K_Nu)_{\mathbf g}\|^2_{L^2(\Pi_{\mathbf g};\mathsf H_x)}.
\end{aligned}
}
\tag{3.2}
\]
该估计对任意 \(t>0\) 成立。关键在于：年龄特征线沿所有坐标同步平移，故只需控制 \(V\)，不需要逐个控制 \(\partial_{a_r}\)。

令 \(T_* =\max_rT_r\)。对所有 \(r,\mathbf g\) 求和，得到
\[
\boxed{
\mathfrak T(u)^2
\le2NT_*X^2+2NT_*t^2\|K_Nu\|_{\mathcal H_\Pi}^2.
}
\tag{3.3}
\]

## 4. 重置注入项的平稳 Hilbert 范数

对 Weibull 风险率，
\[
\alpha_{r,g}^2
:=\int_0^\infty h_{r,g}(a)^2\pi_{r,g}(a)\,da
=\boxed{\frac{k_{r,g}\Gamma(2-1/k_{r,g})}{T_r\tau_{r,g}}}.
\tag{4.1}
\]
对 \(k_{r,g}\ge1\)，该量有限。令 \(\alpha_*^2=\max_{r,g}\alpha_{r,g}^2\)。由有限和 Cauchy--Schwarz，
\[
\boxed{\|B_Nu\|_{\mathcal H_\Pi}
\le C_B\mathfrak T(u),\qquad C_B=\sqrt N\,\alpha_*.}
\tag{4.2}
\]

## 5. 自然平稳空间中的迹图范数估计

在光滑核心上，\(K_Nu=\mathcal L_Nu-B_Nu\)。将其代入 (3.3)，并使用 (4.2)：
\[
\mathfrak T(u)^2
\le2NT_*X^2+2NT_*t^2(L+C_B\mathfrak T(u))^2.
\]
故
\[
\mathfrak T(u)^2
\le2NT_*X^2+4NT_*t^2L^2
+4NT_*C_B^2t^2\mathfrak T(u)^2.
\]
选取 \(t>0\) 使
\[
4NT_*C_B^2t^2\le\frac12,
\]
则
\[
\mathfrak T(u)^2
\le4NT_*X^2+8NT_*t^2L^2.
\]
由于 \(t\) 可以任意小，只要满足上述吸收条件，对任意 \(\delta>0\) 均可进一步选取 \(t\)，使
\[
\boxed{
\mathfrak T(u)
\le2\sqrt{NT_*}\,\|u\|_{\mathcal H_\Pi}
+\delta\|\mathcal L_Nu\|_{\mathcal H_\Pi}.
}
\tag{5.1}
\]
这里 \(\delta\) 任意小，而第一项常数与 \(\delta\) 无关。

因此总年龄零点迹映射在 \(D(\mathcal L_N)\) 的图范数下连续，并且具有任意小的相对界。结合 (4.2)，对任意 \(\varepsilon_B>0\) 存在 \(C_{\varepsilon_B}<\infty\)，使
\[
\boxed{
\|B_Nu\|_{\mathcal H_\Pi}
\le C_{\varepsilon_B}\|u\|_{\mathcal H_\Pi}
+\varepsilon_B\|\mathcal L_Nu\|_{\mathcal H_\Pi}.
}
\tag{5.2}
\]
这证明重置注入项相对于年龄生成元具有相对界零。

## 6. 构型投影交换子

令 \(P_r^C\) 为第 \(r\) 个门控的关闭态投影，采用 \([\mathcal L_N,P]=\mathcal L_NP-P\mathcal L_N\)。光滑核心上
\[
([\mathcal L_N,P_r^C]u)_{\mathbf g}(\mathbf a)
=\begin{cases}
-h_{r,C}(a_r)u_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=C,\\
+h_{r,O}(a_r)u_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),&g_r=O.
\end{cases}
\tag{6.1}
\]
因此
\[
\boxed{
\|[\mathcal L_N,P_r^C]u\|_{\mathcal H_\Pi}
\le\alpha_{r,*}\mathfrak T(u),
\qquad \alpha_{r,*}=\max_g\alpha_{r,g}.
}
\tag{6.2}
\]
由 (5.1)，该交换子也相对于 \(\mathcal L_N\) 具有相对界零。有限个投影的乘积通过有限次交换子展开得到相同性质。

## 7. 定义域延拓与年龄核心

为将核心上的估计延拓到完整图域，先在辅助空间
\[
\mathcal K_\eta=L^2\left(e^{-2\eta\sum_ra_r}d\mathbf a;\ell^2(\{C,O\}^N;\mathsf H_x)\right)
\]
中构造年龄生成元。有限个 Weibull 参数下，取共同 \(\eta>0\)，使 \(2\eta<1/\tau_{r,g}\) 对所有 \(k_{r,g}=1\) 的状态成立；当 \(k_{r,g}>1\) 时不增加限制。此时
\[
\frac{d\Pi_N}{e^{-2\eta\sum_ra_r}d\mathbf a}
=\prod_r\frac{e^{2\eta a_r}\Psi_{r,g_r}(a_r)}{T_r}
\]
有界，故 \(\mathcal K_\eta\hookrightarrow\mathcal H_\Pi\) 连续且稠密。

在 \(\mathcal K_\eta\) 中，\(K_N\) 的半群为
\[
(S_t^Kf)_{\mathbf g}(\mathbf a)
=\exp\!\left[-\int_0^tH_{\mathbf g}(\mathbf a+s\mathbf1)ds\right]
 f_{\mathbf g}(\mathbf a+t\mathbf1),
\]
并满足 \(\|S_t^K\|\le e^{\eta Nt}\)。其经典核心由年龄紧支撑、沿 \(V\) 方向光滑的函数给出。

更重要的是，重置注入满足 Miyadera--Voigt 时间积分条件。记
\[
J_* =\max_{r,g}\int_0^\infty e^{-2\eta a}h_{r,g}(a)^2da
=\max_{r,g}\frac{k_{r,g}^2\Gamma(2k_{r,g}-1)}
{\tau_{r,g}^{2k_{r,g}}(2\eta)^{2k_{r,g}-1}}<\infty.
\]
对每个 \(r\)，直接代入 \(S_t^K\)、使用生存因子不超过 1，并作变量替换 \(b_j=a_j+t\)，得到
\[
\int_0^{t_0}\|B_{N,r}S_t^Kf\|_{\mathcal K_\eta}^2dt
\le J_*e^{2\eta(N-1)t_0}\|f\|_{\mathcal K_\eta}^2.
\]
于是
\[
\int_0^{t_0}\|B_NS_t^Kf\|_{\mathcal K_\eta}dt
\le N\sqrt{t_0J_*}\,e^{\eta(N-1)t_0}
\|f\|_{\mathcal K_\eta}.
\]
右侧系数在 \(t_0\downarrow0\) 时趋于零。因此 \(B_N\) 是 \(K_N\) 的 Miyadera--Voigt 扰动。结合 (3.2) 在指数权重下的同型迹估计，\(B_N\) 对 \(K_N\) 的图范数相对界为零；故扰动生成元的定义域与 \(D(K_N)\) 相同，经典核心在扰动后仍为核心。

加入空间扩散时，\(A_{\mathrm{diff}}=\bigoplus_{\mathbf g}A_{\mathbf g}\) 与 \(K_N\) 强交换，因为两者分别作用于 \(x\) 和年龄变量，且 \(K_N\) 保持构型 \(\mathbf g\)。因此 \(G_{\mathrm{base}}=A_{\mathrm{diff}}+K_N\) 生成直积型半群。对 \(B_NS_t^{G_{\mathrm{base}}}\)，空间半群在每个源构型上是收缩的，故上述时间积分估计仍成立。由 (3.3) 的指数权重版本及 \(\|K_Nu\|\) 对 \(\|G_{\mathrm{base}}u\|+\|u\|\) 的估计，\(B_N\) 对 \(G_{\mathrm{base}}\) 的相对界为零。Miyadera--Voigt 定理于是给出联合辅助空间生成元，且
\[
\mathscr C_0=\operatorname{span}\{\phi_{\mathbf g}(\mathbf a)\psi_{\mathbf g}(x):
\phi_{\mathbf g}\in C_c^1,\ \psi_{\mathbf g}\in\mathscr C_{\mathbf g}\}
\]
仍是其核心。

最后，在自然平稳空间 \(\mathcal H_\Pi\) 中，\(T_0=A_{\mathrm{diff}}+\mathcal L_N\) 在 \(\mathscr C_0\) 上耗散：空间扩散非正，年龄 Markov 半群由 \(\Pi_N\) 不变性而收缩。对大于辅助空间生成元增长界的 \(\lambda\)，\((\lambda-T_0)\mathscr C_0\) 在 \(\mathcal K_\eta\) 中稠密，因而在连续稠密嵌入的 \(\mathcal H_\Pi\) 中也稠密。Lumer--Phillips 定理给出 \(T_0\) 闭包的 m-dissipativity。零偏移 interlacing 过程的收缩生成元延伸 \(T_0\)；m-dissipative 算子没有真耗散扩张，故两者相等。由此 \(\mathscr C_0\) 是自然平稳联合生成元的图范数核心。

因此 (5.1)--(6.2) 从共同光滑核心连续延拓到完整年龄生成元图域。最终迹估计本身直接位于自然平稳空间 \(\mathcal H_\Pi\)，不需要把该估计从辅助空间转回。

## 8. 与有限偏移定理的关系

本定理给出自然平稳 Hilbert 空间中的年龄零点迹估计、重置注入项的零相对界，以及年龄生成元与门控构型投影的交换子控制。有限偏移空间边界能量随后通过共同 V 形不变权重 \(q_\epsilon\)、精确加权能量恒等式和自然 Hilbert 范数桥接完成，见[Weibull 有限偏移 Hilbert-resolvent 定理](weibull-finite-offset-hilbert-resolvent.md)。

因此，Weibull \(k_{r,g}\ge1\) 的联合年龄迹问题和有限偏移 Hilbert-resolvent 收敛均已闭合；本专题是完整证明链中的年龄图域环节。

## 9. 独立数值验证

验证脚本独立比较：

1. \(\alpha_{r,g}^2=\int h_{r,g}^2\Psi_{r,g}/T_r\,da\) 的自适应求积值与解析式；
2. (2.2) 两侧直接由平稳乘积密度计算的数值一致性；
3. 生存因子 \(S\le1\) 的数值上界。

四个独立门控、八组 C/O Weibull 参数、20,000 个固定随机种子的年龄点给出：

- 风险率二阶矩最大绝对误差：\(8.88\times10^{-16}\)；
- 最大相对误差：\(6.70\times10^{-16}\)；
- 平稳测度恒等式最大相对残差：\(8.99\times10^{-16}\)；
- 最大观测生存因子：\(0.9992002235\)。

数值验证用于核对解析公式和实现；迹定理本身由第 2--6 节的解析不等式证明。

源码、输入、原生结果和运行环境见同目录下 `code/`、`data/`、`provenance/`。