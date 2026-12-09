# 连续 Weibull 门控的有限偏移 Hilbert-resolvent 一致界与强收敛

**状态：** 对有限 N、有限分层区间及所有 Weibull 参数 \(k_{r,g}\geq1\)，已建立共同有限偏移不变测度、精确加权能量恒等式、自然 Hilbert 范数桥接、一致 resolvent 界及强 resolvent 收敛证明。当前分支已归档理论与本地数值核验，等待 PR 审查。

**参数范围：** \(D_j>0\)，有限 N，反射外边界，偏移邻域互不重叠；取
\[
0<\epsilon<\epsilon_0<\frac14\min_j |I_j|.
\]
紧 resolvent 参数集满足 \(K\Subset\{s:\operatorname{Re}s>0\}\)。

## 1. 空间与有限偏移边界条件

令
\[
\mathsf H_x=\bigoplus_{j=1}^{N+1}L^2(I_j,dx),
\qquad
D_{\min}=\min_jD_j.
\]
门控构型 \(\mathbf g\in\{C,O\}^N\) 决定每个界面的开闭状态。记界面 \(a_r\) 两侧扩散系数为 \(D_r,D_{r+1}\)，并设
\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

固定构型下的有限偏移空间算子在每个层内为
\[
(A_{\epsilon,\mathbf g}u)_{\mathbf g,j}=D_j\partial_x^2u_{\mathbf g,j}.
\]
关闭界面满足
\[
u_-(a_r^-)=u_-(a_r-\epsilon),
\qquad
u_+(a_r^+)=u_+(a_r+\epsilon).
\]
开放界面满足
\[
u_-(a_r^-)=u_+(a_r^+)
=p_{r,-}u_-(a_r-\epsilon)+p_{r,+}u_+(a_r+\epsilon).
\]
外边界采用 Neumann 反射条件，定义域为逐层 \(H^2\) 且满足上述边界行的函数。

## 2. 与门控构型无关的有限偏移空间权重

定义 V 形界面权重
\[
q_\epsilon(x)=
\begin{cases}
(a_r-x)/\epsilon,&a_r-\epsilon\le x\le a_r,\\
(x-a_r)/\epsilon,&a_r\le x\le a_r+\epsilon,\\
1,&\text{其他位置}.
\end{cases}
\]
由于偏移邻域互不重叠，该定义无歧义。它满足
\[
0\le q_\epsilon\le1,\qquad q_\epsilon(a_r)=0,
\]
且在每个采样点 \(a_r\pm\epsilon\) 处等于 1。若总空间长度为 \(L\)，则
\[
\int q_\epsilon(x)\,dx=L-N\epsilon.
\]

### 引理 2.1：共同不变测度

对每个门控构型 \(\mathbf g\)，
\[
\boxed{\int q_\epsilon(x)A_{\epsilon,\mathbf g}u(x)\,dx=0.}
\tag{2.1}
\]

**证明。** 对每层分部积分。关闭界面的边界贡献分别为
\[
\frac{D_r}{\epsilon}[u_-(a_r^-)-u_-(a_r-\epsilon)],
\quad
\frac{D_{r+1}}{\epsilon}[u_+(a_r^+)-u_+(a_r+\epsilon)],
\]
由关闭边界行各自为零。开放界面的合并贡献为
\[
\frac1\epsilon\left[
(D_r+D_{r+1})w-D_ru_-(a_r-\epsilon)-D_{r+1}u_+(a_r+\epsilon)
\right],
\]
其中 \(w=p_{r,-}u_-(a_r-\epsilon)+p_{r,+}u_+(a_r+\epsilon)\)，故也为零。外边界项由 Neumann 条件消失。证毕。

因此每个固定构型的空间扩散都保持同一个测度 \(q_\epsilon dx\)，而该测度不依赖 \(\mathbf g\)。

联合年龄过程保持 \(\Pi_N\)，门控切换时空间坐标不变。因此有限偏移 interlacing 过程保持
\[
\boxed{
d\mu_\epsilon
=\frac{1}{L-N\epsilon}\,
\Pi_N(d\mathbf g\,d\mathbf a)\,q_\epsilon(x)dx.
}
\tag{2.2}
\]
归一化常数不影响后续估计。记
\[
\mathcal H_\epsilon=L^2(\Pi_N q_\epsilon dx),
\qquad
\mathcal H_\Pi=L^2(\Pi_N dx).
\]
由于 \(q_\epsilon\le1\)，有连续嵌入
\[
\mathcal H_\Pi\hookrightarrow\mathcal H_\epsilon.
\]
反向嵌入不成立，后面通过空间梯度能量恢复自然范数。

## 3. 精确有限偏移能量恒等式

令
\[
x_-=u_-(a_r-\epsilon),\qquad
x_+=u_+(a_r+\epsilon).
\]
对
\[
\langle u,A_{\epsilon,\mathbf g}u\rangle_{q_\epsilon}
=\sum_jD_j\int_{I_j}q_\epsilon\overline u_j u_j''dx
\]
分部积分。除通常的负梯度项外，还出现
\[
-\sum_jD_j\operatorname{Re}\int_{I_j}q_\epsilon'(x)\overline u_j u_j'\,dx.
\]
在每个偏移带内 \(q_\epsilon'=\pm\epsilon^{-1}\)，利用
\(\operatorname{Re}(\overline u u')=\frac12\partial_x|u|^2\)，该项精确化为采样点和界面端点的模平方差。由于 \(q_\epsilon\) 在界面处为零、在采样点处为 1，关闭界面的边界修正由 \(u(a)=u(a\mp\epsilon)\) 精确抵消。开放界面的修正为
\[
\frac{1}{2\epsilon}
\left[
(D_r+D_{r+1})|p_-x_-+p_+x_+|^2
-D_r|x_-|^2-D_{r+1}|x_+|^2
\right].
\]
利用加权方差恒等式，得到

\[
\boxed{
\begin{aligned}
\operatorname{Re}\langle u,A_{\epsilon,\mathbf g}u\rangle_{q_\epsilon}
={}&-\sum_jD_j\int_{I_j}q_\epsilon|u_j'|^2dx\\
&-\sum_{r:g_r=O}
\frac{D_r+D_{r+1}}{2\epsilon}
p_{r,-}p_{r,+}|x_--x_+|^2.
\end{aligned}}
\tag{3.1}
\]

因此每个固定构型的空间算子在 \(L^2(q_\epsilon dx)\) 中耗散。对有界右端项，逐层二阶 ODE 有 edgewise \(H^2\) 解；齐次问题由 (3.1) 只能有零解，因此有限维边界矩阵可逆。由于有界函数在有限测度空间 \(L^2(q_\epsilon dx)\) 中稠密，光滑边界算子的值域稠密。耗散性给出 \(\| (\lambda-A)u\|\ge \operatorname{Re}\lambda\|u\|\)，故闭包的值域闭且稠密，从而满射；闭包为 m-dissipative。最大值原理及边界重启核的正性给出 Markov 实现；(2.1) 给出其不变测度。

## 4. 联合生成元的核心：Miyadera–Voigt 验证

连续年龄生成元分解为
\[
\mathcal L_N=K_N+B_N,
\]
其中
\[
(K_Nf)_{\mathbf g}=Vf_{\mathbf g}-H_{\mathbf g}f_{\mathbf g},
\quad
V=\sum_r\partial_{a_r},
\quad
H_{\mathbf g}=\sum_rh_{r,g_r}(a_r),
\]
以及
\[
(B_Nf)_{\mathbf g}(\mathbf a)
=\sum_rh_{r,g_r}(a_r)
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}).
\]

取
\[
d\nu_\eta=e^{-2\eta\sum_ra_r}d\mathbf a,
\qquad
\mathcal K_{\eta,\epsilon}=L^2(\nu_\eta q_\epsilon dx).
\]
当所有 \(k_{r,g}>1\) 时任意 \(\eta>0\) 均可；当 \(k_{r,g}=1\) 时取
\[
2\eta<\min_{r,g:k_{r,g}=1}\tau_{r,g}^{-1}.
\]
于是
\[
\mathcal K_{\eta,\epsilon}\hookrightarrow\mathcal H_\epsilon
\]
连续且稠密，因为密度比中年龄因子为 \(e^{2\eta a}\Psi_{r,g}(a)/T_r\)，其上确界有限。

Weibull 风险率的指数倾斜二阶矩为
\[
\boxed{
J_{r,g}(\eta)
=\int_0^\infty e^{-2\eta a}h_{r,g}(a)^2da
=\frac{k_{r,g}^2\Gamma(2k_{r,g}-1)}
{\tau_{r,g}^{2k_{r,g}}(2\eta)^{2k_{r,g}-1}}<\infty.
}
\tag{4.1}
\]

令 \(S^A_\epsilon(t)\) 为各构型空间半群的直和，\(S^K(t)\) 为 killed-transport 半群。二者分别作用于空间变量与年龄变量，并按构型对角，因此强交换。基准生成元
\[
G_{\mathrm{base},\epsilon}=A_\epsilon+K_N
\]
由乘积半群 \(T_{\mathrm{base},\epsilon}(t)=S^A_\epsilon(t)S^K(t)\) 生成，增长界不超过 \(\eta N\)。

对每个重置分量 \(B_{N,r}\)，先对当前年龄 \(a_r\) 积分，产生常数 \(J_{r,g}(\eta)\)；再对时间 \(t\in[0,t_0]\) 积分，并作变量替换
\[
a_r'=t,\qquad a_s'=a_s+t\quad(s\ne r).
\]
空间半群在 \(L^2(q_\epsilon dx)\) 中为收缩，killing 因子不超过 1，因此
\[
\boxed{
\int_0^{t_0}
\|B_NT_{\mathrm{base},\epsilon}(t)f\|_{\mathcal K_{\eta,\epsilon}}^2dt
\le C_{\eta,N}e^{2\eta Nt_0}\|f\|_{\mathcal K_{\eta,\epsilon}}^2.
}
\tag{4.2}
\]
Cauchy–Schwarz 给出
\[
\int_0^{t_0}
\|B_NT_{\mathrm{base},\epsilon}(t)f\|dt
\le C_{\eta,N}e^{\eta Nt_0}\sqrt{t_0}\|f\|.
\]
取充分小的 \(t_0\)，右侧系数小于 1。故 \(B_N\) 满足 Miyadera–Voigt 扰动条件，\(G_{\mathrm{base},\epsilon}+B_N\) 生成强连续半群，且 \(D(G_{\mathrm{base},\epsilon})\) 是其核心。

这个积分扰动条件也是零偏移核心闭包证明的准确生成元依据；仅有相对界为零的图范数估计不单独承担生成元结论。

在自然空间 \(\mathcal H_\epsilon\) 中，年龄半群因 \(\Pi_N\) 不变而收缩，空间算子由 (3.1) 耗散。因此上述核心上的算子和耗散。辅助空间中的核心值域稠密，加上 \(\mathcal K_{\eta,\epsilon}\) 在 \(\mathcal H_\epsilon\) 中连续稠密嵌入，得到自然空间中的值域稠密性。Lumer–Phillips 定理遂给出联合 interlacing 生成元的 m-dissipativity，并将 (3.1) 的能量估计延拓到其完整定义域。

## 5. 加权空间梯度恢复自然 \(L^2\) 范数

### 引理 5.1：一维范数桥接

若空间层长度 \(\ell_j\ge4\epsilon\)，则对任意 \(v\in H^1(I_j)\)，
\[
\boxed{
\int_{I_j}|v|^2dx
\le
5\int_{I_j}q_\epsilon|v|^2dx
+4\epsilon^2\int_{I_j}q_\epsilon|v'|^2dx.
}
\tag{5.1}
\]

**证明。** 在左界面带 \(x\in(0,\epsilon)\)，
\[
v(x)=v(\epsilon)-\int_x^\epsilon v'(t)dt.
\]
加权 Cauchy–Schwarz 给出
\[
\left|\int_x^\epsilon v'(t)dt\right|^2
\le
\epsilon\log(\epsilon/x)
\int_0^\epsilon\frac{t}{\epsilon}|v'(t)|^2dt.
\]
对 \(x\) 积分：
\[
\int_0^\epsilon|v|^2dx
\le2\epsilon|v(\epsilon)|^2
+2\epsilon^2\int_0^\epsilon q_\epsilon|v'|^2dx.
\]
在采样点邻接的权重为 1 的区间 \([\epsilon,2\epsilon]\) 使用标准迹不等式：
\[
\epsilon|v(\epsilon)|^2
\le2\int_\epsilon^{2\epsilon}|v|^2dx
+2\epsilon^2\int_\epsilon^{2\epsilon}|v'|^2dx.
\]
右侧界面带同理。两个采样区间在 \(\ell_j\ge4\epsilon\) 时不相交，合并即得 (5.1)。证毕。

令
\[
\mathcal E_\epsilon(u)
=\sum_{\mathbf g}\int\Pi_{\mathbf g}(d\mathbf a)
\sum_jD_j\int_{I_j}q_\epsilon|\partial_xu_{\mathbf g,j}|^2dx.
\]
对年龄和构型积分并求和，得到
\[
\boxed{
\|u\|_{\mathcal H_\Pi}^2
\le
5\|u\|_{\mathcal H_\epsilon}^2
+\frac{4\epsilon^2}{D_{\min}}\mathcal E_\epsilon(u).
}
\tag{5.2}
\]

## 6. 有限偏移 Hilbert-resolvent 一致界

由空间能量恒等式和年龄生成元的 Hilbert 收缩性，对联合生成元 \(\mathcal G_\epsilon\) 有
\[
-\operatorname{Re}\langle u,\mathcal G_\epsilon u\rangle_{\mathcal H_\epsilon}
\ge\mathcal E_\epsilon(u).
\tag{6.1}
\]
取
\[
f=(s-\mathcal G_\epsilon)u,\qquad \sigma=\operatorname{Re}s>0.
\]
则
\[
\sigma\|u\|_{\mathcal H_\epsilon}^2+\mathcal E_\epsilon(u)
\le
\|u\|_{\mathcal H_\epsilon}\|f\|_{\mathcal H_\epsilon}
\le
\|u\|_{\mathcal H_\epsilon}\|f\|_{\mathcal H_\Pi}.
\]
从而
\[
\|u\|_{\mathcal H_\epsilon}\le\frac{\|f\|_{\mathcal H_\Pi}}{\sigma},
\qquad
\mathcal E_\epsilon(u)\le\frac{\|f\|_{\mathcal H_\Pi}^2}{\sigma}.
\]
代入 (5.2)：
\[
\boxed{
\|u\|_{\mathcal H_\Pi}^2
\le
\left(
\frac5{\sigma^2}
+\frac{4\epsilon^2}{D_{\min}\sigma}
\right)\|f\|_{\mathcal H_\Pi}^2.
}
\tag{6.2}
\]

因此对任意 \(K\Subset\{\operatorname{Re}s>0\}\)，令
\[
\sigma_K=\inf_{s\in K}\operatorname{Re}s>0,
\]
得到
\[
\boxed{
\sup_{0<\epsilon<\epsilon_0}\sup_{s\in K}
\|(s-\mathcal G_\epsilon)^{-1}\|_{\mathcal H_\Pi\to\mathcal H_\Pi}
\le
\left(
\frac5{\sigma_K^2}
+\frac{4\epsilon_0^2}{D_{\min}\sigma_K}
\right)^{1/2}.
}
\tag{6.3}
\]
这给出自然平稳 Hilbert 空间上的有限偏移 resolvent 一致界。

## 7. 年龄依赖边界校正与整个 Hilbert 空间上的强 resolvent 收敛

取零偏移联合生成元的光滑核心元素 \(u_0\in\mathscr C_0\)。核心元素对年龄变量为紧支撑 \(C^1\)，对每个当前构型 \(\mathbf g\)，空间分量属于相应的光滑 metric-graph 核心。以下所有边界残差均保留其年龄变量 \(\mathbf a\)。

每个关闭界面的零偏移 Neumann 条件给出
\[
r_{r,\mathbf g,-}(\mathbf a)
=u_{0,\mathbf g,-}(\mathbf a,a_r^-)
-u_{0,\mathbf g,-}(\mathbf a,a_r-\epsilon)
=O(\epsilon^2),
\]
\[
r_{r,\mathbf g,+}(\mathbf a)
=u_{0,\mathbf g,+}(\mathbf a,a_r^+)
-u_{0,\mathbf g,+}(\mathbf a,a_r+\epsilon)
=O(\epsilon^2).
\]
每个开放界面的值连续条件使第一边界行精确满足；通量连续条件
\[
D_ru_{0,\mathbf g,-}'(\mathbf a,a_r^-)
=D_{r+1}u_{0,\mathbf g,+}'(\mathbf a,a_r^+)
\]
使加权采样平均的一阶 Taylor 项抵消。因此
\[
r_{r,\mathbf g,O}(\mathbf a)
=u_{0,\mathbf g}(\mathbf a,a_r)
-p_{r,-}u_{0,\mathbf g,-}(\mathbf a,a_r-\epsilon)
-p_{r,+}u_{0,\mathbf g,+}(\mathbf a,a_r+\epsilon)
=O(\epsilon^2).
\]
这些 \(O(\epsilon^2)\) 估计在年龄变量的一阶导数下仍一致成立：
\[
\|r_{r,\mathbf g,\bullet}\|_{C^1_{\mathbf a}}\le C_{u_0}\epsilon^2.
\tag{7.1}
\]
这是因为 \(u_0\) 属于有限和的光滑张量核心，年龄微分与空间 Taylor 展开可交换。

固定取 \(\chi\in C_c^\infty(-\delta,\delta)\)，满足
\[
\chi(0)=0,\qquad \chi'(0)=1.
\]
选取 \(\delta<\frac12\min_j|I_j|\)，使不同界面的校正支撑互不重叠，并进一步取 \(\epsilon_0<\delta/2\)。定义
\[
L_\epsilon^-=\epsilon[\chi(0)-\chi(-\epsilon)],
\qquad
L_\epsilon^+=\epsilon[\chi(0)-\chi(\epsilon)].
\]
由 Taylor 展开，
\[
L_\epsilon^-=\epsilon^2+O(\epsilon^3),\qquad
L_\epsilon^+=-\epsilon^2+O(\epsilon^3).
\]

对关闭界面 \(g_r=C\)，在左右两侧分别取
\[
\eta_{r,\mathbf g,-}(\mathbf a,x)
=-\frac{r_{r,\mathbf g,-}(\mathbf a)}{L_\epsilon^-}
\,\epsilon\chi(x-a_r),
\]
\[
\eta_{r,\mathbf g,+}(\mathbf a,x)
=-\frac{r_{r,\mathbf g,+}(\mathbf a)}{L_\epsilon^+}
\,\epsilon\chi(x-a_r).
\]
这里左右函数分别限制在界面两侧的空间层上。因为校正函数在 \(x=a_r\) 处为零，而在 \(x=a_r\mp\epsilon\) 处的差值正好为相应的 \(L_\epsilon^\mp\)，两条关闭边界行分别被精确抵消。

对开放界面 \(g_r=O\)，第一边界行由两侧校正值均为零而保持。只在左侧取
\[
\eta_{r,\mathbf g,-}(\mathbf a,x)
=-\frac{r_{r,\mathbf g,O}(\mathbf a)}
{-p_{r,-}\epsilon\chi(-\epsilon)}
\,\epsilon\chi(x-a_r),
\qquad
\eta_{r,\mathbf g,+}=0.
\]
由于 \(p_{r,-}>0\) 且
\[
-p_{r,-}\epsilon\chi(-\epsilon)
=p_{r,-}\epsilon^2+O(\epsilon^3),
\]
该校正精确消除开放界面的第二边界行。

将所有界面校正相加，记为 \(\eta_{\epsilon,\mathbf g}(\mathbf a,x)\)。由于 \(u_0\) 是有限和
\[
u_{0,\mathbf g}(\mathbf a,x)
=\sum_{\ell=1}^M\phi_{\ell,\mathbf g}(\mathbf a)\psi_{\ell,\mathbf g}(x),
\]
而边界残差、校正系数均对 \(u_0\) 线性，校正可按同一有限和分解为
\[
\eta_{\epsilon,\mathbf g}(\mathbf a,x)
=\sum_{\ell=1}^M\phi_{\ell,\mathbf g}(\mathbf a)
\eta_{\epsilon,\ell,\mathbf g}(x).
\]
对每个 \(\ell,\mathbf g\)，空间函数
\(\psi_{\ell,\mathbf g}+\eta_{\epsilon,\ell,\mathbf g}\)
分别满足有限偏移空间边界行；校正支撑远离外边界，故外侧 Neumann 条件保持。由 (7.1)，校正系数及其一阶年龄导数一致有界，故
\[
\|\eta_\epsilon\|_{L^2(\Pi_N;\oplus_jH^2(I_j))}
+\|V\eta_\epsilon\|_{\mathcal H_\Pi}
+\|A_{\rm diff}\eta_\epsilon\|_{\mathcal H_\Pi}
\le C_{u_0}\epsilon.
\tag{7.2}
\]
于是
\[
u_\epsilon^{\rm app}=u_0+\eta_\epsilon
\]
属于有限偏移联合生成元的代数核心，并逐个年龄点满足有限偏移空间边界条件。

关键是保留年龄依赖后，年龄生成元作用于校正项时必须包括输运导数和重置项：
\[
\begin{aligned}
(\mathcal L_N\eta_\epsilon)_{\mathbf g}(\mathbf a,x)
={}&V\eta_{\epsilon,\mathbf g}(\mathbf a,x)\\
&+\sum_{r=1}^N h_{r,g_r}(a_r)
\left[
\eta_{\epsilon,\mathbf g^{(r)}}(\mathbf a^{(r\to0)},x)
-\eta_{\epsilon,\mathbf g}(\mathbf a,x)
\right].
\end{aligned}
\tag{7.3}
\]
由 (7.1)，校正系数及其年龄零点取值均为 \(O(1)\)，而 \(\eta_\epsilon\) 带有整体因子 \(\epsilon\)。又因为对 \(k_{r,g}\ge1\)，
\[
\int_0^\infty h_{r,g}(a)^2\pi_{r,g}(a)\,da
=\frac{k_{r,g}\Gamma(2-1/k_{r,g})}{T_r\tau_{r,g}}<\infty,
\]
所以输运项和全部重置项均为 \(O(\epsilon)\)：
\[
\boxed{
\|\mathcal L_N\eta_\epsilon\|_{\mathcal H_\Pi}
\le C_{u_0}\epsilon.
}
\tag{7.4}
\]

由于 \(A_{\epsilon,\mathbf g}\) 与 \(A_{0,\mathbf g}\) 在每个空间层内部具有相同的微分表达式，(7.2)--(7.4) 给出
\[
\boxed{
\|(s-\mathcal G_\epsilon)u_\epsilon^{\rm app}
-(s-\mathcal G_0)u_0\|_{\mathcal H_\Pi}
\le C_{K,u_0}\epsilon.
}
\tag{7.5}
\]

令 \(f=(s-\mathcal G_0)u_0\)。由 (6.3)：
\[
\begin{aligned}
\|(s-\mathcal G_\epsilon)^{-1}f-u_0\|_{\mathcal H_\Pi}
&\le \|\eta_\epsilon\|_{\mathcal H_\Pi}\\
&\quad+C_K\|(s-\mathcal G_\epsilon)u_\epsilon^{\rm app}-f\|_{\mathcal H_\Pi}\\
&\le C_{K,u_0}\epsilon.
\end{aligned}
\]
因为 \(u_0\) 遍历零偏移生成元核心，\((s-\mathcal G_0)\mathscr C_0\) 在 \(\mathcal H_\Pi\) 中稠密。结合一致 resolvent 界，稠密性推广给出
\[
\boxed{
(s-\mathcal G_\epsilon)^{-1}f
\longrightarrow
(s-\mathcal G_0)^{-1}f
\quad\text{in }\mathcal H_\Pi,\quad
\forall f\in\mathcal H_\Pi.
}
\tag{7.6}
\]

## 8. 数值核验与 provenance

本地 CPU 计算核验：
- 10,000 组随机复数边界数据：开放能量恒等式最大绝对残差 \(4.55\times10^{-13}\)；
- 共同不变测度边界恒等式最大残差 \(3.67\times10^{-15}\)；
- 10,000 个随机空间剖面、四组偏移：范数桥接不等式最大观测左右比 \(0.261501\)；
- 10,000 组边界校正样本：校正前残差按 \(\epsilon^2\) 有界，校正后最大残差 \(2.17\times10^{-19}\)；
- Weibull 指数倾斜二阶矩解析式与自适应积分的最大绝对误差 \(2.28\times10^{-13}\)。

源码、固定输入、原生 JSON 和运行环境记录见：
- [验证源码](../code/validate_weibull_finite_offset_weighted_energy.py)
- [输入清单](../data/weibull_finite_offset_weighted_energy_inputs.json)
- [原生数值结果](../data/weibull_finite_offset_weighted_energy_validation.json)
- [Provenance](../provenance/weibull_finite_offset_weighted_energy_provenance.md)

### 8.1 年龄依赖边界校正的独立核验

第 7 节的校正系数依赖年龄变量。本项专门核验这一依赖对 \(\mathcal L_N\eta_\epsilon\) 的影响，包含年龄输运导数与 Weibull 重置/杀死项，而非只检验空间边界残差。

- [验证源码](../code/validate_weibull_age_dependent_corrector.py)
- [固定输入](../data/weibull_age_dependent_corrector_inputs.json)
- [原生结果](../data/weibull_age_dependent_corrector_validation.json)
- [Provenance](../provenance/weibull_age_dependent_corrector_provenance.md)

在 \(\epsilon=0.04,0.02,0.01,0.005\) 四组偏移下：

- 关闭态边界残差除以 \(\epsilon^2\) 的最大值：\(0.408\)；
- 开放态边界残差除以 \(\epsilon^2\) 的最大值：\(0.016\)；
- 校正后最大边界残差：\(1.36\times10^{-20}\)；
- \(\|\mathcal L_N\eta_\epsilon\|/\epsilon\) 最大值：\(7.574\times10^{-3}\)；
- \(\|V\eta_\epsilon\|/\epsilon\) 最大值：\(2.493\times10^{-3}\)；
- \(\|A_{\rm diff}\eta_\epsilon\|/\epsilon\) 最大值：\(1.924\)。

这项测试确认年龄依赖校正同时满足精确边界抵消和生成元误差的 \(O(\epsilon)\) 缩放。

## 9. 结论与范围

在有限 N、有限分层区间、\(D_j>0\)、反射外边界、Weibull \(k_{r,g}\ge1\) 的设定下，本专题给出：
1. 有限偏移所有门控构型共享的空间不变密度 \(q_\epsilon dx\)；
2. 有限偏移空间算子的精确加权能量恒等式；
3. 年龄重置项的 Miyadera–Voigt 积分扰动估计与联合生成元核心；
4. 自然平稳 Hilbert 空间中的有限偏移 resolvent 一致界；
5. 整个自然平稳 Hilbert 空间上的强 resolvent 收敛。

Weibull \(0<k<1\) 的年龄零点奇异域不在本定理范围内。当前理论与数值材料已提交研究分支，PR 审查通过后再合并 main。
