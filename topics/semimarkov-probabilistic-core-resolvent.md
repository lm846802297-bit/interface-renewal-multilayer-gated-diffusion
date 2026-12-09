# 多界面半 Markov 门控：基于概率 resolvent 的核心收敛证明

**状态：** 已建立不依赖共同强连续 C 空间的概率 resolvent 稳定性引理，并将其与有限偏移界面边界校正结合，得到一般有限 N 正则核心数据上的 \(O_K(\epsilon)\) resolvent 误差估计。全观测空间上的强 resolvent 延拓仍需额外的共同拓扑与稠密性论证。  
**阶段：** 第二阶段，零偏移 resolvent 证明  
**前置专题：** [一般有限 N 零偏移 resolvent 极限](general-n-semimarkov-resolvent-limit.md)、[年龄投影图域稳定性](semimarkov-age-projection-graph-domain.md)

## 1. 两种门控状态对应的空间拓扑

设内部界面为 \(a_1,\ldots,a_N\)。对固定门控构型 \(\mathbf g\in\{C,O\}^N\)，将所有开放界面两侧端点识别，关闭界面两侧端点保持分离，得到有限 metric graph \(\Gamma_{\mathbf g}\)。

零偏移过程的状态空间写为不交并

\[
\mathfrak X_0
=
\bigsqcup_{\mathbf g\in\{C,O\}^N}
\left(\Gamma_{\mathbf g}\times\mathbb R_+^N\right).
\tag{1.1}
\]

有限偏移过程则在各层区间上运行；命中界面时按当前门控状态执行有限偏移重启。其状态空间记为 \(\mathfrak X_\epsilon\)。

两个过程使用相同的物理层坐标和门控年龄坐标。界面处的识别关系随门控构型改变，因此比较时采用共同的层内坐标，而分别在各自状态空间上定义 Markov 过程。

## 2. 过程的构造与界面切换时刻

假设：

1. 每个门控的等待时间分布绝对连续，门控过程无爆炸；
2. 门控过程与空间扩散独立；
3. 固定门控构型时，空间过程是相应有限 metric graph 上的标准非黏滞扩散；
4. 有限偏移过程在每次界面命中后，按既定偏移位置和概率权重重启。

### 2.1 零偏移过程

在相邻两个门控切换时刻之间，门控构型固定，粒子在 \(\Gamma_{\mathbf g}\) 上运行 Brownian 扩散。

在门控切换时刻，粒子的位置几乎必然处于某条边的内部。原因是门控切换时间与 Brownian 扩散独立且具有连续分布，而标准 metric-graph Brownian 在任意正时间处于指定顶点的概率为零。因此，门控构型改变时可以保持物理位置不变，将粒子映射到新图中相同的层内坐标。

按门控切换时刻 interlace 各图扩散，即得到零偏移过程 \(Z_t^0\)。

### 2.2 有限偏移过程

固定 \(\epsilon>0\) 时，在当前门控构型下运行分层 killed Brownian excursions：

- 关闭态命中界面后，从同一侧的偏移位置重启；
- 开放态命中界面后，以 \(p_{r,-},p_{r,+}\) 重启至两侧偏移位置；
- 门控切换时，保持粒子当前层内坐标，更新门控状态和对应年龄。

正偏移使每次空间重启与下一次界面命中之间具有严格正的空间距离。结合门控无爆炸性，得到非爆炸的有限偏移 Markov 过程 \(Z_t^\epsilon\)。

这两个过程分别定义在 \(\mathfrak X_0\) 和 \(\mathfrak X_\epsilon\) 上；以下估计只需要各自的 Markov 性和 Dynkin 公式。

## 3. 概率 resolvent 的统一稳定性

对任意保守 Markov 过程 \(Z_t^\epsilon\)，定义

\[
R_\epsilon(s)f(z)
=
\mathbb E_z
\left[
\int_0^\infty e^{-st}f(Z_t^\epsilon)\,dt
\right],
\qquad \Re s>0.
\tag{3.1}
\]

对所有有界可测函数，直接由期望估计得到

\[
\begin{aligned}
|R_\epsilon(s)f(z)|
&\le
\|f\|_\infty
\int_0^\infty e^{-(\Re s)t}\,dt\\
&=
\frac{\|f\|_\infty}{\Re s}.
\end{aligned}
\]

因此

\[
\boxed{
\|R_\epsilon(s)\|_{\mathcal B_b\to\mathcal B_b}
\le\frac1{\Re s}.
}
\tag{3.2}
\]

该界对所有 \(\epsilon>0\) 一致成立。它只使用 Markov 性，不要求有限偏移过程在某个预先指定的 C 空间上构成强连续半群。

若 \(v\) 属于有限偏移过程的扩展生成元定义域，并且

\[
(s-\mathcal A_\epsilon)v=f,
\]

则对 \(e^{-st}v(Z_t^\epsilon)\) 应用 Dynkin 公式，并令 \(t\to\infty\)，得到

\[
\boxed{
v=R_\epsilon(s)f.
}
\tag{3.3}
\]

更一般地，对任意有界 \(q\) 和满足扩展生成元条件的近似解 \(v\)，

\[
\boxed{
\|R_\epsilon(s)q-v\|_\infty
\le
\frac1{\Re s}
\|q-(s-\mathcal A_\epsilon)v\|_\infty.
}
\tag{3.4}
\]

式 (3.4) 是后续核心误差估计所需的概率 resolvent 稳定性。

## 4. 有限偏移界面校正

设 \(u_0\) 是零偏移后向方程的正则解：

\[
(s-\mathcal A_0)u_0=q.
\tag{4.1}
\]

假设 \(u_0\) 在每层具有二阶空间正则性，并且属于年龄生成元图域：

\[
u_0\in\mathcal Y_N,
\]

其中 \(\mathcal Y_N\) 控制层内 \(C_x^2\) 正则性和年龄生成元图范数。

对每个界面 r，有限偏移边界行在零偏移界面条件上的 Taylor 残差为

\[
\|\rho_{r,C,-}^\epsilon\|_{D(\mathcal L_N)}
+
\|\rho_{r,C,+}^\epsilon\|_{D(\mathcal L_N)}
+
\|\rho_{r,O}^\epsilon\|_{D(\mathcal L_N)}
\le
C_N\epsilon^2\|u_0\|_{\mathcal Y_N}.
\tag{4.2}
\]

当门控投影保持 \(D(\mathcal L_N)\) 时，可以使用局部 cutoff 构造边界校正 \(\eta_\epsilon\)，使

\[
u_\epsilon^{\mathrm{app}}=u_0\circ\iota_\epsilon+\eta_\epsilon
\]

严格满足有限偏移边界条件，并且

\[
\boxed{
\|\eta_\epsilon\|_{\mathcal Y_N}
\le C_N\epsilon\|u_0\|_{\mathcal Y_N}.
}
\tag{4.3}
\]

Weibull \(k\ge1\) 的投影图域稳定性已由[投影图域专题](semimarkov-age-projection-graph-domain.md)证明；有限相位型门控的投影则是有限维矩阵投影。

## 5. 正则核心上的概率 resolvent 收敛定理

**定理 5.1（一般有限 N 的正则核心概率 resolvent 估计）。** 固定有限 N，令

\[
K\Subset\{s\in\mathbb C:\Re s>0\}.
\]

假设：

1. 有限偏移过程和零偏移过程按第 2 节构造，且均保守、非爆炸；
2. 零偏移解 \(u_0\) 满足 (4.1) 和界面目标条件；
3. 年龄投影保持生成元图域；
4. 局部边界校正满足 (4.2)—(4.3)；
5. \(u_\epsilon^{\mathrm{app}}\) 属于有限偏移过程的扩展生成元定义域。

则存在 \(C_{K,N}<\infty\)，使得

\[
\boxed{
\sup_{s\in K}
\|R_\epsilon(s)q(s)-u_0(s)\|_\infty
\le
C_{K,N}\epsilon
\|u_0(s)\|_{\mathcal Y_N}.
}
\tag{5.1}
\]

**证明。**

有限偏移和零偏移过程在各层内部具有相同的微分表达式。因此

\[
(s-\mathcal A_\epsilon)u_\epsilon^{\mathrm{app}}
=
q_0\circ\iota_\epsilon
+
(s-\mathcal A)\eta_\epsilon
\]

在每层内部成立，其中

\[
\mathcal A=D_j\partial_x^2+\mathcal L_N.
\]

由 \(q=(s-\mathcal A_0)u_0\) 以及 (4.3)，

\[
\|q_\epsilon-(s-\mathcal A_\epsilon)u_\epsilon^{\mathrm{app}}\|_\infty
\le
C_{K,N}\epsilon\|u_0\|_{\mathcal Y_N}.
\tag{5.2}
\]

将 \(v=u_\epsilon^{\mathrm{app}}\) 代入 (3.4)，得到

\[
\|R_\epsilon(s)q-u_\epsilon^{\mathrm{app}}\|_\infty
\le
\frac{C_{K,N}\epsilon}{\inf_{z\in K}\Re z}
\|u_0\|_{\mathcal Y_N}.
\]

再利用

\[
\|u_\epsilon^{\mathrm{app}}-u_0\|_\infty
\le C_N\epsilon\|u_0\|_{\mathcal Y_N},
\]

即得 (5.1)。证毕。

## 6. 该定理的适用范围

式 (5.1) 给出一般有限 N 的正则核心误差阶

\[
R_\epsilon(s)q(s)-R_0(s)q(s)=O_K(\epsilon)
\]

并且不依赖两个过程在同一个 C 空间上具有强连续半群。

当前定理针对满足正则性和扩展生成元条件的核心数据。将其推广到整个观测空间，还需要指定适合两种门控拓扑的共同函数空间，并证明相应正则核心在该空间中的稠密性。

因此，当前完成的是概率 resolvent 的核心定量收敛；整个观测空间上的强 resolvent 收敛另列为后续定理。

## 7. 下一项任务

1. 对有限相位型门控，建立有限偏移过程在共同 Hilbert 空间上的 resolvent 稳定性或等价的概率核估计。
2. 对连续年龄 Weibull 门控，完成空间 metric-graph 扩散与年龄 PDMP 的联合正则核心。
3. 确定适合不同门控拓扑的共同观测空间，研究核心稠密性与全空间强 resolvent 收敛。
