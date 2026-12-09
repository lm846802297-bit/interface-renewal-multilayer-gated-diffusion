# 多层随机门控扩散的时间域传播与首次通过统计

**状态：** N=3 的首次通过 Laplace 变换、时间域 CDF/密度、平均首次通过时间及独立 Gillespie 验证已完成。  
**日期：** 2026-12-07  
**对应主项目：** [多层随机门控界面扩散](multilayer-stochastic-gated-interfaces.md)

## 1. 研究目标

在已建立的矩阵值更新理论基础上，研究粒子从初始位置 \(x_0\) 出发，在多个独立 Markov 门控界面控制下首次到达右侧吸收边界的时间分布。

目标量为

\[
T_R=\inf\{t\ge0:X_t=a_{N+1}\},
\]

\[
F_\sigma(t)=\Pr(T_R\le t\mid X_0=x_0,\Sigma_0=\sigma),
\]

以及首次通过密度 \(f_\sigma(t)=F_\sigma'(t)\)。

左侧外边界反射，右侧外边界吸收。门控状态顺序固定为

\[
(CCC,CCO,COC,COO,OCC,OCO,OOC,OOO).
\]

## 2. 后向首次通过方程

定义 Laplace 变换

\[
u_{j,\sigma}(x;s)
=\mathbb E_{x,\sigma}[e^{-sT_R}],
\qquad \Re s>0.
\]

将八个门控状态分量组成列向量 \(u_j(x;s)\)。在第 j 层内满足

\[
\boxed{
D_j u_j''(x;s)+(Q^T-sI)u_j(x;s)=0.
}
\]

外边界条件为

\[
u_1'(a_0;s)=0,\qquad
u_{N+1}(a_{N+1};s)=\mathbf1.
\]

在内部界面 \(a_r\)，有限偏移更新过程的后向重启条件为：

- 若第 r 个门控关闭，左、右到达分别回到原侧：
  \[
  u_\sigma(a_r^-)=u_\sigma(a_r-\epsilon),\qquad
  u_\sigma(a_r^+)=u_\sigma(a_r+\epsilon).
  \]
- 若第 r 个门控开放，按异质扩散权重重新启动：
  \[
  u_\sigma(a_r^-)=u_\sigma(a_r^+)
  =p_{r,-}u_\sigma(a_r-\epsilon)
  +p_{r,+}u_\sigma(a_r+\epsilon),
  \]
  \[
  p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
  \qquad
  p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
  \]

这些条件由界面首次到达时的强 Markov 性质直接得到。取 \(\epsilon\to0\)，得到局部界面条件：

\[
\begin{cases}
u_\sigma'(a_r^-)=u_\sigma'(a_r^+)=0,
&\sigma_r=C,\\[1mm]
u_\sigma(a_r^-)=u_\sigma(a_r^+),\\
D_r u_\sigma'(a_r^-)=D_{r+1}u_\sigma'(a_r^+),
&\sigma_r=O.
\end{cases}
\]

## 3. 从 Laplace 变换得到时间域分布

在初始位置 \(x_0\) 所在层取解，首次通过时间的 Laplace 变换为

\[
\boxed{
\widehat f_\sigma(s)=u_{1,\sigma}(x_0;s).
}
\]

因此

\[
\boxed{
f_\sigma(t)=
\mathcal L^{-1}[\widehat f_\sigma(s)](t),
}
\]

\[
\boxed{
F_\sigma(t)=
\mathcal L^{-1}
\left[\frac{\widehat f_\sigma(s)}s\right](t),
\qquad
S_\sigma(t)=1-F_\sigma(t).
}
\]

数值反演采用固定 Talbot 轮廓，分别使用 24 阶和 32 阶计算。两种阶数在所有测试时间与门控初态下的最大相对差异为：

- 首次通过密度：\(8.84\times10^{-9}\)；
- 首次通过 CDF：\(4.09\times10^{-10}\)。

这给出了时间域反演的数值收敛检查。

## 4. 平均首次通过时间的独立解析求解

令

\[
m_{j,\sigma}(x)=
\mathbb E_{x,\sigma}[T_R].
\]

对 Laplace 变换在 \(s=0\) 处求导，得到 Poisson 型边值问题：

\[
\boxed{
D_jm_j''+Q^Tm_j=-\mathbf1.
}
\]

它采用与极限首次通过问题相同的开放/关闭界面条件，并满足

\[
m_1'(a_0)=0,\qquad
m_{N+1}(a_{N+1})=0.
\]

利用 \(Q^T\mathbf1=0\)，可在每层取显式二次特解，再解一个 \(64\times64\) 复合边界系数系统，直接得到八种初始门控状态的平均首次通过时间。

## 5. N=3 定量结果

模型参数：

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),
\]

\[
(\alpha_1,\alpha_2,\alpha_3)=(1.3,0.6,0.9),
\quad
(\beta_1,\beta_2,\beta_3)=(0.8,1.1,0.4),
\]

\[
x_0=0.1325.
\]

### 5.1 平均首次通过时间

| 初始门控 | \(\mathbb E[T_R]\) |
|---|---:|
| CCC | 6.867389 |
| CCO | 6.303218 |
| COC | 6.628987 |
| COO | 5.787894 |
| OCC | 6.228968 |
| OCO | 5.130344 |
| OOC | 5.624734 |
| OOO | 3.223328 |

当三个门控初态独立服从各自平稳分布时：

\[
\pi_r(C)=\frac{\alpha_r}{\alpha_r+\beta_r},
\qquad
\pi_r(O)=\frac{\beta_r}{\alpha_r+\beta_r},
\]

对应的平均首次通过时间为

\[
\boxed{\mathbb E_\pi[T_R]=6.0105654760.}
\]

初始门控构型对首次通过时间有显著影响。全开放初态 OOO 的平均首次通过时间约为全关闭初态 CCC 的 46.9%。

### 5.2 时间域 CDF

对八种初始门控状态计算了

\[
t\in\{0.1,0.25,0.5,1,2,4,8,12\}
\]

处的首次通过密度和 CDF。全部 CDF 单调递增，全部采样密度为正。完整数值曲线见 [CDF 原生数据](../data/n3_first_passage_cdf.json)。

### 5.3 与独立有限体积时间演化比较

将连续极限后向 BVP 的 Laplace 变换反演结果，与独立有限体积生成矩阵的时间演化比较。最细网格为 \(h=0.003125\)。

- 最大相对密度误差：\(1.442\times10^{-5}\)；
- 最大相对 CDF 误差：\(3.594\times10^{-5}\)；
- CDF 与 survival 的互补关系最大误差：\(1.64\times10^{-6}\)。

有限偏移 \(\epsilon=0.00125\) 的更新过程与有限体积结果的最大相对误差分别为：

- 密度：\(0.8403\%\)；
- CDF：\(1.2017\%\)。

偏移量继续减小时，误差相应下降。

## 6. 首次通过变换与矩阵更新 resolvent 的一致性

令 \(\mathsf R(x,s\mid x_0)\) 为反射左边界、吸收右边界下的矩阵值传播 resolvent。总 survival transform 为

\[
\widehat S(s)=
\int_{a_0}^{a_{N+1}}
\mathbf1^T\mathsf R(x,s\mid x_0)\,dx.
\]

由 \(S(0)=1\) 和 \(f(t)=-S'(t)\) 得

\[
\boxed{
\widehat f(s)=1-s\widehat S(s).
}
\]

在 N=3、\(s=0.7\)、\(\epsilon=0.00125\) 下，直接积分矩阵更新 resolvent 得到的首次通过变换，与独立后向 BVP 的结果比较：

\[
\frac{\|\widehat f_{\rm renewal}-\widehat f_{\rm BVP}\|}
{\|\widehat f_{\rm BVP}\|}
=6.5232\times10^{-13}.
\]

这将首次通过 BVP 与前述矩阵值更新方程直接连接起来。

## 7. 独立 Gillespie 首次通过验证

另行构造离散空间连续时间 Markov 链，采用 Gillespie 算法直接模拟首次到达右侧吸收边界：

- 空间网格 \(h=0.0625\)；
- 八种初始门控状态；
- 每种状态 10,000 条轨迹；
- 总计 80,000 条轨迹；
- 随机种子 20261208。

与同一有限体积 CTMC 的精确时间演化比较：

| 指标 | 结果 |
|---|---:|
| 平均绝对 CDF z-score | 0.6723 |
| 中位绝对 CDF z-score | 0.5635 |
| 落在 2 个标准误以内的 CDF 点 | 97.92% |
| 最大绝对 CDF 差异 | 0.01112 |

八种初始门控状态的 Monte Carlo 平均首次通过时间均落在有限体积精确均值的 0.81 个标准误以内。

这条随机轨迹验证独立检查了首次通过统计及吸收边界实现。

## 8. 源码、结果与 provenance

- [首次通过 Laplace 反演与均值求解器](../code/n3_first_passage.py)
- [更新 resolvent 与首次通过 BVP 恒等式检查](../code/validate_n3_fpt_renewal_identity.py)
- [Gillespie 首次通过模拟器](../code/n3_fpt_mc.cpp)
- [Monte Carlo 分析程序](../code/analyze_n3_fpt_mc.py)
- [首次通过数值摘要](../data/n3_first_passage_summary.json)
- [八种初始门控的 CDF 曲线](../data/n3_first_passage_cdf.json)
- [独立 Monte Carlo 比较](../data/n3_fpt_mc_comparison.json)
- [更新/BVP 恒等式数值结果](../data/n3_fpt_renewal_identity.json)
- [完整运行环境、哈希和复现记录](../provenance/n3_first_passage_provenance.md)

本阶段完成了首次通过 Laplace 变换、时间域 CDF/密度、平均首次通过时间以及独立有限体积和 Gillespie 验证。后续可以在此基础上研究门控速率变化对首次通过分布的定量影响。
