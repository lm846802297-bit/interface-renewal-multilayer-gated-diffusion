# 多层随机门控界面扩散：研究立项与文献边界

**项目状态：** 第一阶段 Markov 门控一般有限 N 理论已合并至 main。第二阶段已建立一般有限 N 半 Markov 年龄扩展更新系统、正则核心概率 resolvent 收敛，以及有限相位型门控的整个 Hilbert 空间强 resolvent 收敛。连续年龄 Weibull 门控的平稳 Hilbert 空间、风险率矩和年龄半群收缩已建立；下一项为联合空间—年龄生成元的核心闭包和有限偏移能量估计。
**文献核对日期：** 2026-12-07  
**工作题目：** *Renewal Theory for Diffusion Across Multiple Stochastically Gated Interfaces*

## 1. 核心研究问题

研究一维分层介质中，多个内部界面分别由独立的开/闭 Markov 门控控制时，单个 Brownian 粒子的完整时变概率传播、界面反复穿越和首次通过统计。

目标是建立一个可计算的矩阵值更新理论，并证明它与相应的联合前向 Kolmogorov 方程等价。

第一阶段以两个内部界面、三个扩散层为显式模型；一般有限个界面的公式同步建立。非 Markov 门控作为第二阶段，不与第一篇论文的核心证明混在一起。

## 2. 原始构想及准确出处

Paul C. Bressloff, “Renewal theory for Brownian motion across a stochastically gated interface,” *Journal of Physics A: Mathematical and Theoretical* **59** (2026), 115001.

- [arXiv:2601.13414](https://arxiv.org/abs/2601.13414)
- [DOI: 10.1088/1751-8121/ae49c9](https://doi.org/10.1088/1751-8121/ae49c9)

该文建立单个内部界面的单粒子更新理论。门控在闭合（反射）和开放（允许通过）之间按两状态 Markov 链切换。作者在讨论部分明确提出：将理论推广到由多个平行界面组成的多层介质；横向快速平衡后可化为一维多个随机门控界面模型；独立门控的 N 个界面产生 2^N 个门控构型，因而需要处理相应的高维状态空间。作者也提出了更一般非 Markov 门控和高效数值/近似方法。

**文献编号校正：** 上述“跨随机门控界面”论文是 JPA 59, 115001。JPA 59, 105003 对应 Bressloff 的另一篇论文 “Renewal theory for Brownian motion with stochastically gated targets”，两篇论文不能混用。

## 3. 已有工作的边界

| 工作 | 已完成内容 | 与本项目的关系 |
|---|---|---|
| Bressloff (2026), *Renewal theory for Brownian motion across a stochastically gated interface* | 单个内部随机门控界面的单粒子更新方程；讨论多界面推广 | 直接原始问题 |
| Bressloff (2026), *Renewal theory for Brownian motion with stochastically gated targets*, [arXiv:2601.01588](https://arxiv.org/abs/2601.01588) | 门控目标的更新理论；有限区间两端可有两个独立门控，形成四种门控构型 | 已处理多个外边界门控；本项目研究内部界面间的反复传输 |
| Bressloff (2023), *Renewal equations for single-particle diffusion in multi-layered media*, [DOI](https://doi.org/10.1137/23M1545835), [arXiv:2301.02895](https://arxiv.org/abs/2301.02895) | 多层介质、多个静态半透界面的更新方程；包括非指数局部时阈值 | 提供分层更新核和局部时方法；界面参数不是独立开/闭 Markov 门控 |
| Bressloff (2016), *Diffusion in cells with stochastically gated gap junctions*, [DOI](https://doi.org/10.1137/15M1045818) | N 个细胞连接的独立 Markov 门控；矩方程和有效通透率 | 已有多门控宏观/矩方程模型；需与单粒子完整传播更新理论区分 |
| Bressloff & Lawley (2016), *Diffusion on a tree with stochastically gated nodes*, [DOI](https://doi.org/10.1088/1751-8113/49/24/245601) | 随机门控节点上的分裂概率与平均首次通过时间 | 已有门控网络的单粒子统计；几何与传播问题不同 |
| Bressloff, Lawley & Murphy (2020), *Effective Permeability of a Gap Junction with Age-Structured Switching*, [DOI](https://doi.org/10.1137/18M1223940) | 单个 gap junction 的 age-structured、非 Markov 门控及有效通透率 | 非 Markov 门控本身已有研究；本项目不将其宣称为新概念 |
| Lawley (2026), *Channel Transport: Gating, Geometry, and Heterogeneous Diffusion*, [arXiv:2603.13918](https://arxiv.org/abs/2603.13918) | 门控、几何和非均匀扩散对通道通量的影响 | 相关的异质扩散先例；研究对象不是多个内部门控界面的完整更新传播 |

### 暂定原创性边界

现有文献分别处理了：

1. 单个内部随机门控界面的单粒子更新理论；
2. 多层介质中多个静态半透界面的更新理论；
3. 多个随机门控节点/间隙连接的宏观矩方程、分裂概率或平均首次通过统计；
4. 两个独立门控外边界的更新理论。

本项目聚焦于它们的交叉问题：

**多个内部界面独立随机切换时，粒子可以在相邻层之间反复穿越；需要同时跟踪粒子所在层、当前界面事件和完整门控构型，并建立其全时变单粒子传播的矩阵值更新方程。**

这是目前从原始论文和相邻工作中识别出的候选空缺。原创性最终判定仍需在完成公式推导后，对引用链和后续论文再作一次针对性核验。

## 4. 基础模型

令有限区间分成 N+1 层：

\[
I_j=(a_{j-1},a_j),\qquad j=1,\ldots,N+1,
\]

其中内部界面为 \(a_1,\ldots,a_N\)，第 j 层扩散系数为 \(D_j>0\)。

第 r 个界面具有独立的两状态 Markov 门控：

\[
C\xrightarrow{\beta_r}O,\qquad
O\xrightarrow{\alpha_r}C.
\]

门控构型为 \(\boldsymbol\sigma\in\{C,O\}^N\)。将第 j 层中所有门控构型的联合概率密度组成列向量 \(\boldsymbol\rho_j(x,t)\)。在层内部，

\[
\partial_t\boldsymbol\rho_j
=D_j\partial_x^2\boldsymbol\rho_j+Q\boldsymbol\rho_j,
\]

其中

\[
Q=\sum_{r=1}^{N}
I_2^{\otimes(r-1)}\otimes Q_r\otimes
I_2^{\otimes(N-r)},
\qquad
Q_r=
\begin{pmatrix}
-\beta_r&\alpha_r\\
\beta_r&-\alpha_r
\end{pmatrix}.
\]

这里采用列概率向量约定。

令 \(P_r^C\) 和 \(P_r^O\) 分别为投影到第 r 个门控闭合和开放构型的对角投影矩阵，定义物理通量 \(J_j=-D_j\partial_x\boldsymbol\rho_j\)。在界面 \(a_r\) 处，候选状态条件为

\[
P_r^C J_r(a_r^-)=0,\qquad
P_r^C J_{r+1}(a_r^+)=0,
\]

\[
P_r^O[\boldsymbol\rho_r(a_r^-)
-\boldsymbol\rho_{r+1}(a_r^+)]=0,
\]

\[
P_r^O[J_r(a_r^-)-J_{r+1}(a_r^+)]=0.
\]

即闭合构型两侧分别反射；开放构型满足密度和通量连续。外边界先取反射条件，以便检查总概率守恒；首次通过问题再改为吸收边界。

## 5. 更新核与完整矩阵值更新方程

在第 j 层内，将所有内界面暂时视为完全吸收边界，构造 killed Brownian propagator 和首次到达核。门控链与层内 Brownian 运动独立，因此 Laplace 域矩阵核由标量核在

\[
M(s)=sI_4-Q
\]

上的解析函数演算得到。

独立两状态门控的 Kronecker-sum 结构给出四个谱移位：

\[
s,\quad s+\lambda_1,\quad s+\lambda_2,\quad
s+\lambda_1+\lambda_2,\qquad
\lambda_r=\alpha_r+\beta_r.
\]

此前写出的 \(h_{j,E}(sI-Q)\) 是层内首次离开核，属于完整更新方程的 building block。现在三层两界面模型的四个重启源点闭合系统已经明确推导，包含界面关闭时回到原侧、开放时按异质扩散权重选择左右侧的规则。

完整公式、三层 Green 矩阵、首次到达变换、矩阵乘法顺序、唯一性证明及零偏移目标 PDE 见：

- [三层两门控的精确矩阵值更新方程](multilayer-stochastic-gated-renewal-equations.md)
- [有限偏移更新代数验证源码](../code/validate_two_gate_renewal.py)
- [有限偏移原生结果](../data/two_gate_renewal_validation.json)
- [独立有限体积 PDE 交叉检查源码](../code/compare_renewal_to_fv.py)
- [有限体积交叉检查原生结果](../data/renewal_fv_comparison.json)
- [完整 provenance](../provenance/two_gate_renewal_provenance.md)

开放界面的异质扩散重启概率为

\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]

该权重由两侧 Green 函数的小偏移展开确定；等扩散系数时恢复 \(p_{r,-}=p_{r,+}=1/2\)。

## 6. 当前定理状态

**定理 A：有限偏移的精确矩阵更新表示。**

三层两门控模型的四个重启源点闭合方程已经明确；一般有限 N 的 \(2N\) 个源点方程也已写出，并按界面排列成块三对角系统。完整向量化维数为 \(2N(2^N)^2\)，行因子化后降为 \(2N2^N\)，配有 \(2^N\) 个右端。N=3 的 384 维与 48 维实现已独立比较至双精度舍入误差。

**定理 B：固定 Laplace 参数下的零偏移 resolvent 收敛。**

已通过有限偏移后向边值问题的非局部边界条件，证明关闭状态的 Neumann 极限条件，以及开放状态的连续性和 Fick 通量匹配。利用目标后向算子的加权耗散恒等式证明极限边值问题唯一，再将有限层 ODE 的边界条件组成有限维系数矩阵，得到对每个固定有限 N：

\[
\max_j\|u_{\epsilon,j}-u_{0,j}\|_{C^1(\overline I_j)}
\le C_{K,N}\epsilon\|g\|_{C^1}
\]

在每个 \(\Re s>0\) 紧集 K 上一致成立。前向伴随 resolvent 对逐层光滑初始密度弱收敛。证明见[精确更新方程与收敛定理](multilayer-stochastic-gated-renewal-equations.md)。

**定理 C：门控状态空间的张量谱分解。**

独立门控生成矩阵的谱投影给出 \(2^N\) 个标量谱移位。该分解与界面方向的块三对角结构共同构成一般有限 N 的解析和计算表示。

## 7. 计算与物理验收

数值验证已覆盖 N=2（三层、两个门控）和 N=3（四层、三个门控）。

**N=2：**

- 四种初始门控状态的总质量均为 \(1/s\)，最大残差 \(5.4\times10^{-14}\)。
- 有限偏移更新解与独立有限体积 resolvent 的最大相对 Frobenius 误差，从 \(\epsilon=0.01\) 时的 \(2.22\%\) 降至 \(\epsilon=0.00125\) 时的 \(0.272\%\)。
- 经验偏移收敛斜率约为 1.009。

**N=3：**

- 完整 384 维系统与约简 48 维系统的最大源矩阵差异小于 \(6.5\times10^{-14}\)。
- 八种初始门控状态的总质量最大残差 \(1.20\times10^{-13}\)，采样 resolvent 元素均为正。
- 独立有限体积网格从 \(h=0.01\) 加密到 \(h=0.00125\)，六个空间探针的最大相对差异降至 \(4.07\times10^{-5}\) 以下。
- renewal 与有限体积 resolvent 的最大相对 Frobenius 误差从 \(3.63\%\) 降至 \(0.441\%\)，经验偏移收敛斜率约为 1.013。
- 独立 Gillespie 模拟对 8 种初始门控状态各运行 5,000 条轨迹；与确定性有限体积 resolvent 的相对 Frobenius 误差为 \(1.7355\%\)，95.51% 的矩阵元素落在 2 个 Monte Carlo 标准误以内。
- 首次通过 CDF/密度和平均首次通过时间已由后向 BVP 与 Talbot 反演得到；极限 BVP 对独立有限体积时间演化的最大相对误差分别为 \(1.44\times10^{-5}\)（密度）和 \(3.59\times10^{-5}\)（CDF）。
- 首次通过变换与积分矩阵 renewal resolvent 的相对差异为 \(6.52\times10^{-13}\)；另有 80,000 条独立 Gillespie 首次通过轨迹，97.92% 的 CDF 检查点落在 2 个标准误以内。
- 慢门控极限已约化为 12 状态的“门控构型 × 非最右连通分量”吸收链；投影恒等式 \(CB=I\)、\(L_{\rm diff}B=0\)、\(CQB=R\) 的残差均低于 \(1.5\times10^{-14}\)。
- 完整有限体积模型的慢时间均值系数和 CDF 均随 \(\gamma\downarrow0\) 收敛到约化链结果；平稳初始门控的慢均值系数为 \(3.5532888956\)。
- 全开放初态的物理均值具有稀有关闭事件修正，推得 \(\lim_{\gamma\downarrow0}\mathbb E_{OOO}[T_R]=4.3519171149\)。

两组独立基准验证了有限偏移更新系统的代数约简、概率守恒、正性及固定频域界面极限的数值一致性；Gillespie 轨迹进一步独立检验了有限体积 switching-diffusion 生成矩阵。完整源码、输入哈希、原生结果和运行环境见对应 provenance 文件。

## 8. 快门控附加探索

快门控局部阻力近似及其多门控模态耦合审查见[快门控专题](multilayer-stochastic-gated-fast-limit.md)。

- 单界面局部边界层给出候选首阶阻力系数 \(\rho_r/\sqrt{\gamma}\)。
- 多个门控界面时，完整张量模态由所有子集 \(S\subseteq\{1,\ldots,N\}\) 构成；界面边界条件会耦合 \(Z_S\) 与 \(Z_{S\cup\{r\}}\)。
- 因此，多个界面的有限 \(\gamma\) 问题不能直接化为彼此独立的精确标量阻力。N=2 完整后向 BVP 已对这一点作了数值核验。
- N=3 完整有限体积计算支持局部阻力近似在所测快门控区间的数值精度；一般有限 \(N\) 的统一余项证明尚未建立。

快门控专题作为附加探索保留，不属于第一阶段精确更新理论的验收条件。

## 9. 固定研究顺序

**第一阶段：** 一般有限 \(N\) 的 Markov 门控精确矩阵值更新理论、行因子化和后向 resolvent 收敛定理，已通过 PR #5 合并到 \`main\`。

**第二阶段：** 多界面半 Markov 门控更新理论。

1. 单界面年龄结构转移核、Brownian 首次到达核组合和指数 Markov 极限：已完成，见[单界面半 Markov 年龄核专题](semimarkov-single-interface-age-kernel.md)。
2. 两个独立半 Markov 门控的联合年龄转移核、共同 Brownian 首次到达核及指数极限：已完成，见[双门控半 Markov 年龄核专题](two-gate-semimarkov-age-kernel.md)。
3. 一般有限 \(N\) 的张量积年龄半群、共同首次到达算子核、\(2N\) 源点算子值块三对角更新系统：已完成，见[一般 N 半 Markov 更新专题](general-n-semimarkov-age-renewal.md)。
4. 固定偏移唯一性及与年龄扩展 switching-diffusion 后向方程等价性：已完成。
5. 一般有限 \(N\) 的零偏移 resolvent 正则核心 \(O(\epsilon)\) 误差定理及全观测空间强收敛：已完成，见[零偏移 resolvent 收敛专题](general-n-semimarkov-resolvent-limit.md)。
6. N=3 年龄核验证程序已建立；独立执行、原生结果 JSON 与 provenance 归档待完成，不作为本轮已验收数值证据。
7. Weibull \(k\ge1\) 与 Erlang 相位门控的年龄投影图域稳定性：已完成，见[投影图域专题](semimarkov-age-projection-graph-domain.md)。
8. 有限相位型零偏移算子的共同 Hilbert 空间、闭形式及稠密核心：已完成。
9. Weibull \(k\ge1\) 年龄 PDMP 与空间 metric-graph 扩散的联合正则核心稠密性、源项到 resolvent 的图范数估计及 \(C^1_x\) 误差升级：待完成；Weibull \(0<k<1\) 的年龄零点奇异图域另行处理。
10. 不依赖共同强连续 C 空间的概率 resolvent 核心收敛定理：已完成，见[概率 resolvent 专题](semimarkov-probabilistic-core-resolvent.md)。
11. 有限相位型有限偏移算子的 Hilbert-resolvent 一致界及整个 Hilbert 空间上的强 resolvent 收敛：已完成，见[有限相位 Hilbert-resolvent 专题](finite-phase-hilbert-resolvent-bound.md)。
12. 连续年龄 Weibull 门控的平稳 Hilbert 空间、风险率矩和年龄半群收缩：已完成，见[Weibull Hilbert 结构专题](weibull-age-hilbert-structure.md)。
13. 联合空间扩散与年龄生成元的共同图域、核心稠密性及有限偏移 Hilbert 能量估计：下一项；Weibull 0<k<1 的年龄零点奇异域另行处理。

无限界面、连续随机介质和其他渐近推广不进入当前两阶段验收。

## 10. 当前结论与待办边界

第一阶段已关闭，所有核心定理、N=2/N=3 验证和归档均已合并到 \`main\`。快门控结果按局部阻力数值近似归档；有限 \(\gamma\) 的多界面精确标量化及一般一致余项定理不列入已完成成果。

第二阶段已建立一般有限 \(N\) 的年龄扩展生成元、张量积年龄半群、共同 Brownian 首次到达算子核和 \(2N\) 源点算子值块三对角更新系统，并证明固定有限偏移下的唯一性及其与年龄扩展后向方程的等价性。正则核心上的 \(O_K(\epsilon)\) 概率 resolvent 误差已建立。有限相位型门控的有限偏移 Hilbert-resolvent 一致界和整个共同 Hilbert 空间上的强 resolvent 收敛已完成。连续年龄 Weibull 门控的平稳年龄 Hilbert 空间、任意有限阶风险率矩和年龄半群收缩已建立。下一项是联合空间扩散—年龄生成元的共同图域与有限偏移能量估计。N=3 的独立数值程序已建立，执行及原生结果/provenance 归档仍待完成。
