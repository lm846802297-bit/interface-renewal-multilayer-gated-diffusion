# 快门控局部阻力近似：多门控模态耦合与数值检验

**状态：** 本文记录快门控下的局部界面阻力近似及其 N=3 数值比较。多界面有限 \(\gamma\) 的精确标量化已撤回；一般有限 \(N\) 的快门控一致余项定理尚未建立。该专题是第一阶段更新理论之外的探索性结果，不作为第一篇论文的核心定理。

## 1. 模型与单界面局部阻力系数

令

\[
\alpha_r=\gamma\bar\alpha_r,\qquad
\beta_r=\gamma\bar\beta_r,\qquad
\lambda_r=\bar\alpha_r+\bar\beta_r.
\]

对单个门控界面，局部快模态的衰减波数为

\[
q_{r,\pm}=\sqrt{\frac{s+\gamma\lambda_r}{D_{r,r+1}}}.
\]

把界面两侧的边界层分别视为局部问题，可得到局部接触阻力近似

\[
\mathcal R_r^{\rm loc}(s,\gamma)
=
\frac{\bar\alpha_r}{\bar\beta_r\sqrt{s+\gamma\lambda_r}}
\left[
\frac{\coth(q_{r,-}L_r^-)}{\sqrt{D_r}}
+
\frac{\chi_r(q_{r,+}L_r^+)}{\sqrt{D_{r+1}}}
\right],
\]

其中 \(\chi_r(z)=\coth z\) 对应远端 Neumann 边界，\(\chi_r(z)=\tanh z\) 对应远端 Dirichlet 边界。

该局部模型的首阶系数为

\[
\boxed{
\rho_r=
\frac{\bar\alpha_r}
{\bar\beta_r\sqrt{\bar\alpha_r+\bar\beta_r}}
\left(
\frac1{\sqrt{D_r}}+\frac1{\sqrt{D_{r+1}}}
\right),
}
\]

从而

\[
\mathcal R_r^{\rm loc}(s,\gamma)
=
\frac{\rho_r}{\sqrt\gamma}
+O_K(\gamma^{-3/2})
\]

对固定紧集 \(K\Subset\{\Re s>0\}\) 成立。这个展开是单界面局部阻力模型的展开；多界面系统中不同门控模态的耦合需要另外处理。

## 2. 多门控的张量模态耦合

对每个门控定义

\[
v_r(C)=\bar\beta_r,\qquad
v_r(O)=-\bar\alpha_r.
\]

独立门控生成元的完整特征模态由所有子集给出：

\[
v_S(\boldsymbol\sigma)=\prod_{r\in S}v_r(\sigma_r),
\qquad S\subseteq\{1,\ldots,N\},
\]

\[
Q_N^T v_S
=
-\left(\sum_{r\in S}\lambda_r\right)v_S.
\]

因此一般解的门控模态展开需要包含全部 \(2^N\) 个子集模态：

\[
u_\gamma(x;s,\boldsymbol\sigma)
=
\sum_{S\subseteq\{1,\ldots,N\}}
v_S(\boldsymbol\sigma)Z_S(x;s,\gamma).
\]

在界面 r，开/闭边界条件会把 \(Z_S\) 与 \(Z_{S\cup\{r\}}\) 联系起来。因此对 \(N\ge2\)，仅保留常数模态和 N 个单门控模态的分解不是完整的有限 \(\gamma\) 解；把多个界面替换为彼此独立的精确标量阻力，也不是有限 \(\gamma\) 下的精确等价。

这项修正不改变单界面局部阻力系数 \(\rho_r\)，但改变了多界面快门控论证所需的证明结构：需要控制不同界面间通过高阶张量模态产生的耦合。

## 3. N=2 完整后向 BVP 的针对性检查

为检验有限 \(\gamma\) 标量化是否精确，直接构造三层、两个门控的完整后向边值问题。完整模型包含 24 个层内常系数 ODE 解系数；在每个界面，对关闭状态施加两侧反射条件，对开放状态施加函数值和扩散通量连续条件。

参数为

\[
(a_0,a_1,a_2,a_3)=(0,1/3,2/3,1),
\]

\[
(D_1,D_2,D_3)=(1,1,1),
\]

\[
\bar\alpha=(1.3,0.6),\qquad
\bar\beta=(0.8,1.1),
\]

\[
s=0.7,\qquad x_0=0.1.
\]

比较完整 24 维 BVP 的平稳门控平均首次通过变换与独立局部阻力传递矩阵近似：

| \(\gamma\) | 完整 BVP | 局部阻力近似 | 绝对差异 |
|---:|---:|---:|---:|
| 1 | 0.3805532327 | 0.3249152929 | 0.0556379397 |
| 4 | 0.5173631760 | 0.5002489252 | 0.0171142508 |
| 16 | 0.6127521505 | 0.6112150071 | 0.0015371434 |
| 64 | 0.6679016453 | 0.6678799814 | \(2.1664\times10^{-5}\) |
| 256 | 0.6986266776 | 0.6986266693 | \(8.2632\times10^{-9}\) |

完整 BVP 线性系统残差最大为 \(2.91\times10^{-11}\)。这直接表明局部阻力传递模型不是多界面有限 \(\gamma\) 的精确标量化；在该基准中，随着门控加快，两者迅速接近。

复现材料：

- [完整 BVP 比较源码](../code/review_fast_gating_modal_coupling.py)
- [原生数值结果](../data/fast_gating_modal_coupling_review.json)
- [运行环境与 SHA-256 provenance](../provenance/fast_gating_modal_coupling_review.md)

## 4. N=3 完整有限体积比较

既有 N=3 计算直接构造空间—门控联合有限体积生成矩阵，并与局部阻力传递矩阵近似比较。对 \(\gamma=256,1024,4096,16384\)，两级网格 Richardson 外推后的最大相对差异分别为

\[
1.75\times10^{-6},\quad
4.72\times10^{-9},\quad
2.62\times10^{-9},\quad
1.70\times10^{-8}.
\]

这些结果支持该局部阻力模型在所测快门控参数区间的数值精度。原有 9 点复 Laplace 扫描中的缩放余项是局部阻力传递模型自身的余项扫描；它不等同于完整多门控模型的统一余项证明。

原生计算、源码和 provenance 保留在：

- [快门控局部阻力计算源码](../code/fast_gating_uniform_remainder.py)
- [N=3 数值摘要](../data/n3_fast_gating_uniform_remainder_summary.json)
- [完整历史原生结果（gzip）](../data/n3_fast_gating_uniform_remainder_results.json.gz)
- [运行环境与 SHA-256 provenance](../provenance/n3_fast_gating_uniform_remainder_provenance.md)

历史原生 JSON 中曾记录“精确标量化”和“一致余项定理”的旧元数据声明；该声明已由本次数学审查修正，后续引用以本专题的修订状态和 N=2 完整 BVP 检查为准。

## 5. 与第一阶段的关系

第一阶段的核心结果是多界面 Markov 门控下的精确矩阵值更新方程、一般有限 \(N\) 的块三对角结构、行因子化以及有限偏移 resolvent 收敛定理。上述快门控局部阻力探索不属于第一阶段验收条件，也不影响该更新理论的完成状态。

多界面快门控的一般一致余项证明保留为独立的后续数学问题；本专题目前只记录局部近似、完整 BVP 对照和 N=3 有限体积证据。
