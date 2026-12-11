# Single-Particle Transport through Multilayer Media with Multiple Stochastic Gates: An Interface Renewal Formulation

## Abstract

We develop an exact Renewal reduction for single-particle diffusion through a heterogeneous one-dimensional medium with \(N\) independently gated interfaces. The central construction stops the particle at the first exit from each layer and replaces the spatially distributed interior unknowns by exactly two restart/source functions per interface. During each random Brownian first-passage interval, the full collection of gates is propagated to the same common stopping time, retaining their joint Markov or semi-Markov state and age information. This yields a finite-\(N\), nearest-neighbour interface Renewal system for arbitrary conservative Markov gates and non-explosive semi-Markov gates. We prove fixed-offset existence and uniqueness of its bounded source solution. For finite-phase-type gates, we establish a uniform Hilbert-space resolvent bound, strong resolvent convergence, and operator-norm resolvent convergence at rate \(O(\sqrt{\epsilon})\) uniformly on compact subsets of the right half-plane. For continuous-age Weibull gates, we derive the invariant stationary-age measure and construct the zero-offset joint spatial-age semigroup. The finite-offset process has a common invariant spatial density for every gate configuration, giving a product invariant measure and an \(L^2\)-contractive interlaced semigroup. After unitary identification of the offset-dependent Hilbert spaces, we prove strong semigroup and strong-resolvent convergence to the zero-offset process. For continuous-age Weibull gates with shape parameters \(k_{r,g}\ge1\), we characterize the full zero-offset generator domain and prove the algebraic spatial-age core theorem. For finite-phase gates, we also establish an identity-embedding resolvent intertwining between the unweighted boundary-value realization and the invariant-space Markov generator, and derive the corresponding singular unitary-conjugate operator. We further prove that, for each fixed \(\epsilon>0\), the finite-offset boundary-value operator generates a positive \(C_0\) semigroup on unweighted \(L^2(dx\otimes\pi)\), using a forward-density estimate for the boundary-reset process. A boundary-matrix sectorial estimate then yields a uniform semigroup bound and compact-time strong semigroup convergence as the offset vanishes. As a further observable-level consequence, all \(N+1\) total layer-occupation transforms follow from the same \(2N\)-source coefficient operator using one common factorization and \(N+1\) contracted right-hand sides. Numerical N=2 and N=3 examples validate the construction against direct space-age finite-volume calculations. A matched-mean exponential control additionally quantifies how non-exponential gate memory changes transient penetration into the deepest layer.

## 1. Introduction

Transport through layered membranes, pore structures, and heterogeneous barriers is governed by the interplay between diffusion within each region and transmission across the interfaces separating them [7]. In many biological and engineered settings, these interfaces are dynamic: ion channels and membrane pores switch between open and closed conformations, gap junctions regulate exchange between neighbouring compartments, and gated entrances control access to confined transport pathways. At the single-particle level, the motion of a diffusing molecule is therefore conditioned on the state of the interface it encounters. When several barriers are arranged in series, the particle's transport depends on the evolving states of all the barriers along its path.

A Markov description assigns constant opening and closing rates to each gate. This approximation is useful when the open and closed residence-time distributions are exponential. Measurements of ion-channel gating, however, have also motivated models with non-exponential residence times and memory-dependent switching [5]. In such cases, the current gate state does not by itself determine the future switching statistics: the time elapsed since the most recent transition must also be retained. This age dependence becomes physically consequential in a multilayer medium. While a particle diffuses across one layer, every interface gate continues to evolve. When the particle first reaches an adjacent interface, the state and age of the entire gate collection must be evaluated at that same random travel time. The resulting transport problem couples spatial first-passage dynamics to the histories of multiple stochastic barriers.

The physical quantities of interest are the single-particle propagator and its Laplace resolvent, from which one can obtain spatial occupation probabilities and passage statistics. A direct formulation carries the joint gate configuration and, for non-exponential switching, the gate ages throughout the spatial domain. For \(N\) independently gated interfaces, the gate configuration already has \(2^N\) possibilities, while the continuous-age description introduces \(N\) additional age coordinates. The central challenge is to calculate the transport propagator while preserving these gate histories and the heterogeneous diffusion within each layer.

Several parts of this problem have been studied separately. For multilayer semipermeable media, Bressloff constructed a single-particle model based on successive reflected Brownian excursions and derived Renewal equations for multiple interfaces [1,2]. In that setting, interface encounters are generated by local-time killing, and the multilayer problem can be organized using transfer matrices. The generalized model also allows non-exponential local-time thresholds. This is a form of memory associated with the accumulated local time at an interface, rather than an age-dependent open/closed gate that continues switching while the particle diffuses elsewhere.

Stochastically gated transport has been studied at the single-interface level and in several multi-gate settings. Bressloff developed a single-particle Renewal description for one stochastically gated interface with a finite restart offset [4]. For a finite interval, a related Renewal construction treats two independently switching Markov gates at the two endpoints [16]. Earlier work examined one-dimensional chains of independently gated gap junctions [13] and single-particle diffusion on trees with stochastically gated nodes [14]. Age-structured switching has also been analysed for a gate at one boundary of a finite interval [3] and for a single internal gap junction [15]. These studies establish the single-interface, multi-gate, and age-structured components in complementary geometries and formulations:

| Prior construction | Established structure | Additional structure developed here |
|---|---|---|
| Multilayer snapping-out Brownian motion [2] | Single-particle Renewal equations across multiple semipermeable interfaces; non-exponential local-time thresholds | Autonomous open/closed gates with residence ages evolving during particle motion |
| Multiple gated gap junctions [13] | A one-dimensional chain of cells with independent Markov gap-junction gates; stochastic concentration and moment equations for effective permeability | A single-particle propagator and an exact interface-source resolvent |
| Diffusion on trees with gated nodes [14] | Single-particle diffusion on a tree with stochastically gated nodes; splitting probabilities and mean first-passage times | A heterogeneous serial-layer geometry with a layer-resolved propagator and semi-Markov gate ages |
| Age-structured switching boundary [3] | Diffusion with an age-structured gate at one endpoint of a finite interval | Multiple independently aged gates at internal interfaces |
| Age-structured gap junction [15] | A single internal gap junction with age-structured switching; effective permeability and a stochastic-PDE representation | Arbitrary finite numbers of internal interfaces and a joint single-particle Renewal system |
| Stochastically gated-interface Renewal theory [4] | Single-particle Renewal construction for one gated interface with a finite restart offset and Markov gate dynamics | Heterogeneous serial layers and the \(2N\)-source nearest-neighbour system for independent semi-Markov gates |
| Two independently gated endpoints [16] | A finite interval with two independent Markov gates at its endpoints; a four-dimensional Renewal system | An arbitrary finite sequence of internal interfaces with heterogeneous diffusivities and semi-Markov gate ages |

The distinction in the first row is between memory in an interface's accumulated Brownian local time, which determines when a reflected excursion is terminated, and the age of an autonomous gate's open or closed residence interval, which continues to evolve while the particle is away from that interface. The two-endpoint Renewal construction [16] treats two independently switching Markov gates in a finite interval, while the multi-gap-junction and tree models [13,14] establish complementary multi-gate transport settings. The age-structured studies [3,15] develop non-exponential gate dynamics for a single boundary or gap junction. Building on these results, the present construction treats an arbitrary finite sequence of heterogeneous internal interfaces, with an independent semi-Markov age process at each gate. It gives the single-particle resolvent through exactly \(2N\) directional source functions paired into a block-tridiagonal interface system.

The problem addressed here is how to construct a finite-interface Renewal representation for a single particle when several independent gates retain their semi-Markov histories throughout the particle's random travel between interfaces. Each gate is propagated to the same Brownian first-passage time. The resulting common-time kernel extends the two-endpoint Markov Renewal system [16] to arbitrary finite \(N\), heterogeneous layer diffusivities, and independent age-dependent switching. The matched-mean exponential comparison in Section 6.5.3 is a further physical application of this framework: it quantifies one consequence of the retained age memory for transient layer penetration.

We therefore consider a particle diffusing through \(N+1\) layers with diffusion coefficients \(D_1,\ldots,D_{N+1}\), separated by \(N\) independently gated interfaces. A closed gate reflects the particle back into the layer from which it arrived. An open gate permits a restart on either side, with probabilities weighted by the diffusion coefficients of the adjacent layers. Each gate follows an alternating Markov or semi-Markov switching process; in the latter case its age is the time elapsed in its current open or closed state. The finite restart offset \(\epsilon\) provides a well-defined post-encounter starting point. The model describes a serial transport pathway in which several dynamic barriers jointly regulate the motion of a single diffusing particle.

The central physical question is how the statistics of particle transport through such a layered system depend on the joint histories of its gates, and how the corresponding propagator can be calculated without resolving the full spatial-age state at every point. In mathematical terms, we ask:

\[
\boxed{\begin{minipage}{0.88\linewidth}
Can the single-particle transport problem in a heterogeneous medium with \(N\) independently gated interfaces and non-exponential switching be represented exactly by a finite system of interface source functions, while retaining the joint gate-age evolution during each random layer-crossing time?
\end{minipage}}
\]

We answer this question by a first-exit Renewal construction. The particle is stopped at the first exit from its current layer, and the exit side determines which neighbouring interface is encountered. The post-encounter dynamics are represented by two restart sources, one on each side of each interface. If \(f_{j,r}(t)\) is the first-hit density for reaching interface \(r\) from layer \(j\), and \(\mathcal T_t^{(N)}\) is the joint transition semigroup of the \(N\) gates, the operator-valued first-hit kernel is
\[
\boxed{
\mathcal K_{j,r}^{(N)}(s)
=\int_0^\infty e^{-st}f_{j,r}(t)\mathcal T_t^{(N)}\,dt .
}
\]
All gates are propagated over the same Brownian first-passage time \(t\). Their independence gives a tensor-product semigroup at each fixed time, while the integration over the common random time retains the correct joint gate-age evolution at the particle's arrival. The resulting Renewal system has exactly \(2N\) source functions. Since a source point adjacent to interface \(r\) lies in one of its two neighbouring layers, it can first exit only through the interfaces bounding that layer. Pairing the two sources at each interface therefore yields a block-tridiagonal system in interface order. The resulting N=3 source geometry is illustrated in Figure 1.

The principal result is the exact finite-offset Renewal representation for arbitrary finite \(N\), for conservative Markov gates and non-explosive semi-Markov gates. It reduces the spatially distributed problem to exactly \(2N\) restart/source functions, with nearest-neighbour interface coupling, while propagating the full joint gate-state and age-state process over the same random Brownian first-passage time. We prove uniqueness of its bounded source solution for every fixed positive offset and \(\operatorname{Re}s>0\). This is the central mathematical contribution: the spatial reduction and the common-stopping-time gate evolution are derived together in a single finite-interface system.

Several supporting results establish the analytical scope and computational utility of this construction. For finite-phase-type gates, we establish a uniform Hilbert-space resolvent bound, strong resolvent convergence, and operator-norm resolvent convergence at rate \(O(\sqrt{\epsilon})\) uniformly on compact subsets of the right half-plane. For continuous-age Weibull gates, we construct the invariant stationary-age measure and the zero-offset joint spatial-age semigroup. For finite offset, a triangularly depleted spatial density is invariant for every fixed gate configuration; its product with the stationary gate-age measure gives a contractive interlaced semigroup. We prove strong semigroup and strong-resolvent convergence after unitary identification of the offset-dependent Hilbert spaces. Integrating the source equations over each observation layer yields all scalar total-occupation transforms from one common source factorization and \(N+1\) contracted right-hand sides. If the complete terminal gate-state/age kernel is required, the same factorization is reused for a basis of terminal states.

The N=2 and N=3 Weibull calculations validate the layer-resolved observables against direct space-age finite-volume evolution and quantify the age-grid sensitivity separately. As an additional physical application, a matched-mean exponential control compares transient deepest-layer occupation for two residence-time laws with equal means. The finite-offset-to-zero-offset semigroup and resolvent limit is established in Section 5.4 after unitary identification of the offset-dependent invariant Hilbert spaces. Section 5.5 characterizes the full zero-offset generator domain for Weibull shapes \(k_{r,g}\ge1\) and proves that the algebraic spatial-age sum has a common core; it also gives the corresponding core in the finite-offset invariant Hilbert space. Section 5.6 relates the unweighted finite-phase boundary-value resolvent to the invariant-space Markov resolvent and computes the singular unitary conjugate.

The interface reduction concerns the spatial degrees of freedom. It replaces the spatially distributed unknowns in the layer interiors by two source functions per interface, while retaining the full joint gate-state and age-state space. Physically, the resolvent records how the probability of finding the particle in each layer depends on the initial particle position and on the initial gate states and ages. The first-hit kernel weighs the distribution of Brownian travel times against the probability that each gate has changed state during that same travel interval. Thus the relative sizes of the layer diffusion times and gate residence times determine the gate configuration sampled at successive interface encounters. In particular, the finite-state gate factor \(2^N\) remains. The reduction therefore provides a structured way to calculate transport through a serial collection of dynamic barriers without discretizing the full spatial interior for every gate-age state.

The remainder of the paper is organized as follows. Section 2 specifies the layered transport model and the gate-dependent restart rules. Section 3 derives the general-\(N\) first-exit Renewal equations and proves their fixed-offset well-posedness. Section 4 develops the finite-state matrix representation and its interface-local structure. Section 5 presents the Hilbert-space framework, including the finite-phase resolvent theorem, the continuous-age interlaced semigroups, the finite-offset strong-limit theorem, the common-core characterization of the joint generator, the relation between the weighted and unweighted finite-offset realizations, and the Hille--Yosida generation theorem on unweighted \(L^2(dx\otimes\pi)\). Section 5.8 proves uniform sectoriality and compact-time strong semigroup convergence on the unweighted finite-phase Hilbert space. Section 5.9 gives the four explicit \(N=2\) boundary matrices and records their independent finite-dimensional verification. Section 6 describes the numerical implementation and compares the two- and three-interface Weibull models with direct space-age finite-volume calculations.

## 2. Model and notation

We consider a tagged Brownian particle moving through a one-dimensional heterogeneous medium composed of \(N+1\) layers,
\[
I_j=(a_{j-1},a_j),\qquad j=1,\ldots,N+1,
\]
with diffusion coefficient \(D_j>0\) in layer \(I_j\). The layers are separated by \(N\) internal interfaces \(a_1<\cdots<a_N\), and the outer boundaries are reflecting. Each internal interface is controlled by an independent gate \(G_r(t)\in\{C,O\}\), where \(C\) denotes the closed (reflecting) state and \(O\) the open (transmitting) state. The gates alternate between their two states according to independent Markov or semi-Markov dynamics. For a semi-Markov gate, the residence-time law depends on the current state and its age is the elapsed time since the last transition. The gate kinetics are autonomous and independent of the Brownian motion. In the Weibull case, the mean residence time in state \(g\in\{C,O\}\) at interface \(r\) is
\[
\mu_{r,g}=\tau_{r,g}\Gamma\!\left(1+\frac{1}{k_{r,g}}\right).
\]
A natural measure of the competition between gate kinetics and diffusion in layer \(j\) is the ratio
\[
\Theta_{r,g}^{(j)}=\frac{\mu_{r,g}}{t_{D,j}},
\qquad
t_{D,j}=\frac{(a_j-a_{j-1})^2}{D_j}.
\]
Values \(\Theta_{r,g}^{(j)}\gg1\) correspond to gate residence times long compared with the layer diffusion time, whereas \(\Theta_{r,g}^{(j)}\ll1\) correspond to frequent switching on that time scale. The first-hit kernel retains this competition without replacing the gate process by an effective constant permeability.

For a finite restart offset \(\epsilon>0\), an encounter with interface \(a_r\) is followed by a restart at one of the two points
\[
z_{r,-}=a_r-\epsilon,\qquad z_{r,+}=a_r+\epsilon.
\]
If the gate is closed, the particle returns to the side from which it arrived. If the gate is open, the restart side is selected according to the diffusion-weighted probabilities
\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\tag{2.1}
\]
Thus the gate state controls whether the encounter produces reflection or interlayer transmission, while the coefficients of the neighbouring layers determine the open-state restart weights. The offset regularizes the post-encounter starting point and separates the first-passage event from the subsequent restart rule.

The diffusivity weighting has a direct interface interpretation. At an open encounter, the particle is restarted a distance \(\epsilon\) from the interface, and the side with larger diffusivity is selected with the larger probability. This weighting balances the two one-sided diffusive responses in the zero-offset limit. To see this, let \(u_-\) and \(u_+\) be smooth resolvent traces on the left and right of an interface \(a_r\). The open-state restart row in Section 5.1 has the expansion
\[
\begin{aligned}
& p_{r,-}\bigl[u_-(a_r^-)-u_-(a_r-\epsilon)\bigr]
+p_{r,+}\bigl[u_+(a_r^+)-u_+(a_r+\epsilon)\bigr]\\
&\qquad=\epsilon\left[
p_{r,-}u_-'(a_r^-)-p_{r,+}u_+'(a_r^+)
\right]+O(\epsilon^2).
\end{aligned}
\]
With the probabilities in (2.1), the leading-order balance as \(\epsilon\downarrow0\) becomes
\[
D_r u_-'(a_r^-)=D_{r+1}u_+'(a_r^+).
\]
Together with the open-state continuity condition, this is continuity of the physical diffusive flux \(J=-D\,\partial_xu\) across the interface. Thus (2.1) assigns restart probability in proportion to the diffusivity on each side precisely so that the finite-offset open-gate rule converges to the standard transmitting-interface condition.

We take
\[
0<\epsilon<\frac12\min_j(a_j-a_{j-1}),
\]
so that both restart points adjacent to every internal interface lie in their respective layers. The joint gate state and age are
\[
(\mathbf g,\mathbf a)\in\{C,O\}^N\times\mathbb R_+^N.
\]
The corresponding joint age generator and stationary measure are introduced in Section 5. Our principal object is the Laplace resolvent of the joint particle-gate process; its spatial marginal determines the Laplace-transformed single-particle propagator.

## 3. General finite-\(N\) interface Renewal representation

### 3.1 Killed-layer kernels

In layer \(I_j\), kill the Brownian motion when it first reaches either adjacent internal interface, retaining reflection at an outer endpoint. Let \(T_j\) be this first exit time and let \(f_{j,r}(y,t)\) be the density that the first exit occurs at adjacent interface \(a_r\), starting from \(y\in I_j\).

Let \(G_j(x,y;s)\) denote the killed Brownian resolvent kernel, including gate-state propagation. In the finite-state Markov case, we use the forward column-generator convention in Sections 3--4. Thus \(Q_N\) is the transpose of the joint backward row generator (denoted \(Q\) in Section 5.1):
\[
Q_N=(Q_N^{\rm back})^{\mathsf T},
\qquad
(e^{Q_Nt})_{\sigma',\sigma}
=\mathbb P(\mathbf G_t=\sigma'\mid\mathbf G_0=\sigma).
\]
This gives matrices whose rows index the final gate state and whose columns index the initial gate state, as in Section 3.2. In this convention,
\[
G_j(x,y;s)=\int_0^\infty e^{-st}p_j(x,t\mid y)e^{Q_Nt}\,dt,
\tag{3.1}
\]
and
\[
F_{j,r}(y;s)=\int_0^\infty e^{-st}f_{j,r}(y,t)e^{Q_Nt}\,dt.
\tag{3.2}
\]
For semi-Markov gates, the operator-valued first-hit kernel is
\[
\boxed{
\mathcal K_{j,r}^{(N)}(y,s)
=\int_0^\infty e^{-st}f_{j,r}(y,t)\mathcal T_t^{(N)}\,dt.
}
\tag{3.3}
\]
Here \(\mathcal T_t^{(N)}\) is the joint age transition kernel acting on bounded measurable functions of the complete gate-state/age vector. Independence of the autonomous gates gives, at each fixed elapsed time,
\[
\mathcal T_t^{(N)}=\bigotimes_{r=1}^N\mathcal T_{r,t}.
\]
The first-hit kernel is understood kernelwise: for bounded measurable \(\varphi\),
\[
(\mathcal K_{j,r}^{(N)}(y,s)\varphi)(\mathbf z)
=\int_0^\infty e^{-st}f_{j,r}(y,t)
\int \varphi(\mathbf z')\,
\mathcal T_t^{(N)}(\mathbf z,d\mathbf z')\,dt.
\]
This integral is absolutely convergent for \(\operatorname{Re}s>0\), since the transition kernels are probability kernels and \(f_{j,r}\) is a first-exit subdensity. Tonelli's theorem applies to nonnegative integrands, and Fubini's theorem applies to bounded complex-valued \(\varphi\). Thus the joint kernel is the expectation of the tensor-product gate transition at the single random Brownian first-hit time. It is not obtained by multiplying separately Laplace-transformed one-gate kernels, which would integrate the gate factors over independent time variables.

The transition measure \(\mathcal T_t^{(N)}(\mathbf z,\cdot)\) may have singular age components. For a gate currently in state \(g\) at age \(a\), the event of no switch over \([0,t]\) contributes an atom at \((g,a+t)\), with mass \(\mathbb P(\tau_{r,g}>a+t\mid \tau_{r,g}>a)\). Formula (3.3) retains this atom and acts directly on bounded measurable observables; no Lebesgue density in the age coordinates is assumed.

### 3.2 Source functions and restart rules

Let \(U_{r,\pm}(x,s)\) denote the full resolvent from restart point \(z_{r,\pm}\) to observation point \(x\). In the finite-state matrix convention, rows index the final gate state and columns the initial gate state. Let \(P_r^C,P_r^O\) be the diagonal projections onto configurations in which gate \(r\) is closed/open. Define
\[
\overline U_r(x,s)=p_{r,-}U_{r,-}(x,s)+p_{r,+}U_{r,+}(x,s),
\tag{3.4}
\]
and
\[
B_{r,\pm}(x,s)
=U_{r,\pm}(x,s)P_r^C+\overline U_r(x,s)P_r^O.
\tag{3.5}
\]
The projections are inserted between the post-hit state and the restarted process; their position in (3.5) follows the stated row-final/column-initial matrix convention. The matrix \(F_{j,r}\) maps the initial gate-state column to the gate-state column at the first hit, while \(U_{r,\pm}\) maps the arrival-state column to the final observation-state row. Thus the chronological composition is \(B_{r,\pm}F_{j,r}\), with the arrival-state projection acting on the right of \(U\).

For comparison, in the backward age-function convention the same chronological composition is written
\[
(\mathcal K_{j,r}^{(N)}\mathcal B_{r,\mathrm{side}}U)(\mathbf z)
=\int_0^\infty e^{-st}f_{j,r}(y,t)
\big(\mathcal T_t^{(N)}[\mathcal B_{r,\mathrm{side}}U]\big)(\mathbf z)\,dt.
\]
For clarity, in the backward age-function convention the restart operator acts on the pair of directional source functions
\[
\mathbf U_r=(U_{r,-},U_{r,+})\in B_b(\mathsf Z_N)^2.
\]
Its two arrival-side versions are
\[
\begin{aligned}
(\mathcal B_{r,-}\mathbf U_r)(\mathbf g,\mathbf a)
={}&\mathbf1_{\{g_r=C\}}U_{r,-}(\mathbf g,\mathbf a)\\
&+\mathbf1_{\{g_r=O\}}
\left[p_{r,-}U_{r,-}(\mathbf g,\mathbf a)
+p_{r,+}U_{r,+}(\mathbf g,\mathbf a)\right],\\
(\mathcal B_{r,+}\mathbf U_r)(\mathbf g,\mathbf a)
={}&\mathbf1_{\{g_r=C\}}U_{r,+}(\mathbf g,\mathbf a)\\
&+\mathbf1_{\{g_r=O\}}
\left[p_{r,-}U_{r,-}(\mathbf g,\mathbf a)
+p_{r,+}U_{r,+}(\mathbf g,\mathbf a)\right].
\end{aligned}
\]
The gate state and age in \((\mathbf g,\mathbf a)\) are those at arrival; the restart itself leaves them unchanged. Thus a closed gate restarts on the arrival side, while an open gate uses the diffusion-weighted mixture of the two restart sides. Here \(\mathcal B\) first applies the restart rule to the arrival-state value, and \(\mathcal K\) propagates the initial age state to the first-hit time. These are forward matrix and backward function representations of the same composition; one must not replace matrices by age operators while retaining the opposite composition order.

For \(r=1,\ldots,N\), first-exit decomposition gives
\[
\boxed{
\begin{aligned}
U_{r,-}(x,s)
={}&G_r(x,z_{r,-};s)
+\mathbf1_{\{r>1\}}B_{r-1,+}(x,s)F_{r,r-1}(z_{r,-};s)\\
&+B_{r,-}(x,s)F_{r,r}(z_{r,-};s),\\[1mm]
U_{r,+}(x,s)
={}&G_{r+1}(x,z_{r,+};s)
+B_{r,+}(x,s)F_{r+1,r}(z_{r,+};s)\\
&+\mathbf1_{\{r<N\}}B_{r+1,-}(x,s)F_{r+1,r+1}(z_{r,+};s).
\end{aligned}
}
\tag{3.6}
\]
A term corresponding to a missing exterior interface is zero. In the semi-Markov setting, use the backward age-function convention and the ordered composition \(\mathcal K_{j,r}^{(N)}\mathcal B_{r,\mathrm{side}}\) displayed above. The forward matrix formula (3.6) is its finite-state matrix representation under the row-final/column-initial convention.

### 3.3 Main theorem

**Theorem 3.1 (Exact finite-offset Renewal representation).**  
Assume:
1. \(N<\infty\), all layer widths are positive, and \(D_j>0\);
2. each gate is an independent conservative Markov or non-explosive semi-Markov process;
3. Brownian motion and the gate processes are independent between interface events;
4. closed and open interface restarts follow the rules in Section 2;
5. \(\operatorname{Re}s>0\).

Then the \(2N\) restart-source functions satisfy (3.6) in the finite-state forward matrix convention. For general semi-Markov gates, the statement is an operator identity on bounded measurable terminal observables. Let
\[
\mathsf X=\bigsqcup_{j=1}^{N+1}I_j,\qquad
\mathsf Z_N=\{C,O\}^N\times\mathbb R_+^N,\qquad
\mathsf E=\mathsf X\times\mathsf Z_N,
\]
and let \(\varphi\in B_b(\mathsf E)\). Define
\[
(R_\epsilon(s)\varphi)(y,\mathbf z)
=\mathbb E_{y,\mathbf z}\!\left[\int_0^\infty e^{-st}
\varphi(X_t,\mathbf Z_t)\,dt\right].
\]
For each interface, collect the two directional restart sources as
\[
\mathbf u_r^\varphi=(u_{r,-}^\varphi,u_{r,+}^\varphi),\qquad
u_{r,\pm}^{\varphi}(\mathbf z;s)
=(R_\epsilon(s)\varphi)(z_{r,\pm},\mathbf z).
\]
and define the killed-layer contribution
\[
g_j^\varphi(y,\mathbf z;s)
=\mathbb E_{y,\mathbf z}\!\left[\int_0^{T_j}e^{-st}
\varphi(X_t,\mathbf Z_t)\,dt\right].
\]
Writing \(\ell(r,-)=r\) and \(\ell(r,+)=r+1\), the backward age-function source equations are
\[
u_{r,\pm}^{\varphi}(\cdot;s)
=g_{\ell(r,\pm)}^\varphi(z_{r,\pm},\cdot;s)
+\sum_{q\in\partial I_{\ell(r,\pm)}}
\mathcal K_{\ell(r,\pm),q}^{(N)}(z_{r,\pm},s)
\mathcal B_{q,\operatorname{side}(\ell(r,\pm),q)}
\mathbf u_q^\varphi(\cdot;s),
\]
For \(y\in I_j\), the corresponding reconstruction is
\[
(R_\epsilon(s)\varphi)(y,\mathbf z)
=g_j^\varphi(y,\mathbf z;s)
+\sum_{r\in\partial I_j}
\left[
\mathcal K_{j,r}^{(N)}(y,s)
\mathcal B_{r,\operatorname{side}(j,r)}
\mathbf u_r^\varphi(\cdot;s)
\right](\mathbf z).
\]
The unique bounded solution therefore determines the resolvent action for every \(\varphi\in B_b(\mathsf E)\). In the finite-state case, choosing terminal-state indicator observables recovers the matrix formulas (3.6) and (3.7). For an initial point \(y\in I_j\),
\[
\boxed{
R_\epsilon(x,y;s)
=G_j(x,y;s)
+\sum_{r\in\partial I_j}
B_{r,\operatorname{side}(j,r)}(x,s)F_{j,r}(y;s),
}
\tag{3.7}
\]
where \(\partial I_j\) is the set of internal interfaces adjacent to layer \(I_j\), and \(\operatorname{side}(j,r)\) is the side from which a particle in layer \(I_j\) reaches interface \(r\).

Pairing the two source points at each interface produces a block-tridiagonal system in interface order.

**Proof.** First, the spatial restart process is non-explosive. Every restart point lies at distance at least \(\epsilon\) from both ends of its current layer, by the assumption \(\epsilon<\frac12\min_j(a_j-a_{j-1})\). There are finitely many layers and restart points. Hence there exist \(\delta>0\) and \(p>0\) such that, conditional on the complete history at any restart, the next Brownian first-exit time exceeds \(\delta\) with probability at least \(p\). The conditional Borel--Cantelli lemma then implies that infinitely many excursions contain infinitely many intervals of length at least \(\delta\); their total duration diverges almost surely. Thus the particle cannot make infinitely many interface restarts in finite physical time. Together with the assumed non-explosion of the autonomous gates, this defines the joint process for all \(t\ge0\).

Stop the particle at the first exit time \(T_j\) from the layer containing its current position. Before \(T_j\), the path contributes the killed-layer Green term. Since the gate processes are autonomous and independent of the Brownian motion, conditional on \(T_j=t\) their joint transition is exactly \(\mathcal T_t^{(N)}=\bigotimes_r\mathcal T_{r,t}\). The arrival gate-state/age vector is therefore obtained by applying this one joint transition at the common time \(t\), followed by the restart rule for the gate encountered at the exit side. Integrating over the first-exit density gives the kernel (3.3) and the ordered source equations (3.6); absolute convergence and the interchange with bounded observables follow from the kernel estimate in Section 3.1. The same stopping-time decomposition for an arbitrary initial point gives (3.7).

A source point \(z_{r,-}\) lies in layer \(I_r\), so its first exit can only be through \(a_{r-1}\) or \(a_r\). The corresponding arrival sources are \(B_{r-1,+}\) and \(B_{r,-}\), respectively. Similarly, \(z_{r,+}\in I_{r+1}\) can exit only through \(a_r\) or \(a_{r+1}\), giving \(B_{r,+}\) and \(B_{r+1,-}\). At an exterior endpoint the reflecting boundary creates no additional restart source. Thus, when the two sources at each interface are grouped together, the only off-diagonal couplings are between adjacent interface pairs; the coefficient matrix is block tridiagonal. The contraction estimate in Theorem 3.2 gives uniqueness of the bounded solution. \(\square\)

### 3.4 Fixed-offset well-posedness

**Theorem 3.2 (Unique bounded source solution).**  
For every fixed admissible \(\epsilon>0\) and \(\operatorname{Re}s=\sigma>0\), the source update operator is a strict contraction on the finite product of bounded source functions. Thus (3.6) has a unique bounded solution represented by its Neumann series.

**Proof.** Each restart point lies strictly inside a bounded layer. The killed Brownian first-exit time \(T_j\) is almost surely positive and finite. Since the gate semigroup and restart rules are contractions in the supremum norm,
\[
\sum_{r\in\partial I_j}
\|\mathcal K_{j,r}^{(N)}(y,s)\|_{\infty\to\infty}
\le \mathbb E_y[e^{-\sigma T_j}]<1.
\tag{3.8}
\]
There are finitely many restart points, so the maximum of their contraction constants is still strictly below one. Consequently,
\[
U=(I-\mathbb A_N^\epsilon(s))^{-1}G
=\sum_{k=0}^\infty(\mathbb A_N^\epsilon(s))^kG
\tag{3.9}
\]
converges in the source-function supremum norm and is the unique bounded solution. \(\square\)

The contraction constant depends on fixed \(\epsilon\) and generally approaches one as \(\epsilon\downarrow0\). The theorem establishes fixed-offset well-posedness; it is not a uniform Hilbert-resolvent estimate.

**Remark 3.2 (Determination of the transition law).**  
Theorem 3.1 determines the Laplace transform of the transition expectation for every bounded measurable terminal observable on the joint particle--gate--age state. Uniqueness of scalar Laplace transforms therefore determines these transition expectations for almost every \(t\), for each initial state and observable; stochastic continuity gives the corresponding equality for every \(t\) on the usual Feller observable class. The age transition measures retain their no-switch atoms throughout this construction.



### 3.5 Layer-integrated resolvent and occupation probabilities

The Renewal representation also gives direct access to layer-resolved transport observables. Fix an observation layer \(I_k\), and define the layer-integrated source operators
\[
\overline U_{r,\pm}^{[k]}(s)
=\int_{I_k}U_{r,\pm}(x,s)\,dx,
\qquad
\overline G_{r,\pm}^{[k]}(s)
=\int_{I_k}G_{\ell(r,\pm)}(x,z_{r,\pm};s)\,dx,
\tag{3.10}
\]
where \(\ell(r,-)=r\) and \(\ell(r,+)=r+1\). Define \(\overline B_{r,\pm}^{[k]}\) from \(\overline U_{r,\pm}^{[k]}\) by the same closed/open restart rule as in (3.5).

The coefficient operators in the source equations (3.6) depend on the restart points and the first-hit kernels, but not on the observation coordinate \(x\). Integration over \(I_k\) therefore commutes with the Renewal source system. In vector notation,
\[
\boxed{
\overline{\mathbf U}^{[k]}(s)
=\overline{\mathbf G}^{[k]}(s)
+\mathbb A_N^\epsilon(s)\overline{\mathbf U}^{[k]}(s),
\qquad
\overline{\mathbf U}^{[k]}(s)
=(I-\mathbb A_N^\epsilon(s))^{-1}
\overline{\mathbf G}^{[k]}(s).
}
\tag{3.11}
\]
Thus the same \(2N\)-source coefficient system used for pointwise resolvent reconstruction yields the layer-integrated sources. Only the right-hand side changes with the observation layer.

The integrated killed-layer Green operator has the probabilistic representation
\[
\boxed{
\overline G_j(y;s)
:=\int_{I_j}G_j(x,y;s)\,dx
=\int_0^\infty e^{-st}S_j(y,t)\mathcal T_t^{(N)}\,dt,
}
\tag{3.12}
\]
where \(S_j(y,t)=\mathbb P_y(T_j>t)\) is the survival probability of Brownian motion before its first exit from layer \(I_j\). Equation (3.12) follows by integrating the killed transition density over the observation coordinate. It separates the probability that the particle remains in its current layer from the joint gate evolution accumulated over the same elapsed time.

For an initial point \(y_0\in I_{j_0}\), the layer-integrated full resolvent is
\[
\boxed{
\mathsf M_k(y_0;s)
=\delta_{k,j_0}\overline G_{j_0}(y_0;s)
+\sum_{r\in\partial I_{j_0}}
\overline B_{r,\operatorname{side}(j_0,r)}^{[k]}(s)
F_{j_0,r}(y_0;s),
}
\tag{3.13}
\]
in the forward matrix convention. In the backward semi-Markov age-function convention, the corresponding products are written in the order \(\mathcal K_{j_0,r}^{(N)}\mathcal B_{r,\operatorname{side}}\), as in Section 3.2.

If \(\rho_0\) is the initial gate-state/age distribution and \(\mathbf 1\) denotes the constant function on the gate-age state space, the Laplace transform of the probability of occupying layer \(I_k\) is
\[
\boxed{
\widehat P_k(s)
=\langle\mathbf 1,\mathsf M_k(y_0;s)\rho_0\rangle
=\int_0^\infty e^{-st}P_k(t)\,dt.
}
\tag{3.14}
\]
The formula applies to deterministic initial gate states and ages by taking \(\rho_0\) to be the corresponding point mass.

**Proposition 3.3 (Layer-integrated Renewal solve for total occupation).**  
Fix an initial gate-state/age distribution \(\rho_0\), and let the final-state observable be the constant function \(\mathbf 1\). For fixed \(\epsilon>0\) and \(\operatorname{Re}s>0\), the scalar layer-occupation transforms
\[
\widehat P_k(s)=\langle\mathbf 1,\mathsf M_k(y_0;s)\rho_0\rangle,
\qquad k=1,\ldots,N+1,
\]
can be computed from the same \(2N\)-source coefficient operator using one contracted right-hand side per observation layer. Hence all \(N+1\) total-occupation transforms require \(N+1\) right-hand sides and one common factorization.

**Proof.** Integrate each equation in (3.6) over \(x\in I_k\). The first-hit kernels and restart projections are independent of \(x\), so the integrated source equations retain the same coefficient operator \(\mathbb A_N^\epsilon(s)\). Fixed-offset uniqueness follows from Theorem 3.2. In the forward matrix convention, write the source equations as \(U_i=G_i+\sum_q U_qR_{iq}\), where \(i,q\) index the \(2N\) restart sources. Define the contracted row sources
\[
V_i^{[k]}(s)=\mathbf 1^T\overline U_i^{[k]}(s).
\]
Since the coefficient matrices act by right multiplication,
\[
V_i^{[k]}=\mathbf 1^T\overline G_i^{[k]}
+\sum_q V_q^{[k]}R_{iq}.
\]
Thus the \(2N\) contracted row sources form one vector-valued right-hand side for the same row-factorized coefficient system. In a \(d\)-state gate discretization this right-hand side has \(2Nd\) scalar entries; it is one solve with the shared factorization, not one scalar unknown. The desired scalar transform is obtained after the solve by pairing the resulting row sources with the fixed initial distribution \(\rho_0\) and the integrated reconstruction formula (3.13). In the backward age-function convention, the corresponding single right-hand side is a \(2N\)-tuple of functions of the initial joint gate-age state, evaluated against \(\rho_0\) after solving. \(\square\)

If the full terminal gate-state/age kernel \(\mathsf M_k(y_0;s)\) is required rather than its total-occupation contraction, the uncontracted source matrices must be reconstructed for a basis of final states. In a finite-dimensional gate-age discretization of dimension \(d\), this requires \(d\) right-hand sides per observation layer. The same factorization is reused for all of them, as in the row-wise reduction of Section 4.


## 4. Finite-state reduction and interface complexity

For finite-state Markov gates, let \(m=2^N\). Each source \(U_i\) is an \(m\times m\) matrix. Its equation has the form
\[
U_i=G_i+\sum_k U_kR_{ik}.
\tag{4.1}
\]
Using column-major vectorization,
\[
\operatorname{vec}(U_iR_{ik})
=(R_{ik}^{T}\otimes I_m)\operatorname{vec}(U_i).
\tag{4.2}
\]
The coefficients can be written explicitly. If source point \(i\) lies in layer \(j_i\), and its first-hit interface set is \(\mathcal N_i\), let \(s(i,r)\in\{-,+\}\) be its arrival side at interface \(r\), and put \(F_{i,r}=F_{j_i,r}(z_i;s)\). Expanding
\[
B_{r,s}=U_{r,s}P_r^C+
(p_{r,-}U_{r,-}+p_{r,+}U_{r,+})P_r^O
\]
gives the right-multiplication coefficients
\[
R_{i,r,s,-}=(\mathbf1_{\{s=-\}}P_r^C+p_{r,-}P_r^O)F_{i,r},
\]
\[
R_{i,r,s,+}=(\mathbf1_{\{s=+\}}P_r^C+p_{r,+}P_r^O)F_{i,r}.
\]
Consequently,
\[
U_i=G_i+\sum_{(r,s)\in\mathcal N_i}
\left(U_{r,-}R_{i,r,s,-}+U_{r,+}R_{i,r,s,+}\right).
\tag{4.3}
\]
For each fixed final-state row, transposition converts this into a \(2Nm\)-dimensional column system with block entries \(\delta_{ik}I_m-R_{ik}^T\). This is the precise row-factorized system used in the complexity count.
The fully vectorized unknown therefore has dimension \(2Nm^2\). Because the source equations act by right multiplication, the final-state rows decouple: each row satisfies the same \(2Nm\times2Nm\) coefficient system with a different right-hand side. Thus one factorization of dimension
\[
\boxed{2Nm=2N\,2^N}
\tag{4.4}
\]
can be reused for \(m=2^N\) right-hand sides. The gate-configuration factor \(2^N\) remains; the reduction removes redundant row coupling in the matrix-valued source representation.

For independent two-state Markov gates, the Kronecker-sum generator also permits spectral evaluation of functions of \(Q_N\). If \(\lambda_r=\alpha_r+\beta_r\) and \(E_r^{(0)},E_r^{(1)}\) are the two spectral projections of gate \(r\), then
\[
h(sI-Q_N)
=\sum_{\mathbf b\in\{0,1\}^N}
h\!\left(s+\sum_{r=1}^N b_r\lambda_r\right)
\bigotimes_{r=1}^N E_r^{(b_r)}.
\tag{4.5}
\]

### 4.1 Relation to spatial transfer matrices

For finite-state Markov gates, the zero-offset resolvent can also be formulated as a matrix-valued spatial boundary-value problem. Let \(u_j(x)\in\mathbb C^m\), \(m=2^N\), be the joint particle--gate resolvent column in layer \(I_j\), using the forward column-generator convention \(Q_N=(Q_N^{\rm back})^{\mathsf T}\). Away from the source point it satisfies
\[
D_j u_j''(x)-(sI_m-Q_N)u_j(x)=0.
\]
Writing the Cauchy data as \(Y_j=(u_j,D_j u_j')^T\), propagation across a homogeneous layer of width \(L_j\) is given by
\[
Y_j(a_j^-)=\mathsf T_j(s)Y_j(a_{j-1}^+),\qquad
\mathsf T_j(s)=
\exp\!\left[
L_j
\begin{pmatrix}
0&D_j^{-1}I_m\\
sI_m-Q_N&0
\end{pmatrix}
\right].
\]
At an open gate configuration, the corresponding components of \(u\) and \(D u'\) are continuous across the interface. At a closed configuration, the corresponding one-sided normal derivatives vanish. These conditions are imposed by the diagonal open/closed configuration projections. A point source adds the usual Cauchy-data jump at its spatial location.

This is the spatial transfer-matrix representation of the finite-state zero-offset boundary-value problem. It propagates \(2m\)-component Cauchy data through the layers and imposes the interface conditions at their boundaries. The Renewal representation instead propagates between the \(2N\) directional restart sources using first-exit kernels and the gate transition over the common random first-exit time. The two are alternative representations of the same finite-state zero-offset resolvent when they use the same generator, interface conditions, and outer boundary conditions; uniqueness of the resolvent identifies their solutions.

For positive restart offset, the interface rule couples traces at \(a_r^\pm\) to values at \(a_r\pm\epsilon\) inside adjacent layers. A spatial transfer implementation must therefore split the layer propagation at these interior restart points and impose the nonlocal restart relations there; it is not the same local interface transfer matrix as in the zero-offset problem. The first-exit Renewal system handles these interior restart relations directly through its source equations.

For continuous-age semi-Markov gates, \(Q_N\) is replaced by an unbounded generator on the joint gate-state/age space. The formal spatial transfer object is then operator-valued and requires a separate domain, functional-calculus, and trace analysis. The finite-source Renewal kernel remains defined directly from the joint age transition kernels under the bounded-kernel assumptions of Section 3.1. The present paper establishes the finite-phase strong-resolvent limit and the continuous-age renewal representation; it does not claim an operator-valued transfer-matrix equivalence theorem for arbitrary continuous-age gates.

## 5. Hilbert-space framework and resolvent convergence

### 5.1 Finite-phase-type gates

For a finite-phase-type gate process, let \(\sigma\) denote the joint phase state, let \(Q\) be its backward generator in the row convention, and let \(\pi_\sigma>0\) be its stationary distribution, so that \(Q\mathbf 1=0\) and \(\pi Q=0\). Let \(\gamma(\sigma)\in\{C,O\}^N\) map each phase state to its physical open/closed gate configuration. The common Hilbert space is
\[
\mathcal H_{\rm ph}
=\bigoplus_{\sigma}\bigoplus_{j=1}^{N+1}
L^2(I_j,\pi_\sigma\,dx).
\tag{5.1}
\]
For a physical configuration \(\mathbf g\), define
\[
V_{\mathbf g}=
\left\{u\in\bigoplus_{j=1}^{N+1}H^1(I_j):
u_j(a_r^-)=u_{j+1}(a_r^+)
\text{ for every }r\text{ with }g_r=O
\right\}.
\tag{5.2}
\]
The direct-sum form domain consists of phase-indexed functions with \(u_\sigma\in V_{\gamma(\sigma)}\) and finite total \(L^2\) norm and energy. The diffusion form is
\[
\mathfrak a_{\rm diff}(u,v)
=\sum_{\sigma}\pi_\sigma
\sum_{j=1}^{N+1}D_j
\int_{I_j}\partial_xu_{\sigma,j}
\overline{\partial_xv_{\sigma,j}}\,dx.
\tag{5.3}
\]
The form is closed and nonnegative on this direct-sum domain and defines a nonpositive self-adjoint diffusion operator. The finite phase generator is a bounded dissipative operator in the stationary phase inner product.

#### Finite-offset generator and its operator domain

For the finite-phase model, the generator acts in the interior of each layer as
\[
(\mathcal A_\epsilon u)_{\sigma,j}
=D_j\partial_x^2u_{\sigma,j}+(Qu)_{\sigma,j},
\qquad x\in I_j.
\]
Its domain consists of phase-indexed edgewise \(H^2\) functions, with reflecting outer conditions
\[
u'_{\sigma,1}(a_0)=u'_{\sigma,N+1}(a_{N+1})=0,
\]
and the following two interface rows for each physical gate state. Write \(P_r^C\) and \(P_r^O\) for the diagonal projections onto phase states with gate \(r\) closed and open, respectively. At interface \(a_r\), the closed-state restart conditions are
\[
P_r^C\bigl[u_r(a_r^-)-u_r(a_r-\epsilon)\bigr]=0,
\qquad
P_r^C\bigl[u_{r+1}(a_r^+)-u_{r+1}(a_r+\epsilon)\bigr]=0.
\]
In the open state, the two boundary rows are continuity and the diffusion-weighted restart condition:
\[
P_r^O\bigl[u_r(a_r^-)-u_{r+1}(a_r^+)\bigr]=0,
\]
\[
P_r^O\left\{
p_{r,-}\bigl[u_r(a_r^-)-u_r(a_r-\epsilon)\bigr]
+p_{r,+}\bigl[u_{r+1}(a_r^+)-u_{r+1}(a_r+\epsilon)\bigr]
\right\}=0.
\]
Here the coefficients \(p_{r,\pm}\) are those in (2.1). These four projected equations comprise two independent boundary conditions in each phase state: two side-specific returns when the gate is closed, and continuity plus the weighted restart average when it is open. They are the generator-domain form of the restart rule in Section 2. The zero-offset domain \(D(\mathcal A_0)\) is obtained as the limit: the closed-state rows become separate Neumann conditions, while the open-state rows become continuity and flux matching.

**Theorem 5.1 (Finite-phase Hilbert-resolvent convergence).**  
For fixed finite \(N\), a finite-state phase-type gate process with strictly positive stationary phase weights, reflecting outer boundaries, and \(D_j>0\), let \(\mathcal A_\epsilon\) denote the finite-offset generator and \(\mathcal A_0\) the zero-offset metric-graph generator plus the phase generator. For every compact \(K\Subset\{s:\operatorname{Re}s>0\}\), there are \(\epsilon_0(K,N,D,Q)>0\) and \(C_{K,N,D,Q}<\infty\) such that
\[
\boxed{
\sup_{0<\epsilon<\epsilon_0}\sup_{s\in K}
\|(s-\mathcal A_\epsilon)^{-1}\|_{\mathcal H_{\rm ph}\to\mathcal H_{\rm ph}}
\le C_{K,N,D,Q}.
}
\tag{5.4}
\]
Moreover, for every \(f\in\mathcal H_{\rm ph}\),
\[
\boxed{
(s-\mathcal A_\epsilon)^{-1}f
\longrightarrow
(s-\mathcal A_0)^{-1}f
\quad\text{in }\mathcal H_{\rm ph}.
}
\tag{5.5}
\]
The same theorem also gives, for every compact \(K\Subset\{\operatorname{Re}s>0\}\), the resolvents satisfy the operator-norm estimate
\[
\sup_{s\in K}
\left\|(s-\mathcal A_\epsilon)^{-1}-(s-\mathcal A_0)^{-1}\right\|_{\mathcal L(\mathcal H_{\rm ph})}
\le C_{K,N,D,Q}\sqrt{\epsilon}
\]
for all sufficiently small positive \(\epsilon\).

The proof uses exact Taylor-integral identities for the finite-offset boundary conditions. These yield \(O(\sqrt\epsilon)\) control of closed-state boundary derivatives and open-state flux defects in terms of second spatial derivatives. Integration by parts, together with dissipativity of the finite phase generator, gives the uniform energy estimate.

#### Proof of the uniform estimate

We use the row-generator convention
\[
Q\mathbf 1=0,\qquad \pi Q=0,
\]
and the stationary phase inner product. It gives
\[
\operatorname{Re}\langle u,Qu\rangle_\pi
=-\frac12\sum_{\sigma,\sigma'}
\pi_\sigma q_{\sigma\sigma'}|u_\sigma-u_{\sigma'}|^2
\le0.
\tag{5.6}
\]

Let
\[
X=\|u\|_{\mathcal H_{\rm ph}},\quad
Y^2=\sum_{\sigma,j}\pi_\sigma D_j\|u_{\sigma,j}'\|_2^2,\quad
Z^2=\sum_{\sigma,j}\pi_\sigma\|u_{\sigma,j}''\|_2^2,
\]
and \(F=\|(s-\mathcal A_\epsilon)u\|_{\mathcal H_{\rm ph}}\). The closed-interface condition gives
\[
u_{\sigma,-}'(a_r^-)
=\frac1\epsilon\int_{a_r-\epsilon}^{a_r}
(x-a_r+\epsilon)u_{\sigma,-}''(x)\,dx,
\]
hence
\[
|u_{\sigma,-}'(a_r^-)|
\le\sqrt{\frac{\epsilon}{3}}\,
\|u_{\sigma,-}''\|_{L^2(a_r-\epsilon,a_r)}.
\tag{5.7}
\]
The corresponding right-side estimate is identical.

At an open interface define
\[
J_{\sigma,r}
=D_r u_{\sigma,-}'(a_r^-)
-D_{r+1}u_{\sigma,+}'(a_r^+).
\]
The weighted restart condition gives
\[
\begin{aligned}
J_{\sigma,r}
=\frac{D_r+D_{r+1}}{\epsilon}\bigg[
&p_{r,-}\int_{a_r-\epsilon}^{a_r}
(x-a_r+\epsilon)u_{\sigma,-}''(x)\,dx\\
+&p_{r,+}\int_{a_r}^{a_r+\epsilon}
(a_r+\epsilon-x)u_{\sigma,+}''(x)\,dx
\bigg],
\end{aligned}
\]
and consequently
\[
|J_{\sigma,r}|
\le C_D\sqrt\epsilon
\left(\|u_{\sigma,-}''\|_2+\|u_{\sigma,+}''\|_2\right).
\tag{5.8}
\]

Integration by parts on each layer produces the closed-state endpoint derivative terms and the open-state common-value/flux-jump terms. The one-dimensional trace inequality, (5.7), and (5.8) imply
\[
|B_\epsilon(u)|\le C_{N,D}\sqrt\epsilon\,(X+Y)Z.
\tag{5.9}
\]
The constant is independent of \(\epsilon\), since \(N\) and the phase space are finite.

Writing \(f=(s-\mathcal A_\epsilon)u\), the differential equation yields
\[
Z\le D_{\min}^{-1}
\left[F+(|s|+\|Q\|)X\right].
\tag{5.10}
\]
The energy identity and phase dissipativity give
\[
\sigma X^2+Y^2
\le XF+C_{N,D}\sqrt\epsilon\,(X+Y)Z,
\qquad \sigma=\operatorname{Re}s.
\tag{5.11}
\]
For \(s\in K\), set \(\sigma_K=\inf_{s\in K}\operatorname{Re}s>0\). Equation (5.10) gives \(Z\le C_K(F+X)\), so the boundary term in (5.11) is bounded by
\[
C_K\sqrt{\epsilon}(X+Y)(F+X)
=C_K\sqrt{\epsilon}XF
+C_K\sqrt{\epsilon}YF
+C_K\sqrt{\epsilon}X^2
+C_K\sqrt{\epsilon}XY.
\]
For any fixed sufficiently small \(\delta>0\), Young's inequality gives
\[
\begin{aligned}
C_K\sqrt{\epsilon}XF
&\le \delta X^2+C_{\delta,K}\epsilon F^2,\\
C_K\sqrt{\epsilon}YF
&\le \delta Y^2+C_{\delta,K}\epsilon F^2,\\
C_K\sqrt{\epsilon}XY
&\le \delta Y^2+C_{\delta,K}\epsilon X^2.
\end{aligned}
\]
The remaining pure term \(C_K\sqrt{\epsilon}X^2\) is absorbed directly into \(\sigma_KX^2\) by choosing \(\epsilon\) sufficiently small. The \(C_{\delta,K}\epsilon X^2\) term from the mixed product is absorbed at the same time. Taking \(2\delta<\frac18\min(\sigma_K,1)\) and then fixing \(\epsilon_0(K,N,D,Q)\) leaves, for example,
\[
\frac{\sigma_K}{2}X^2+\frac12Y^2
\le XF+C_K\epsilon F^2.
\]
The term \(XF\) is then handled by one final Young inequality, yielding
\[
X+Y\le C_{K,N,D,Q}F,
\qquad 0<\epsilon<\epsilon_0,\quad s\in K.
\tag{5.12}
\]

#### Surjectivity and identification of the resolvent

For fixed \(\epsilon>0\), the equation \((s-\mathcal A_\epsilon)u=f\) is a finite system of second-order ODEs coupled through the finite phase matrix \(Q\). There are two integration constants per phase and spatial layer. The reflecting outer conditions and the two interface conditions per interface and phase give a square finite-dimensional boundary system. Estimate (5.12) with \(f=0\) shows that its nullspace is trivial. The boundary matrix is therefore invertible, and variation of constants gives an edgewise \(H^2\) solution for every \(f\in\mathcal H_{\rm ph}\). This proves surjectivity and the uniform resolvent estimate.

For bounded data, the edgewise \(H^2\) solution has bounded continuous edge representatives. Applying the piecewise Itô/Dynkin formula between phase changes and interface hits, the boundary conditions identify the boundary value with the conditional expectation of the restarted value. The interface contributions cancel, while phase transitions contribute \(Qu\). Thus the BVP resolvent agrees with the probabilistic resolvent on bounded data. The equality extends to the common Hilbert space by density and the resolvent bound.

#### Strong and operator-norm resolvent convergence on the full Hilbert space

The zero-offset operator has the edgewise domain
\[
D(\mathcal A_0)=\left\{u:\ u_{\sigma,j}\in H^2(I_j),\quad
u'_{\sigma,1}(a_0)=u'_{\sigma,N+1}(a_{N+1})=0,\quad
\begin{array}{ll}
u'_{\sigma,r}(a_r^-)=u'_{\sigma,r+1}(a_r^+)=0,&\gamma_r(\sigma)=C,\\
u_{\sigma,r}(a_r^-)=u_{\sigma,r+1}(a_r^+),\quad
D_r u'_{\sigma,r}(a_r^-)=D_{r+1}u'_{\sigma,r+1}(a_r^+),&\gamma_r(\sigma)=O,
\end{array}\right\},
\]
where the first subscript on each edge trace denotes the phase state and \(\gamma_r(\sigma)\) is the physical state of gate \(r\) in phase \(\sigma\). The finite phase generator is bounded, so adding it to the edgewise diffusion operator leaves this domain unchanged. The direct-sum diffusion operator is self-adjoint and nonpositive; its bounded dissipative phase perturbation is maximal dissipative. Hence \(s-\mathcal A_0\) is onto for \(\operatorname{Re}s>0\), and its resolvent maps \(\mathcal H_{\rm ph}\) into this edgewise \(H^2\) domain. We use the norm
\[
\|u\|_{\mathcal Y_N}^2=
\sum_\sigma\pi_\sigma\sum_{j=1}^{N+1}\|u_{\sigma,j}\|_{H^2(I_j)}^2,
\]
which is equivalent to the graph norm of \(\mathcal A_0\) for fixed finite \(N\), phase space, and positive diffusivities.

Fix disjoint interface neighborhoods and smooth cutoffs \(\chi_{r,-},\chi_{r,+}\), supported on the left and right sides, with
\[
\chi_{r,\pm}(a_r)=0,\qquad \chi'_{r,\pm}(a_r)=1.
\]
Set
\[
\delta_{r,-}^\epsilon=\chi_{r,-}(a_r)-\chi_{r,-}(a_r-\epsilon),\qquad
\delta_{r,+}^\epsilon=\chi_{r,+}(a_r)-\chi_{r,+}(a_r+\epsilon).
\]
Then \(\delta_{r,-}^\epsilon\asymp\epsilon\) and \(\delta_{r,+}^\epsilon\asymp-\epsilon\). For \(u_0\in D(\mathcal A_0)\), define
\[
\rho_{r,C,-}^\epsilon=P_r^C[u_0(a_r^-)-u_0(a_r-\epsilon)],\qquad
\rho_{r,C,+}^\epsilon=P_r^C[u_0(a_r^+)-u_0(a_r+\epsilon)],
\]
\[
\rho_{r,O}^\epsilon=P_r^O\left\{
p_{r,-}[u_0(a_r^-)-u_0(a_r-\epsilon)]
+p_{r,+}[u_0(a_r^+)-u_0(a_r+\epsilon)]
\right\}.
\]
For the closed-state residuals, the zero-offset Neumann traces remove the first-order Taylor terms. For the open-state residual, the first-order term is
\[
\epsilon\bigl(p_{r,-}u'_{0,-}(a_r^-)-p_{r,+}u'_{0,+}(a_r^+)\bigr)=0,
\]
by the zero-offset flux condition and the definitions of \(p_{r,\pm}\). The integral Taylor remainders obey, by Cauchy--Schwarz,
\[
\left|\int_{a_r-\epsilon}^{a_r}(x-a_r+\epsilon)u''(x)\,dx\right|
\le \frac{\epsilon^{3/2}}{\sqrt3}\|u''\|_{L^2(a_r-\epsilon,a_r)},
\]
with the analogous estimate on the right. Thus
\[
\|\rho_{r,C,-}^\epsilon\|+\|\rho_{r,C,+}^\epsilon\|
+\|\rho_{r,O}^\epsilon\|
\le C\epsilon^{3/2}\|u_0\|_{\mathcal Y_N}.
\tag{5.13}
\]

Define the boundary correction
\[
\eta_{r,-}^\epsilon(x)=\chi_{r,-}(x)\left[
-\frac{\rho_{r,C,-}^\epsilon}{\delta_{r,-}^\epsilon}
-\frac{\rho_{r,O}^\epsilon}{p_{r,-}\delta_{r,-}^\epsilon}
\right],\qquad
\eta_{r,+}^\epsilon(x)=-\chi_{r,+}(x)
\frac{\rho_{r,C,+}^\epsilon}{\delta_{r,+}^\epsilon}.
\tag{5.14}
\]
The residuals lie in complementary closed/open phase subspaces. The cutoffs vanish at the interface, so the open-state continuity row is unchanged; the denominators cancel the two closed-state rows and the open-state weighted restart row exactly. Summing over the disjoint interface neighborhoods gives \(\eta_\epsilon\), and
\[
u_\epsilon^{\rm app}=u_0+\eta_\epsilon\in D(\mathcal A_\epsilon).
\]
Since each residual is \(O(\epsilon^{3/2})\) and each denominator is \(O(\epsilon)\), the correction coefficients are \(O(\sqrt\epsilon)\). The cutoffs have fixed bounded derivatives, so
\[
\|\eta_\epsilon\|_{\mathcal Y_N}
+\|(s-\mathcal A_\epsilon)u_\epsilon^{\rm app}
-(s-\mathcal A_0)u_0\|_{\mathcal H_{\rm ph}}
\le C_{K,N,D,Q}\sqrt\epsilon\,\|u_0\|_{\mathcal Y_N}.
\tag{5.15}
\]
Here the two generators have the same differential expression in the layer interiors; their difference in this comparison is entirely in the boundary domain.

Now take arbitrary \(f\in\mathcal H_{\rm ph}\) and set \(u_0=(s-\mathcal A_0)^{-1}f\). The edgewise \(H^2\) regularity above gives \(u_0\in D(\mathcal A_0)\). The resolvent identity yields
\[
\begin{aligned}
\|(s-\mathcal A_\epsilon)^{-1}f-u_0\|_{\mathcal H_{\rm ph}}
&\le \|(s-\mathcal A_\epsilon)^{-1}\|
\,\|f-(s-\mathcal A_\epsilon)u_\epsilon^{\rm app}\|_{\mathcal H_{\rm ph}}
+\|\eta_\epsilon\|_{\mathcal H_{\rm ph}}\\
&\le C_{K,N,D,Q}\sqrt\epsilon\,\|u_0\|_{\mathcal Y_N}
\longrightarrow0,
\end{aligned}
\]
where we used the uniform estimate (5.12) and (5.15). This proves strong resolvent convergence for every \(f\in\mathcal H_{\rm ph}\) directly on the full edgewise \(H^2\) domain; no separately constructed regular graph core is required.

The same estimate yields an operator-norm rate uniformly on compact subsets of the right half-plane. Since \(\|\cdot\|_{\mathcal Y_N}\) is equivalent to the graph norm of \(\mathcal A_0\), and
\[
\|\mathcal A_0(s-\mathcal A_0)^{-1}f\|
\le |s|\,\|(s-\mathcal A_0)^{-1}f\|+\|f\|,
\]
the dissipative resolvent bound gives
\[
\sup_{s\in K}\|(s-\mathcal A_0)^{-1}\|_{\mathcal H_{\rm ph}\to\mathcal Y_N}
\le C_{K,N,D,Q}
\]
for every compact \(K\subset\{s:\operatorname{Re}s>0\}\). Applying (5.15) to \(u_0=(s-\mathcal A_0)^{-1}f\), followed by the uniform finite-offset resolvent estimate (5.12), gives
\[
\boxed{
\sup_{s\in K}
\left\|(s-\mathcal A_\epsilon)^{-1}-(s-\mathcal A_0)^{-1}\right\|_{\mathcal L(\mathcal H_{\rm ph})}
\le C_{K,N,D,Q}\sqrt{\epsilon}.
}
\tag{5.16}
\]
Thus the finite-phase resolvents converge in operator norm at rate \(O(\sqrt{\epsilon})\) on every such compact set.

### 5.2 Continuous-age Weibull gates

For independent alternating Weibull gates, define the state-specific survival function
\[
\Psi_{r,g}(a)=\exp[-(a/\tau_{r,g})^{k_{r,g}}],
\qquad
\mu_{r,g}=\tau_{r,g}\Gamma(1+1/k_{r,g}).
\tag{5.16}
\]
The invariant state-age density of gate \(r\) is
\[
\pi_{r,g}(a)=\frac{\Psi_{r,g}(a)}{\mu_{r,C}+\mu_{r,O}},
\tag{5.17}
\]
and independence gives the product measure
\[
\Pi_N(d\mathbf g\,d\mathbf a)
=\bigotimes_{r=1}^N\pi_{r,g_r}(a_r)\,da_r.
\tag{5.18}
\]
The natural spatial-age Hilbert space is
\[
\boxed{
\mathcal H_N
=L^2\!\left(
\bigcup_{j=1}^{N+1}I_j
\times\{C,O\}^N\times\mathbb R_+^N,\,
dx\,\Pi_N(d\mathbf g\,d\mathbf a)
\right).
}
\tag{5.19}
\]

The backward age generator is
\[
\begin{aligned}
(\mathcal L_N f)_{\mathbf g}(\mathbf a)
={}&\sum_{r=1}^N\partial_{a_r}f_{\mathbf g}(\mathbf a)\\
&+\sum_{r=1}^N h_{r,g_r}(a_r)
\left[
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)})
-f_{\mathbf g}(\mathbf a)
\right].
\end{aligned}
\tag{5.20}
\]
The age process preserves \(\Pi_N\). Jensen's inequality gives
\[
\boxed{
\|\mathcal T_t^{(N)}\|_{L^2(\Pi_N)\to L^2(\Pi_N)}\le1.
}
\tag{5.21}
\]

For the zero-offset coupled process, the spatial diffusion in each fixed gate configuration is symmetric with respect to Lebesgue measure on the metric graph: open interfaces impose continuity and flux matching, closed interfaces impose separate reflecting conditions, and the outer boundaries are reflecting. The gate-age process preserves \(\Pi_N\) and evolves autonomously. Interlacing the two dynamics therefore preserves the product measure
\[
\boxed{
d\mu_0=dx\,\Pi_N(d\mathbf g\,d\mathbf a).
}
\tag{5.22}
\]
Consequently, the stationary marginal density of the particle position is uniform on the full interval. Writing \(\ell_j=a_j-a_{j-1}\) and \(L_{\rm tot}=\sum_{j=1}^{N+1}\ell_j\), the equilibrium occupation of layer \(j\) is
\[
\boxed{
P_j^{\rm eq}=\frac{\ell_j}{L_{\rm tot}}.
}
\tag{5.23}
\]
Equation (5.22) establishes invariance of the product measure, and (5.23) gives its spatial marginal. The statement is an invariant-measure result. Convergence to this measure from arbitrary initial particle and gate-age states is a separate ergodicity question for the coupled process and is not used in the present analysis.

For a Weibull hazard \(h(a)=k a^{k-1}/\tau^k\), the risk-rate moments satisfy
\[
\int_0^\infty h(a)^p\Psi(a)\,da
=k^{p-1}\tau^{1-p}
\Gamma\!\left(p-\frac{p-1}{k}\right),
\tag{5.24}
\]
whenever the Gamma integral is finite. In particular, every finite risk-rate moment exists for \(k\ge1\).

The weighted \(C_0\) graph-domain projection estimate is also available for \(k\ge1\). With \(w_\eta(\mathbf a)=e^{\eta\sum_ra_r}\), the gate-projection commutator is bounded by
\[
\|[\mathcal L_N,P_r^C]f\|_{\eta,N}
\le M_{r,\eta}\|f\|_{\eta,N},
\qquad
M_{r,\eta}=\max_g\sup_{a\ge0}e^{-\eta a}h_{r,g}(a)<\infty.
\tag{5.25}
\]
This is a weighted \(C_0\) graph-domain result. It is not an \(L^2(\Pi_N)\) joint graph estimate.

#### Hilbert-valued age trace and mixed spatial-age interface trace

Fix one gate \(r\), and write \(\mathscr K_r=L^2(\Pi_{\widehat r})\) for the \(L^2\) space of all other gate coordinates. The single-gate resolvent trace estimate of this section extends by tensorization and Fubini to \(\mathscr K_r\)-valued functions. In particular, for \(v\in D(\mathcal L_r)\) with values in \(\mathscr K_r\),
\[
\left(
\|v_C(0)\|_{\mathscr K_r}^2+
\|v_O(0)\|_{\mathscr K_r}^2
\right)^{1/2}
\le C_{r,\lambda}
\left(
\lambda\|v\|_{L^2(\Pi_N)}
+\|\mathcal L_rv\|_{L^2(\Pi_N)}
\right).
\tag{5.30}
\]
The constant is the scalar two-state resolvent-trace constant; it is unchanged by tensoring with the identity on the remaining gate coordinates.

Now let \(I_j\) be a spatial layer adjacent to interface \(a_r\), and assume
\[
u\in H^1\!\left(I_j;D(\mathcal L_r)\right),
\]
where the Bochner space is equipped with the graph norm
\(\|v\|_{D(\mathcal L_r)}=\|v\|_{L^2(\Pi_N)}+\|\mathcal L_rv\|_{L^2(\Pi_N)}\).
Applying (5.30) to \(u(x,\cdot)\) and to its weak spatial derivative, and then using the one-dimensional vector-valued trace theorem, gives
\[
\begin{aligned}
&\left(
\|u_C(a_r^\pm;\,a_r^{\rm age}=0)\|_{\mathscr K_r}^2+
\|u_O(a_r^\pm;\,a_r^{\rm age}=0)\|_{\mathscr K_r}^2
\right)^{1/2}\\
&\quad\le C_{r,\lambda,j}
\left[
\lambda\|u\|_{H^1(I_j;L^2(\Pi_N))}
+\|\mathcal L_ru\|_{H^1(I_j;L^2(\Pi_N))}
\right].
\end{aligned}
\tag{5.31}
\]
The same estimate holds for either one-sided spatial trace at an internal interface. It controls the age-reset value at the spatial interface in the \(L^2\) space of all remaining gate coordinates.

For \(k_{r,g}\ge1\), the commutator identity
\[
[\mathcal L_r,P_r^C]u
=
\begin{pmatrix}
-h_{r,C}(a_r)u_O(a_r^{\rm age}=0)\\
h_{r,O}(a_r)u_C(a_r^{\rm age}=0)
\end{pmatrix}
\]
and the risk-rate moments give the mixed estimate
\[
\begin{aligned}
&\|[\mathcal L_r,P_r^C]u\|_{L^2(I_j\times\Pi_N)}\\
&\quad\le
C_{r,\lambda}
\left[
\lambda\|u\|_{L^2(I_j\times\Pi_N)}
+\|\mathcal L_ru\|_{L^2(I_j\times\Pi_N)}
\right],
\end{aligned}
\tag{5.32}
\]
while its spatial interface trace satisfies
\[
\begin{aligned}
&\|[\mathcal L_r,P_r^C]u(a_r^\pm)\|_{\mathscr K_r\otimes\mathbb C^2}\\
&\quad\le C_{r,\lambda,j}
\left[
\lambda\|u\|_{H^1(I_j;L^2(\Pi_N))}
+\|\mathcal L_ru\|_{H^1(I_j;L^2(\Pi_N))}
\right].
\end{aligned}
\tag{5.33}
\]
The constants depend on the Weibull parameters through the age-trace and risk-rate moments, and on the fixed layer through the spatial trace constant.

**Scope of the estimate.** Equations (5.31)--(5.33) are mixed graph estimates on the explicit Bochner domain \(H^1(I_j;D(\mathcal L_r))\). They retain the partial generator \(\mathcal L_r\), including its spatial derivative in the interface trace bound. They do not yet bound these terms by the graph norm of the full sum \(A_{\rm diff}+\mathcal L_N\). Establishing that replacement requires the common-domain/core and mixed-regularity estimate discussed in Section 5.3; no joint maximal-dissipativity or continuous-age strong-resolvent conclusion is inferred here.


#### Joint-generator age trace and interface-defect estimate

The preceding estimates retain the partial generator \(\mathcal L_r\). A stronger trace estimate is available for the age-zero trace itself, using the full product generator. Fix \(r\), let \(\mathscr K_r=L^2(\Pi_{\widehat r})\), and write
\[
\mathcal L_{\widehat r}=\sum_{q\ne r}\mathcal L_q
\]
for the generator of the other \(N-1\) gates on \(\mathscr K_r\). Its semigroup \(\mathcal S_{\widehat r}(t)\) is contractive. For \(\lambda>0\), define the maximal accretive operator (generally unbounded)
\[
\mathsf B_{r,\lambda}=\lambda I-\mathcal L_{\widehat r},
\qquad
e^{-a\mathsf B_{r,\lambda}}
=e^{-\lambda a}\mathcal S_{\widehat r}(a).
\]
Here \(-\mathcal L_{\widehat r}\) is maximal accretive because \(\mathcal L_{\widehat r}\) generates a contraction semigroup; the displayed semigroup is therefore well-defined and satisfies
\(\|e^{-a\mathsf B_{r,\lambda}}\|\le e^{-\lambda a}\).
For \(g\in\{C,O\}\), set
\[
\mathsf C_{r,g}(\mathsf B_{r,\lambda})
=\int_0^\infty
\Psi_{r,g}(a)h_{r,g}(a)
e^{-a\mathsf B_{r,\lambda}}\,da,
\qquad
\beta_{r,g}(\lambda)
=\int_0^\infty e^{-\lambda a}
\Psi_{r,g}(a)h_{r,g}(a)\,da.
\]
Then
\[
\|\mathsf C_{r,g}(\mathsf B_{r,\lambda})\|
\le\beta_{r,g}(\lambda)<1.
\]
The strict inequality follows from
\[
\beta_{r,g}(\lambda)
=1-\lambda\int_0^\infty e^{-\lambda a}\Psi_{r,g}(a)\,da.
\]

**Lemma 5.2 (Joint-generator age-zero trace).**  
Let \(\mathcal L_N\) be the generator of the product of the \(N\) independent stationary Weibull gate-age semigroups on \(L^2(\Pi_N)\). For every \(u\in D(\mathcal L_N)\), the age-zero trace of gate \(r\), viewed as a \(\mathscr K_r\)-valued pair, satisfies
\[
\boxed{
\left(
\|u_C(0)\|_{\mathscr K_r}^2+
\|u_O(0)\|_{\mathscr K_r}^2
\right)^{1/2}
\le C_{r,\lambda}^{\rm joint}
\|(\lambda-\mathcal L_N)u\|_{L^2(\Pi_N)}.
}
\tag{5.34}
\]
The trace is first defined on the algebraic tensor core and extends uniquely to \(D(\mathcal L_N)\) in its graph norm.

**Proof.** First take \(u\) in the algebraic tensor core of the product generator. Regard the other \(N-1\) age coordinates as Hilbert-valued coefficients. With
\[
f=(\lambda-\mathcal L_N)u,
\]
the equation in the \(r\)-th age coordinate is
\[
\partial_a u_g-(\mathsf B_{r,\lambda}+h_{r,g}(a))u_g
=-f_g-h_{r,g}(a)u_{\bar g}(0).
\]
The operator-valued integrating factor
\[
\Psi_{r,g}(a)e^{-a\mathsf B_{r,\lambda}}
\]
therefore gives, after integration from zero to infinity,
\[
u_C(0)=I_C+\mathsf C_{r,C}(\mathsf B_{r,\lambda})u_O(0),
\qquad
u_O(0)=I_O+\mathsf C_{r,O}(\mathsf B_{r,\lambda})u_C(0),
\]
where
\[
I_g=\int_0^\infty
\Psi_{r,g}(a)e^{-a\mathsf B_{r,\lambda}}f_g(a)\,da.
\]
Since \(\mathcal S_{\widehat r}\) is contractive, Cauchy--Schwarz yields
\[
\|I_g\|_{\mathscr K_r}
\le
\left[
M_r\int_0^\infty e^{-2\lambda a}\Psi_{r,g}(a)\,da
\right]^{1/2}
\|f_g\|_{L^2(\pi_{r,g};\mathscr K_r)},
\quad M_r=\mu_{r,C}+\mu_{r,O}.
\]
The two-by-two operator system is invertible by a Neumann series because
\[
\|\mathsf C_{r,C}(\mathsf B)\mathsf C_{r,O}(\mathsf B)\|
\le\beta_{r,C}(\lambda)\beta_{r,O}(\lambda)<1.
\]
This proves (5.34) on the algebraic tensor core. The product semigroup is a strongly continuous contraction semigroup and its generator is the graph closure of the sum on this core; hence the estimate extends to \(D(\mathcal L_N)\). The integrating-factor boundary term at infinity vanishes along a sequence by the weighted \(L^2(\Pi_N)\) condition, while the derivative terms are integrable by the same Cauchy--Schwarz estimate. \(\square\)

For \(k_{r,g}\ge1\), the exact commutator identity and the risk-rate moments now give a bound in the **full age-generator graph norm**:
\[
\boxed{
\|[\mathcal L_r,P_r^C]u\|_{L^2(\Pi_N)}
\le C_{r,\lambda}^{\rm com}
\|(\lambda-\mathcal L_N)u\|_{L^2(\Pi_N)},
\qquad u\in D(\mathcal L_N).
}
\tag{5.35}
\]
This strengthens (5.32): it controls the reset commutator by the joint age-generator graph norm, not by the partial graph norm of \(\mathcal L_r\).

The same argument applies to spatially dependent functions in the Bochner domain \(H^m(I_j;D(\mathcal L_N))\), for \(m=1,2\). The joint age-zero trace is a bounded map from \(D(\mathcal L_N)\) to \(\mathscr K_r\), and hence
\[
\|T_r u\|_{H^m(I_j;\mathscr K_r)}
\le C_{r,\lambda}^{\rm joint}
\|u\|_{H^m(I_j;D(\mathcal L_N))}.
\]
The one-dimensional spatial trace theorem then controls both \(T_r u(a_r^\pm)\) and \(\partial_xT_r u(a_r^\pm)\).

**Corollary 5.3 (Interface defect in a joint mixed graph norm).**  
Let \(u\) belong to \(H^2(I_r;D(\mathcal L_N))\oplus H^2(I_{r+1};D(\mathcal L_N))\), and suppose its spatial traces satisfy the gate-projected open/closed interface conditions of \(D(A_{\rm diff})\). Since \(\mathcal L_q\) commutes with the \(r\)-th gate projections and spatial trace for \(q\ne r\), the \(r\)-th interface defect of \(\mathcal L_Nu\) is generated only by \(\mathcal L_ru\):
\[
\mathfrak d_r(\mathcal L_Nu)=\mathfrak d_r(\mathcal L_ru).
\]
More explicitly, on the smooth tensor core, the nonzero defect rows are
\[
\begin{aligned}
P_r^C\partial_x(\mathcal L_Nu)_{-}(a_r)
&=h_{r,C}(a_r^{\rm age})
\,P_r^C\partial_x(T_ru)_O(a_r^-),\\
P_r^C\partial_x(\mathcal L_Nu)_{+}(a_r)
&=h_{r,C}(a_r^{\rm age})
\,P_r^C\partial_x(T_ru)_O(a_r^+),\\
P_r^O\big[(\mathcal L_Nu)_{-}-(\mathcal L_Nu)_{+}\big](a_r)
&=h_{r,O}(a_r^{\rm age})P_r^O
\big[(T_ru)_{C,-}-(T_ru)_{C,+}\big](a_r).
\end{aligned}
\]
The open-state flux defect vanishes because the reset state is closed and its one-sided normal derivatives vanish. Consequently, using
\[
J_{r,g}=\int_0^\infty \pi_{r,g}(a)h_{r,g}(a)^2\,da<\infty,
\]
we obtain
\[
\boxed{
\|\mathfrak d_r(\mathcal L_Nu)\|_{\mathscr K_r\text{-trace}}
\le C_r
\|u\|_{H^2(I_r;D(\mathcal L_N))
\oplus H^2(I_{r+1};D(\mathcal L_N))}.
}
\tag{5.36}
\]
The estimate is a joint **mixed Bochner graph-norm** bound. It is not yet a bound by the graph norm of the full spatial-age operator \(A_{\rm diff}+\mathcal L_N\).

### 5.3 Pathwise interlacing realization of the zero-offset process

For each fixed gate configuration \(\mathbf g\in\{C,O\}^N\), let \(A_{\mathbf g}\) be the spatial diffusion generator on
\[
\mathscr H_x=L^2((a_0,a_{N+1}),dx),
\]
with reflecting outer boundaries and the configuration-dependent interface conditions: a closed interface is reflecting on its two sides, while an open interface imposes continuity and diffusion-flux matching. Each \(A_{\mathbf g}\) is self-adjoint and nonpositive, and its semigroup \(S_{\mathbf g}(t)\) is a conservative Markov contraction on \(\mathscr H_x\).

Let \(Z_t=(\mathbf G_t,\mathbf A_t)\) be the autonomous product Weibull gate-age process with invariant law \(\Pi_N\). Its paths have finitely many gate transitions on every compact time interval almost surely, since each Weibull dwell time is strictly positive and the alternating renewal process is non-explosive. For a path with successive gate configurations \(\mathbf g_0,\ldots,\mathbf g_m\) and transition times \(0<\tau_1<\cdots<\tau_m<t\), define the chronological spatial propagator
\[
\mathcal U_Z(t,0)=
S_{\mathbf g_0}(\tau_1)
S_{\mathbf g_1}(\tau_2-\tau_1)\cdots
S_{\mathbf g_m}(t-\tau_m).
\]
If no gate transition occurs, this is \(S_{\mathbf g_0}(t)\).

For \(F\in\mathcal H_N=L^2(dx\,\Pi_N)\), define
\[
(\mathcal P_tF)(\cdot,z)
=\mathbb E_z\!\left[
\mathcal U_Z(t,0)F(\cdot,Z_t)
\right].
\tag{5.37}
\]

**Proposition 5.4 (Interlaced zero-offset contraction semigroup).**  
The family \((\mathcal P_t)_{t\ge0}\) defined by (5.37) is a strongly continuous contraction semigroup on \(\mathcal H_N\). It preserves the product measure \(dx\,\Pi_N\). Its generator \(\mathcal G\) is maximal dissipative.

**Proof.** The cocycle identity for the chronological propagator and the Markov property of \(Z_t\) give \(\mathcal P_{t+s}=\mathcal P_t\mathcal P_s\). By Jensen's inequality, contraction of every \(S_{\mathbf g}\), and invariance of \(\Pi_N\),
\[
\begin{aligned}
\|\mathcal P_tF\|_{\mathcal H_N}^2
&\le\int\Pi_N(dz)\,
\mathbb E_z\|\mathcal U_Z(t,0)F(\cdot,Z_t)\|_{\mathscr H_x}^2\\
&\le\int\Pi_N(dz)\,
\mathbb E_z\|F(\cdot,Z_t)\|_{\mathscr H_x}^2
=\|F\|_{\mathcal H_N}^2.
\end{aligned}
\]
For strong continuity, first take bounded functions that are continuous in the age variables and lie in a dense spatial subspace. Under the stationary age law, the expected number of gate transitions in \([0,t]\) is
\[
t\Lambda_N,\qquad
\Lambda_N=\sum_{r=1}^N\sum_{g\in\{C,O\}}
\int_0^\infty\pi_{r,g}(a)h_{r,g}(a)\,da
=2\sum_{r=1}^N\frac1{\mu_{r,C}+\mu_{r,O}}.
\]
Hence the probability of at least one gate transition is at most \(t\Lambda_N\). On the no-transition event, strong continuity follows from that of \(S_{\mathbf g}(t)\) and the age-shift semigroup. The transition-event contribution tends to zero for bounded \(F\). Density and the contraction bound extend strong continuity to all of \(\mathcal H_N\). Each spatial semigroup preserves Lebesgue measure, and \(Z_t\) preserves \(\Pi_N\), so integrating (5.37) proves invariance of \(dx\,\Pi_N\). The generator of a strongly continuous contraction semigroup is maximal dissipative. \(\square\)

On the dense test domain
\[
\mathscr D_0=
\left\{
F:\ F_{\mathbf g}(\cdot,\mathbf a)\in D(A_{\mathbf g})
\text{ for a.e. }\mathbf a,\ 
F\text{ is }C^1\text{ in the age variables, and }
A_{\mathbf g}F,\ \mathcal L_NF\in\mathcal H_N
\right\},
\]
with age traces chosen so that the reset terms are well-defined in \(\mathcal H_N\), the generator acts as
\[
(\mathcal GF)_{\mathbf g}
=A_{\mathbf g}F_{\mathbf g}
+\sum_{r=1}^N\partial_{a_r}F_{\mathbf g}
+\sum_{r=1}^Nh_{r,g_r}(a_r)
\left[
F_{\mathbf g^{(r)}}(\cdot,\mathbf a^{(r\to0)})
-F_{\mathbf g}(\cdot,\mathbf a)
\right].
\tag{5.38}
\]
This follows by conditioning over zero or one gate transition during a short time interval and using the generator of \(S_{\mathbf g}\) between transitions. The domain \(\mathscr D_0\) is dense; the present proposition identifies the action of \(\mathcal G\) there. It does not assert that \(\mathscr D_0\), or the algebraic intersection \(D(A_{\rm diff})\cap D(\mathcal L_N)\), is a core for \(\mathcal G\).

The pathwise construction supplies a canonical maximal-dissipative realization of the zero-offset stochastic evolution without requiring the unbounded formal sum to be closed by a direct mixed graph-norm estimate. The killed-age decomposition and reset-gain estimate in Section 5.5 identify its full domain and establish a common core for the spatial-age sum.

#### 5.3.1 Scope of the continuous-age operator result

The formal zero-offset generator is
\[
\mathcal A_0=A_{\rm diff}+\mathcal L_N.
\tag{5.26}
\]
The spatial diffusion form domain depends on the gate configuration, while \(\mathcal L_N\) changes the configuration and resets one age coordinate. Separate dissipativity of the two components does not by itself establish closedness or maximal dissipativity of their sum.

For continuous-age Weibull gates, Proposition 5.4 constructs a canonical zero-offset contraction semigroup by pathwise interlacing of the configuration-dependent spatial diffusion semigroups along the autonomous non-explosive gate-age process. Its generator is maximal dissipative and agrees with the formal expression on the dense test domain stated above. Section 5.4 proves the finite-offset strong semigroup and resolvent limit after unitary identification. Section 5.5 identifies the full zero-offset generator domain and proves that the algebraic spatial-age sum has a common core. The mixed trace and interface-defect estimates (5.30)--(5.36) retain their stated Bochner domains; the core proof uses the no-switch semigroup and the age-zero reset trace instead of replacing them by a full mixed graph estimate.

For \(0<k<1\), the hazard diverges at age zero as \(h(a)\sim c a^{k-1}\). The standard weighted \(C_0\) projection argument fails at that boundary, so this regime requires a separate age-zero trace domain. It is not included in the current Weibull joint-domain result.

### 5.4 Finite-offset pathwise realization and strong convergence

Let \(L_{\rm tot}=a_{N+1}-a_0\) and \(0<\epsilon<\frac12\min_j(a_j-a_{j-1})\). Define
\[
w_\epsilon(x)=
\begin{cases}
|x-a_r|/\epsilon,& |x-a_r|<\epsilon\text{ for some }r,\\
1,&\text{otherwise}.
\end{cases}
\tag{5.39}
\]
The interface neighbourhoods are disjoint and
\(\int w_\epsilon dx=L_{\rm tot}-N\epsilon\). Set
\[
\nu_\epsilon(dx)=\frac{w_\epsilon(x)}{L_{\rm tot}-N\epsilon}\,dx,
\qquad \nu_0(dx)=\frac{dx}{L_{\rm tot}}.
\tag{5.40}
\]

**Lemma 5.5 (Common invariant spatial measure).**
For every fixed gate configuration \(\mathbf g\), the finite-offset boundary-reset diffusion with generator \(A_{\mathbf g,\epsilon}\) preserves \(\nu_\epsilon\).

**Proof.**
Write \(c_\epsilon=(L_{\rm tot}-N\epsilon)^{-1}\). At each interface,
\(w_\epsilon(a_r)=0\),
\(w_\epsilon'(a_r^-)=-\epsilon^{-1}\), and
\(w_\epsilon'(a_r^+)=\epsilon^{-1}\). The derivative jumps at the restart points are both \(-\epsilon^{-1}\). Integration by parts gives
\[
\begin{aligned}
\int A_{\mathbf g,\epsilon}u\,d\nu_\epsilon
=\frac{c_\epsilon}{\epsilon}\sum_r\big[
&D_r u_-(a_r^-)+D_{r+1}u_+(a_r^+)\\
&-D_r u_-(a_r-\epsilon)-D_{r+1}u_+(a_r+\epsilon)
\big].
\end{aligned}
\]
For a closed gate, the two same-side restart conditions cancel the two pairs. For an open gate, continuity gives a common boundary value \(b_r\), and
\(b_r=p_{r,-}u_-(a_r-\epsilon)+p_{r,+}u_+(a_r+\epsilon)\).
The identities \((D_r+D_{r+1})p_{r,-}=D_r\) and
\((D_r+D_{r+1})p_{r,+}=D_{r+1}\) cancel the open-state contribution. Outer terms vanish by reflection. Thus the same measure is invariant for every configuration. \(\square\)

Since each interface removes area \(\epsilon\),
\[
\|\nu_\epsilon-\nu_0\|_{\rm TV}
\le \frac{N\epsilon}{L_{\rm tot}-N\epsilon}\longrightarrow0.
\tag{5.41}
\]
The measure is common to all configurations because the open restart weights are diffusion-weighted.

For fixed \(\mathbf g\), the spatial process is Brownian motion in the current layer, restarted at the prescribed offset points when an internal interface is hit. The restart points form a finite set and are at least \(\epsilon\) from every internal interface, so spatial restarts cannot accumulate in finite time. Let \(S_{\mathbf g,\epsilon}(t)\) be its conservative Markov semigroup. Invariance and Jensen imply contraction on \(L^2(\nu_\epsilon)\).

The complete state is \(Y_t^\epsilon=(X_t^\epsilon,\mathbf G_t,\mathbf A_t)\). A gate switch leaves the particle position unchanged and resets only that gate's age. A spatial restart leaves all gate states and ages unchanged. Brownian and gate strong Markov properties therefore give a conservative strong Markov process.

Define
\[
\mathcal H_\epsilon=L^2(\nu_\epsilon\otimes\Pi_N),\qquad
\mathcal H_0=L^2(\nu_0\otimes\Pi_N).
\]
The latter is (5.19) up to a constant normalization. With
\[
r_\epsilon(x)=\frac{L_{\rm tot}w_\epsilon(x)}{L_{\rm tot}-N\epsilon},
\qquad
(\mathscr J_\epsilon F)(x,z)=r_\epsilon(x)^{1/2}F(x,z),
\tag{5.42}
\]
\(\mathscr J_\epsilon:\mathcal H_\epsilon\to\mathcal H_0\) is unitary and converges strongly to the identity as a multiplier on \(\mathcal H_0\).

**Theorem 5.6 (Finite-offset interlaced semigroup and continuous-age strong limit).**
Interlace the semigroups \(S_{\mathbf g,\epsilon}\) along the same autonomous non-explosive Weibull gate-age paths as in Proposition 5.4, and denote the joint semigroup by \(\mathcal P_t^\epsilon\). Then:
1. \(\mathcal P_t^\epsilon\) is a conservative \(C_0\) Markov semigroup on \(\mathcal H_\epsilon\).
2. \(\nu_\epsilon\otimes\Pi_N\) is invariant, \(\mathcal P_t^\epsilon\) is contractive, and its generator \(\mathcal G_\epsilon\) is maximal dissipative.
3. After unitary identification,
\[
\|\mathscr J_\epsilon\mathcal P_t^\epsilon\mathscr J_\epsilon^{-1}F
-\mathcal P_t^0F\|_{\mathcal H_0}\longrightarrow0
\quad(F\in\mathcal H_0,\ t\ge0).
\tag{5.43}
\]
4. For every \(\lambda>0\),
\[
\mathscr J_\epsilon(\lambda-\mathcal G_\epsilon)^{-1}
\mathscr J_\epsilon^{-1}F
\longrightarrow(\lambda-\mathcal G_0)^{-1}F
\tag{5.44}
\]
strongly in \(\mathcal H_0\), with uniform resolvent norm at most \(\lambda^{-1}\).

**Proof.**
The product invariant measure and contraction follow by interlacing the \(\nu_\epsilon\)-preserving spatial semigroups with the \(\Pi_N\)-preserving gate process and applying Jensen. The stationary total gate-transition rate is
\[
\Lambda_N=2\sum_{r=1}^N(\mu_{r,C}+\mu_{r,O})^{-1},
\]
so the probability of a gate transition in \([0,t]\) is at most \(t\Lambda_N\) under stationary initial ages. The no-transition event and strong continuity of the spatial and age-shift semigroups give the \(C_0\) property on a dense class; contraction extends it to all of \(\mathcal H_\epsilon\). Lumer--Phillips gives maximal dissipativity.

For fixed \(\mathbf g\), Theorem 5.1 with a one-state phase space, \(Q=0\), and stationary weight one gives strong resolvent convergence of \(A_{\mathbf g,\epsilon}\) to \(A_{\mathbf g,0}\) on \(L^2(dx)\). On a dense class of smooth functions supported away from the interfaces, \(\mathscr J_\epsilon^{-1}f\to f\). The probabilistic resolvent agrees with the boundary-value resolvent on bounded data by the Dynkin-formula identification in Theorem 5.1; Proposition 5.9 below extends this to the identity-embedding intertwining on the full unweighted Hilbert space. To control conjugation on the varying resolvent output, use the uniform energy estimate (5.12) from Theorem 5.1 with Q=0: for u_epsilon=(lambda-A_{g,epsilon})^{-1}J_epsilon^{-1}f, both its L2 norm and its piecewise H1 seminorm are uniformly bounded. The one-dimensional Sobolev estimate therefore gives a uniform L-infinity bound on each layer. Since J_epsilon-I is uniformly bounded, differs from a constant O(epsilon) multiplier outside the interface strips, and the strips have total length 2N epsilon, we obtain (J_epsilon-I)u_epsilon -> 0 in L2. Hence the conjugated fixed-configuration resolvents converge on this dense class. The conjugated semigroups are contractions on the common space \(L^2(\nu_0)\); their resolvents are bounded by \(\lambda^{-1}\), so density extends convergence to the whole space. Trotter--Kato gives strong convergence of each conjugated spatial semigroup, locally uniformly on compact time intervals.

Couple all offsets to the same gate-age path. Almost every path has finitely many gate switches on \([0,t]\), so its spatial propagator is a finite product of the fixed-configuration semigroups. The product therefore converges strongly pathwise. Jensen's inequality and dominated convergence, with dominating function \(4\|F(\cdot,Z_t)\|_{L^2(\nu_0)}^2\), give (5.43); stationarity of \(\Pi_N\) makes the bound integrable. Taking Laplace transforms of the contraction semigroups gives (5.44). \(\square\)

The first-exit strong Markov decomposition gives the Renewal system of Section 3. Fixed-offset uniqueness in Theorem 3.2 therefore identifies its resolvent with the finite-offset Renewal resolvent of Theorem 3.1 and Remark 3.2. Section 5.5 identifies the full zero-offset pathwise generator domain and proves that the algebraic spatial-age sum has a common core. It also gives the corresponding core for the finite-offset Markov realization on its invariant Hilbert space. The unweighted finite-phase boundary-value realization remains the separate setting of Theorem 5.1.

### 5.5 Full generator domain and a common core

We identify the generator domain by separating the age evolution before the next gate switch from the gain term produced by a switch.

For a fixed configuration \(\mathbf g\), write
\[
\Pi_{\mathbf g}(d\mathbf a)
=\prod_{r=1}^N\pi_{r,g_r}(a_r)\,da_r,\qquad
\pi_{r,g}(a)=\frac{\Psi_{r,g}(a)}{M_r},\qquad
M_r=\mu_{r,C}+\mu_{r,O}.
\]
The no-switch age semigroup is
\[
(K_{\mathbf g}(t)f)(\mathbf a)
=
\prod_{r=1}^N
\frac{\Psi_{r,g_r}(a_r+t)}{\Psi_{r,g_r}(a_r)}
f(\mathbf a+t\mathbf 1).
\tag{5.45}
\]
It advances every age by the same physical time and weights the path by the probability that no gate switches during that interval. Its generator on the tensor core is
\[
(K_{\mathbf g}f)(\mathbf a)
=
\sum_{r=1}^N
\left[\partial_{a_r}f(\mathbf a)-h_{r,g_r}(a_r)f(\mathbf a)\right].
\tag{5.46}
\]

For one gate, the unitary map
\[
(U_{r,g}f)(a)=\sqrt{\pi_{r,g}(a)}\,f(a)
\]
conjugates the no-switch semigroup to
\[
(U_{r,g}K_{r,g}(t)U_{r,g}^{-1}v)(a)
=
\exp\left[-\frac12\int_a^{a+t}h_{r,g}(s)\,ds\right]v(a+t).
\]
The transformed generator is \(v'-\frac12h_{r,g}v\). For \(k_{r,g}\ge1\), the hazard is locally bounded. A cutoff at large age followed by one-sided mollification shows that \(C_c^\infty([0,\infty))\) is a core. Thus
\[
\mathcal C_{r,g}=U_{r,g}^{-1}C_c^\infty([0,\infty))
\]
is a core for \(K_{r,g}\), and the algebraic tensor product of these one-gate cores is a core for \(K_{\mathbf g}\).

Define the reset-gain operator on the age tensor core by
\[
(B_{\rm age}f)_{\mathbf g}(\mathbf a)
=
\sum_{r=1}^N h_{r,g_r}(a_r)
f_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}),
\qquad
\mathcal L_N=K+B_{\rm age},
\quad K=\bigoplus_{\mathbf g}K_{\mathbf g}.
\]

**Lemma 5.7 (Age-zero trace and reset-gain bound).**
For every \(\lambda>0\),
\[
\|\gamma_{r,\mathbf g}f\|_{L^2(\Pi_{\widehat r})}
\le
\left(
M_r\int_0^\infty e^{-2\lambda a}
\Psi_{r,g_r}(a)\,da
\right)^{1/2}
\|(\lambda-K_{\mathbf g})f\|_{L^2(\Pi_{\mathbf g})}.
\tag{5.47}
\]
Moreover,
\[
J_{r,g}
=
\int_0^\infty h_{r,g}(a)^2\pi_{r,g}(a)\,da
=
\frac{k_{r,g}}{M_r\tau_{r,g}}
\Gamma\left(2-\frac1{k_{r,g}}\right),
\tag{5.48}
\]
and
\[
\|B_{\rm age}(\lambda-K)^{-1}\|
\le C_N\lambda^{-1/2},
\qquad
C_N^2=\frac N2\sum_{r=1}^N M_r\max_{g\in\{C,O\}}J_{r,g}.
\tag{5.49}
\]

**Proof.**
Regard the other \(N-1\) ages as Hilbert-valued coefficients and solve the no-switch resolvent equation in \(a_r\). The integrating factor is \(e^{-\lambda a}\Psi_{r,g_r}(a)\), giving
\[
\gamma_{r,\mathbf g}f
=
\int_0^\infty e^{-\lambda a}
\Psi_{r,g_r}(a)
K_{\widehat r,\mathbf g}(a)
[(\lambda-K_{\mathbf g})f](a)\,da,
\]
where \(K_{\widehat r,\mathbf g}(a)\) is the contraction semigroup of the other ages. Cauchy--Schwarz with \(\pi_{r,g_r}=\Psi_{r,g_r}/M_r\) gives (5.47), first on the tensor core and then on \(D(K_{\mathbf g})\) by graph closure.

Integration over the reset age gives
\[
\|(B_{{\rm age},r}f)\|^2
=
\sum_{\mathbf g}J_{r,g_r}
\|\gamma_{r,\mathbf g^{(r)}}f_{\mathbf g^{(r)}}\|^2.
\]
Combining this with (5.47), using
\(\int_0^\infty e^{-2\lambda a}\Psi_{r,g}(a)\,da\le(2\lambda)^{-1}\),
and applying \(\|\sum_r v_r\|^2\le N\sum_r\|v_r\|^2\), gives (5.49). The same estimate with the spatial factor absent shows that \(K+B_{\rm age}\) is closed on \(D(K)\), has a surjective resolvent for large \(\lambda\), and is dissipative because it agrees on the tensor core with the known age generator. Lumer--Phillips and maximality therefore give
\[
D(\mathcal L_N)=D(K),\qquad
\mathcal L_N=K+B_{\rm age}.
\]
\(\square\)

Now let \(\sharp=0\) denote the zero-offset model on
\(\mathcal H_0=L^2(\nu_0\otimes\Pi_N)\), and let \(\sharp=\epsilon\) denote the finite-offset Markov realization on
\(\mathcal H_\epsilon=L^2(\nu_\epsilon\otimes\Pi_N)\). Write
\(S_{\mathbf g,\sharp}(t)\) for the corresponding fixed-configuration spatial contraction semigroup on \(L^2(\nu_\sharp)\), where
\(\nu_0=dx/L_{\rm tot}\) and \(\nu_\epsilon\) is given by (5.40). Let \(A_{\mathbf g,\sharp}\) be its generator, and define
\[
T_{\mathbf g,\sharp}
=
\operatorname{Gen}\bigl(S_{\mathbf g,\sharp}(t)\otimes K_{\mathbf g}(t)\bigr),
\qquad
T_\sharp=\bigoplus_{\mathbf g}T_{\mathbf g,\sharp}.
\tag{5.50}
\]
The standard tensor-product semigroup theorem states that the generator of \(S(t)\otimes K(t)\) is the closure of \(A\otimes I+I\otimes K\) on the algebraic tensor product of generator cores [6, Sec. 3.7]. It follows that
\[
\mathscr C_{\mathbf g,\sharp}
=
D(A_{\mathbf g,\sharp})\odot
\bigotimes_{r=1}^N\mathcal C_{r,g_r}
\]
is a core for \(T_{\mathbf g,\sharp}\). On this core,
\[
T_\sharp F=\mathscr A_\sharp F+KF,
\qquad
(\mathscr A_\sharp F)_{\mathbf g}=A_{\mathbf g,\sharp}F_{\mathbf g}.
\]
Set \(\mathscr C_\sharp=\bigoplus_{\mathbf g}\mathscr C_{\mathbf g,\sharp}\). The tensor-product construction makes \(\mathscr C_\sharp\) a core for \(T_\sharp\) and for the spatial direct-sum generator \(\mathscr A_\sharp\). To see explicitly that it is a core for \(\mathcal L_N\) as well, choose a common spatial class for all configurations. At zero offset let
\[
\mathcal V_0=\bigoplus_{j=1}^{N+1}C_c^\infty(I_j).
\]
For fixed \(\epsilon>0\), let
\[
\mathcal V_\epsilon
=\bigoplus_{j=1}^{N+1}
C_c^\infty\!\left(I_j\setminus
\{a_r-\epsilon,a_r,a_r+\epsilon:1\le r\le N\}\right).
\]
Each class is dense in its corresponding spatial \(L^2(\nu_\sharp)\) space, since only finitely many points are removed and \(\nu_\sharp\) is absolutely continuous with positive density almost everywhere. Its functions vanish in neighborhoods of every interface and every restart point, so they satisfy all boundary evaluation conditions for every gate configuration. Hence
\(\mathcal V_\sharp\subseteq\bigcap_{\mathbf g}D(A_{\mathbf g,\sharp})\).
Since \(\mathcal C_{\rm age}\) is a core for \(K\), the tensor class
\(\mathcal V_\sharp\odot\mathcal C_{\rm age}\) is a core for \(\mathcal L_N\) and is contained in \(\mathscr C_\sharp\). Thus \(\mathscr C_\sharp\) is a common core for both partial generators and the interlaced generator.

The joint reset-gain operator is
\[
(BF)_{\mathbf g}(\mathbf a)
=
\sum_{r=1}^N h_{r,g_r}(a_r)
F_{\mathbf g^{(r)}}(\mathbf a^{(r\to0)}).
\tag{5.51}
\]
For clarity, the spatial factor in the age-zero trace formula can be displayed explicitly. Fix \(r\), put \(G=(\lambda-T_{\mathbf g,\sharp})F\), and define
\(\iota_{r,t}G(x,\widehat{\mathbf a})=G(x,\widehat{\mathbf a},a_r=t)\).
Evaluating the no-switch resolvent characteristic at \(a_r=0\) gives
\[
\gamma_{r,\mathbf g}F
=\int_0^\infty e^{-\lambda t}\Psi_{r,g_r}(t)
\bigl(S_{\mathbf g,\sharp}(t)\otimes K_{\widehat r,\mathbf g}(t)\bigr)
\iota_{r,t}G\,dt.
\tag{5.52a}
\]
Both factors in this tensor semigroup are contractions: the spatial factor is contractive on \(L^2(\nu_\sharp)\) by invariance of \(\nu_\sharp\), and the remaining-age factor is contractive on \(L^2(\Pi_{\widehat r})\). Since
\(d\Pi_{r,g_r}(t)=\Psi_{r,g_r}(t)\,dt/M_r\), Cauchy--Schwarz gives
\[
\|\gamma_{r,\mathbf g}F\|_{L^2(\nu_\sharp\otimes\Pi_{\widehat r})}
\le
\left(M_r\int_0^\infty e^{-2\lambda t}
\Psi_{r,g_r}(t)\,dt\right)^{1/2}
\|G\|_{L^2(\nu_\sharp\otimes\Pi_{\mathbf g})}.
\tag{5.52b}
\]
The right-hand constant is independent of \(\sharp\), because both spatial semigroups are contractions in their own invariant spaces. Summing over \(r\) exactly as in (5.49) therefore yields the same bound for both offsets. Consequently,
\[
\boxed{
\|B(\lambda-T_\sharp)^{-1}\|
\le C_N\lambda^{-1/2},
}
\tag{5.52}
\]
with the same \(C_N\) as in (5.49), independent of the offset.

**Theorem 5.8 (Full domain and common core of the interlaced generator).**
For \(\sharp=0\), and for the finite-offset Markov realization \(\sharp=\epsilon\) on its invariant Hilbert space \(\mathcal H_\epsilon\),
\[
\boxed{
D(\mathcal G_\sharp)=D(T_\sharp),
\qquad
\mathcal G_\sharp=T_\sharp+B.
}
\tag{5.53}
\]
The class \(\mathscr C_\sharp\) is a core for \(\mathcal G_\sharp\). In particular, at zero offset,
\[
\boxed{
\overline{
\left.(A_{\rm diff}+\mathcal L_N)
\right|_{D(A_{\rm diff})\cap D(\mathcal L_N)}
}
=\mathcal G_0.
}
\tag{5.54}
\]
Thus the algebraic intersection is a core and the closure of the formal spatial-age sum is exactly the pathwise generator.

**Proof.**
Choose \(\lambda\) so large that \(C_N/\sqrt{\lambda}<1\). Equation (5.52) gives
\[
\lambda-T_\sharp-B
=
\left[I-B(\lambda-T_\sharp)^{-1}\right]
(\lambda-T_\sharp),
\]
so \(\lambda-T_\sharp-B\) is onto by a Neumann series. The same estimate makes \(B\) \(T_\sharp\)-bounded with relative bound less than one; hence \(T_\sharp+B\) is closed on \(D(T_\sharp)\), and \(\mathscr C_\sharp\) remains a graph core.

On \(\mathscr C_\sharp\), conditioning on zero or one gate transition gives
\[
\mathcal G_\sharp F
=
\mathscr A_\sharp F+KF+BF
=
(T_\sharp+B)F.
\]
Since \(\mathcal G_\sharp\) is dissipative, \(T_\sharp+B\) is dissipative on its core and therefore on its full domain. The range condition and Lumer--Phillips show that \(T_\sharp+B\) is maximal dissipative. The pathwise generator \(\mathcal G_\sharp\) is also maximal dissipative and extends the closure of its restriction to \(\mathscr C_\sharp\). Maximality gives (5.53).

By Lemma 5.7, \(D(\mathcal L_N)=D(K)\). At each fixed configuration the spatial and no-switch age semigroups commute because they act on different variables. Thus
\[
D(A_{\rm diff})\cap D(\mathcal L_N)\subset D(T_0),
\qquad
T_0F=A_{\rm diff}F+KF
\]
on this intersection. The formal sum therefore agrees with \(\mathcal G_0\) there. Since \(\mathscr C_0\) lies in the algebraic intersection and is a core for \(\mathcal G_0\), the algebraic intersection is itself a core. The finite-offset statement is identical in \(\mathcal H_\epsilon\), with \(A_{\mathbf g,\epsilon}^{(\nu)}\) interpreted as the generator of the Markov semigroup on \(L^2(\nu_\epsilon)\). In particular,
\[
\boxed{
\overline{
\left.(\mathscr A_\epsilon^{(\nu)}+\mathcal L_N)
\right|_{D(\mathscr A_\epsilon^{(\nu)})\cap D(\mathcal L_N)}
}
=\mathcal G_\epsilon.
}
\tag{5.55}
\] \(\square\)

The finite-offset core statement is made in the natural invariant Hilbert space \(\mathcal H_\epsilon\). The finite-phase boundary-value realization on unweighted \(L^2(dx)\) is related to the invariant-space Markov generator by the identity-embedding resolvent intertwining of Proposition 5.9; its unitary conjugate is the singular operator described in Section 5.6. This distinction is used in the fixed-configuration convergence argument: the BVP resolvent is first identified with the Markov resolvent on common bounded data, and the Radon--Nikodym unitary is then applied separately.

### 5.6 Relation between the unweighted boundary-value realization and the invariant-space generator

The finite-phase boundary-value problem in Section 5.1 and the Markov realization in the invariant measure space describe the same transition kernel. Their Hilbert-space realizations are related by two different maps: a bounded dense embedding that preserves the physical function, and a Radon--Nikodym unitary that changes the function and conjugates the operator.

Let
\[
\nu_0(dx)=\frac{dx}{L_{\rm tot}},\qquad
r_\epsilon(x)=\frac{d\nu_\epsilon}{d\nu_0}
=\frac{L_{\rm tot}w_\epsilon(x)}{L_{\rm tot}-N\epsilon}.
\]
For the finite-phase gate process with stationary distribution \(\pi\), set
\[
\mathcal H_{\rm u}=L^2(\nu_0\otimes\pi),\qquad
\mathcal H_{\epsilon,\rm inv}=L^2(\nu_\epsilon\otimes\pi).
\]
The first space is the unweighted space \(\mathcal H_{\rm ph}\) of (5.1), up to a constant normalization. The second is the natural invariant space of the finite-offset Markov process. The product measure is invariant because \(\nu_\epsilon\) is invariant for every frozen gate configuration and \(\pi\) is invariant for the phase process. The joint semigroup is obtained by interlacing the frozen-configuration spatial semigroups along the finite-state phase path. Since \(Q\) is bounded, the phase path has finitely many jumps on compact time intervals. Each spatial factor preserves \(\nu_\epsilon\), and the phase process preserves \(\pi\); Jensen's inequality gives contraction on \(\mathcal H_{\epsilon,\rm inv}\). Strong continuity follows on a dense class from the no-phase-jump event and the strong continuity of the frozen spatial semigroups, then extends by contraction. Thus \(\mathcal G_{\epsilon,\rm inv}\) is the generator of a \(C_0\) contraction semigroup and is maximal dissipative.

Define the identity embedding
\[
I_\epsilon:\mathcal H_{\rm u}\longrightarrow
\mathcal H_{\epsilon,\rm inv},\qquad I_\epsilon f=f.
\]
It is bounded and satisfies
\[
\|I_\epsilon f\|_{\mathcal H_{\epsilon,\rm inv}}^2
=\int r_\epsilon(x)|f(x,\sigma)|^2
\,\nu_0(dx)\pi(d\sigma)
\le \frac{L_{\rm tot}}{L_{\rm tot}-N\epsilon}
\|f\|_{\mathcal H_{\rm u}}^2.
\tag{5.56a}
\]
Its range is dense: for \(f\in\mathcal H_{\epsilon,\rm inv}\), the truncations
\(f_n=f\,\mathbf1_{\{r_\epsilon\ge n^{-1}\}}\) belong to \(\mathcal H_{\rm u}\) and converge to \(f\) in \(\mathcal H_{\epsilon,\rm inv}\). The range is proper. Indeed, a function behaving as
\[
f(x)\sim |x-a_r|^{-1/2}
\]
near one interface, with a compact cutoff, belongs locally to \(L^2(\nu_\epsilon)\) because \(w_\epsilon(x)\sim |x-a_r|/\epsilon\), but it does not belong to \(L^2(dx)\). Thus \(I_\epsilon^{-1}\) is unbounded.

Let \(\mathcal A_\epsilon^{\rm u}\) denote the edgewise-\(H^2\) boundary-value operator of Section 5.1 on \(\mathcal H_{\rm u}\), and let \(\mathcal G_{\epsilon,\rm inv}\) denote the generator of the finite-offset Markov semigroup on \(\mathcal H_{\epsilon,\rm inv}\). Write
\[
R_\epsilon^{\rm u}(s)=(s-\mathcal A_\epsilon^{\rm u})^{-1},
\qquad
R_{\epsilon,\rm inv}(s)=(s-\mathcal G_{\epsilon,\rm inv})^{-1}.
\]

**Proposition 5.9 (Identity-embedding resolvent intertwining).**
For every \(s\) with \(\operatorname{Re}s>0\),
\[
\boxed{
I_\epsilon R_\epsilon^{\rm u}(s)
=
R_{\epsilon,\rm inv}(s)I_\epsilon.
}
\tag{5.57}
\]

**Proof.**
For bounded phase-indexed data, the Dynkin-formula identification in Theorem 5.1 identifies the boundary-value resolvent with the probabilistic resolvent of the same finite-offset process. The latter is the resolvent of \(\mathcal G_{\epsilon,\rm inv}\). Hence (5.57) holds on bounded data. Bounded functions are dense in \(\mathcal H_{\rm u}\); Theorem 5.1 gives boundedness of \(R_\epsilon^{\rm u}(s)\), the contraction-semigroup resolvent satisfies
\[
\|R_{\epsilon,\rm inv}(s)\|
\le(\operatorname{Re}s)^{-1},
\]
and \(I_\epsilon\) is bounded. The identity therefore extends to all of \(\mathcal H_{\rm u}\). \(\square\)

An equivalent domain statement is
\[
\boxed{
D(\mathcal A_\epsilon^{\rm u})
=
\left\{
f\in\mathcal H_{\rm u}:
I_\epsilon f\in D(\mathcal G_{\epsilon,\rm inv}),\
\mathcal G_{\epsilon,\rm inv}I_\epsilon f
\in I_\epsilon\mathcal H_{\rm u}
\right\},
}
\tag{5.58}
\]
with
\[
I_\epsilon\mathcal A_\epsilon^{\rm u}f
=\mathcal G_{\epsilon,\rm inv}I_\epsilon f.
\]
Thus the unweighted boundary-value operator is the restriction of the invariant-space generator transported through the identity embedding, with both the state and its generator image required to lie in the embedded unweighted space. This is an intertwining relation, not a bounded similarity.

We now compute the distinct unitary conjugation. Set
\[
m_\epsilon(x)=r_\epsilon(x)^{1/2},\qquad
(J_\epsilon F)(x,\sigma)=m_\epsilon(x)F(x,\sigma).
\]
Then \(J_\epsilon:\mathcal H_{\epsilon,\rm inv}\to\mathcal H_{\rm u}\) is unitary. Define
\[
\widetilde{\mathcal G}_\epsilon
=J_\epsilon\mathcal G_{\epsilon,\rm inv}J_\epsilon^{-1},
\qquad
D(\widetilde{\mathcal G}_\epsilon)
=J_\epsilon D(\mathcal G_{\epsilon,\rm inv}).
\]
The phase generator \(Q\) commutes with \(J_\epsilon\), because \(m_\epsilon\) is independent of the phase state. For \(V=m_\epsilon u\) with \(u\) in the classical edgewise-\(H^2\) boundary-value domain (which is embedded in \(D(\mathcal G_{\epsilon,\rm inv})\) by Proposition 5.9), write
\[
\theta_\epsilon(x)=\frac{m_\epsilon'(x)}{m_\epsilon(x)}.
\]
In the interior of each smooth piece,
\[
\boxed{
(\widetilde{\mathcal G}_\epsilon V)_{\sigma,j}
=
D_j\left[
V_{\sigma,j}''
-2\theta_\epsilon V_{\sigma,j}'
+\bigl(\theta_\epsilon^2-\theta_\epsilon'\bigr)V_{\sigma,j}
\right]
+(QV)_{\sigma,j}.
}
\tag{5.59}
\]
Outside the interface strips, \(m_\epsilon\) is constant and the spatial expression is \(D_jV''\). In the left and right strips adjacent to \(a_r\), respectively,
\[
\begin{aligned}
D_j^{-1}(\widetilde{\mathcal G}_\epsilon-Q)V
&=V''+\frac{1}{a_r-x}V'
+\frac{3}{4(a_r-x)^2}V,
&&a_r-\epsilon<x<a_r,\\
D_j^{-1}(\widetilde{\mathcal G}_\epsilon-Q)V
&=V''-\frac{1}{x-a_r}V'
+\frac{3}{4(x-a_r)^2}V,
&&a_r<x<a_r+\epsilon.
\end{aligned}
\tag{5.60}
\]
These expressions are understood on the transformed domain; the singular terms combine to \(m_\epsilon D_j(m_\epsilon^{-1}V)''\), which is the \(L^2\) image of the original spatial generator.

The transformed boundary conditions are most naturally expressed through weighted traces
\[
\gamma_{r,-}V=\lim_{x\uparrow a_r}\frac{V(x)}{m_\epsilon(x)},
\qquad
\gamma_{r,+}V=\lim_{x\downarrow a_r}\frac{V(x)}{m_\epsilon(x)},
\]
on this classical image of the edgewise-H2 domain. Put
\[
m_*=\sqrt{\frac{L_{\rm tot}}{L_{\rm tot}-N\epsilon}}
=m_\epsilon(a_r-\epsilon)
=m_\epsilon(a_r+\epsilon).
\]
The ordinary traces satisfy \(V(a_r^-)=V(a_r^+)=0\), while the gate-dependent information is retained by \(\gamma_{r,\pm}V\). The closed-state rows become
\[
P_r^C\left[\gamma_{r,-}V-m_*^{-1}V(a_r-\epsilon)\right]=0,
\qquad
P_r^C\left[\gamma_{r,+}V-m_*^{-1}V(a_r+\epsilon)\right]=0.
\tag{5.61}
\]
The open-state rows become
\[
P_r^O(\gamma_{r,-}V-\gamma_{r,+}V)=0,
\tag{5.62}
\]
\[
P_r^O\left\{
p_{r,-}\left[\gamma_{r,-}V-m_*^{-1}V(a_r-\epsilon)\right]
+p_{r,+}\left[\gamma_{r,+}V-m_*^{-1}V(a_r+\epsilon)\right]
\right\}=0.
\tag{5.63}
\]
At each restart point \(b=a_r-\epsilon\) or \(b=a_r+\epsilon\), \(m_\epsilon\) is continuous and its logarithmic derivative has jump \(-1/(2\epsilon)\). Since \(u=m_\epsilon^{-1}V\) is \(H^2\) across that interior point, the transformed function satisfies
\[
\boxed{
V'(b^+)-V'(b^-)
=-\frac{1}{2\epsilon}V(b).
}
\tag{5.64}
\]
The reflecting outer conditions are unchanged because \(m_\epsilon\) is constant near the outer endpoints. At a fixed interface, the closed-state rows are atomic pure-jump Feller--Wentzell conditions on the two separate sides, while the open-state row corresponds to the atomic jump measure \(p_{r,-}\delta_{a_r-\epsilon}+p_{r,+}\delta_{a_r+\epsilon}\) at the glued interface. The one-interface pure-jump Feller--Wentzell case and its semigroup on a boundary-compatible subspace of bounded continuous functions are treated in [7, Sec. 5]. The Hilbert-space intertwining and unitary-conjugation results above identify the corresponding \(L^2\) realizations for the present finite-interface model.

Equations (5.59)--(5.64) give the action and trace conditions of the unitary conjugate on the image of the classical edgewise-\(H^2\) boundary-value domain. The full transformed domain is \(J_\epsilon D(\mathcal G_{\epsilon,\rm inv})\), obtained by graph closure in the conjugated operator norm. These formulas show why the unitary conjugate is not the unweighted boundary-value operator of Section 5.1: the former has singular drift and potential terms, weighted interface traces, and derivative jumps at the restart points, whereas the latter has the original second-derivative expression and ordinary edgewise-\(H^2\) boundary rows.

Finally, the unweighted boundary-value operator has its own graph core. Let \(\Gamma_\epsilon\) be the finite-dimensional trace map collecting the reflecting outer rows and all projected finite-offset interface rows in Section 5.1. Its domain is
\[
D(\mathcal A_\epsilon^{\rm u})
=
\ker\Gamma_\epsilon
\subset
\bigoplus_{\sigma,j}H^2(I_j).
\]
Since \(Q\) is bounded and \(D_j>0\), the graph norm of \(\mathcal A_\epsilon^{\rm u}\) is equivalent to the direct-sum \(H^2\) norm. The trace map is continuous in that norm. Smooth edgewise functions are dense in the direct-sum \(H^2\) space; correcting their finitely many trace residuals with smooth functions whose trace vectors span the range of \(\Gamma_\epsilon\) proves that
\[
\boxed{
\mathscr D_\epsilon^{\rm u}
=
\left\{
u_{\sigma,j}\in C^\infty(\overline I_j):
\Gamma_\epsilon u=0
\right\}
}
\tag{5.65}
\]
is a graph core for the closed operator \(\mathcal A_\epsilon^{\rm u}\).

This is an independent graph core in the unweighted realization. Theorem 5.11 in Section 5.7 establishes the Hille--Yosida power-resolvent bounds and identifies the unweighted boundary-value operator as the \(C_0\)-semigroup generator. Consequently, \(\mathscr D_\epsilon^{\rm u}\) is a generator core in \(L^2(dx\otimes\pi)\).

### 5.7 Unweighted \(L^2(dx\otimes\pi)\) generation for the finite-phase process

We now prove that the finite-offset finite-phase boundary-value operator generates a \(C_0\) semigroup on the unweighted Hilbert space. The proof uses the positive distance between every restart point and every internal interface. This gives a bounded return-flux kernel for the forward equation.

Fix \(\epsilon>0\) and a gate configuration \(\mathbf g\). Regard the layers as a finite metric graph. Each internal boundary vertex \(b\) has a finite reset distribution
\[
f(b)=\sum_{k=1}^{m_b}\alpha_{b,k}f(z_{b,k}),
\qquad
\alpha_{b,k}\ge0,\qquad \sum_k\alpha_{b,k}=1.
\]
For a closed gate, the two incident sides are separate boundary vertices and each has one same-side restart point. For an open gate, the two sides form one vertex and the restart distribution has weights \(p_{r,-}\) and \(p_{r,+}\). In every case,
\[
\operatorname{dist}(z_{b,k},\mathcal V_{\rm int})\ge\epsilon.
\tag{5.66}
\]

Let \(K_j(t,x,y)\) be the heat kernel on layer \(I_j\) with Dirichlet conditions at internal endpoints and Neumann conditions at reflecting outer endpoints. The one-dimensional Gaussian and boundary-gradient estimates on a finite interval imply, for \(0<t\le T\),
\[
\sup_{x,y\in I_j}K_j(t,x,y)\le C_Tt^{-1/2},
\]
\[
\int_{I_j}D_j|\partial_{n_b}K_j(t,x,b)|\,dx
\le C_Tt^{-1/2},
\]
and, for every restart point \(z\) and internal endpoint \(b\),
\[
D_j|\partial_{n_b}K_j(t,z,b)|
\le C_{\epsilon,T}.
\tag{5.67}
\]
The last bound follows from the boundary Gaussian estimate
\[
D_j|\partial_{n_b}K_j(t,z,b)|
\le C_Tt^{-1}
\exp\!\left(-\frac{|z-b|^2}{C_Dt}\right)
\]
and \(|z-b|\ge\epsilon\). All constants can be chosen uniformly over the finitely many layers and gate configurations.

Let \(\rho_0\in L^\infty(dx)\) be an initial spatial density. Denote by \(F_b(t)\) the total forward probability flux arriving at boundary vertex \(b\), including all previous resets, and by \(F_b^{(0)}(t)\) the flux before the first reset. The second estimate in (5.67) gives
\[
F_b^{(0)}(t)\le C_Tt^{-1/2}\|\rho_0\|_\infty.
\]
Conditioning on the last reset gives the finite Volterra system
\[
F_b(t)=F_b^{(0)}(t)
+\sum_{b'}\int_0^tR_{bb'}(t-s)F_{b'}(s)\,ds,
\tag{5.68}
\]
where
\[
R_{bb'}(t)
=\sum_{k=1}^{m_{b'}}
\alpha_{b',k}D_{j(b',k)}
\left|\partial_{n_b}
K_{j(b',k)}(t,z_{b',k},b)\right|.
\]
The return kernel is bounded on \((0,T]\) by (5.67). Since the number of boundary vertices is finite, write
\[
F(t)=\sum_bF_b(t),\qquad
F(t)\le at^{-1/2}+b\int_0^tF(s)\,ds.
\]
For \(G(t)=\int_0^tF(s)\,ds\), this gives
\[
G'(t)\le at^{-1/2}+bG(t),
\qquad
G(t)\le2a\sqrt t\,e^{bt}.
\]
Substitution returns the bound
\[
\sum_bF_b(t)
\le C_{\epsilon,T}t^{-1/2}\|\rho_0\|_\infty,
\qquad 0<t\le T.
\tag{5.69}
\]

The forward density is the sum of the killed heat evolution and the contributions injected at the restart points:
\[
\rho_t(y)
=\rho_t^{(0)}(y)
+\sum_{b,k}\alpha_{b,k}
\int_0^tF_b(s)K_{j(b,k)}(t-s,z_{b,k},y)\,ds.
\]
The killed heat semigroup is sub-Markov and symmetric on each layer, so
\(\|\rho_t^{(0)}\|_\infty\le\|\rho_0\|_\infty\). Combining (5.67) and (5.69), and using
\[
\int_0^t\frac{ds}{\sqrt{s(t-s)}}=\pi,
\]
gives the frozen-configuration density estimate
\[
\boxed{
\|S_{\mathbf g,\epsilon}^{\dagger}(t)\rho_0\|_{L^\infty(dx)}
\le M_{\epsilon,T}^{\rm sp}\|\rho_0\|_{L^\infty(dx)},
\qquad 0<t\le T.
}
\tag{5.70}
\]
Here \(S^\dagger\) is the forward action on densities with respect to Lebesgue measure. We take \(M_{\epsilon,T}^{\rm sp}\ge1\) and choose it uniformly over the finite set of configurations.

We next include the finite-state phase process. Let \(\Sigma\) be its state space, \(S=|\Sigma|\), and
\[
\pi_{\min}=\min_{\sigma\in\Sigma}\pi_\sigma>0,\qquad
\pi_{\max}=\max_{\sigma\in\Sigma}\pi_\sigma,\qquad
q_*=\max_\sigma\sum_{\sigma'\ne\sigma}q_{\sigma\sigma'}.
\]
Condition on a phase path with \(n\) jumps on \([0,t]\). The spatial forward evolution is a composition of \(n+1\) frozen-configuration density operators. By (5.70), its \(L^\infty(dx)\) norm is at most
\((M_{\epsilon,T}^{\rm sp})^{n+1}\). The number of phase jumps is stochastically dominated by a Poisson random variable with mean \(q_*t\). More explicitly, for a density vector \(h=(h_\sigma)\) relative to \(dx\otimes\pi\),
\[
(\mathcal P_t^{\epsilon,\dagger}h)_{\sigma'}(y)
=\frac1{\pi_{\sigma'}}\sum_{\sigma\in\Sigma}\pi_\sigma
\mathbb E_\sigma\!\left[
\mathbf1_{\{\Sigma_t=\sigma'\}}
(S_{\mathrm{path}}^\dagger h_\sigma)(y)
\right],
\]
where \(S_{\mathrm{path}}^\dagger\) is the composition of the frozen-configuration forward density operators along the phase path. Bounding this composition by \((M_{\epsilon,T}^{\rm sp})^{N_t+1}\), and using the Poisson domination, gives the following estimate after conversion to the reference measure \(\pi\):
\[
\boxed{
\|\mathcal P_t^{\epsilon,\dagger}h\|_{L^\infty(dx\otimes\pi)}
\le
C_\pi M_{\epsilon,T}^{\rm sp}
\exp\!\left[q_*t(M_{\epsilon,T}^{\rm sp}-1)\right]
\|h\|_{L^\infty(dx\otimes\pi)},
}
\tag{5.71}
\]
where one may take \(C_\pi=S\pi_{\max}/\pi_{\min}\). In particular, for the unit density,
\[
\left\|\mathcal P_t^{\epsilon,\dagger}\mathbf1\right\|_\infty
\le C_{\epsilon,T}^{\rm ph},
\qquad
C_{\epsilon,T}^{\rm ph}
=C_\pi M_{\epsilon,T}^{\rm sp}
e^{q_*T(M_{\epsilon,T}^{\rm sp}-1)}.
\tag{5.72}
\]

**Theorem 5.11 (Unweighted finite-phase \(L^2\) generation).**
For every fixed admissible \(\epsilon>0\), the finite-offset finite-phase Markov semigroup extends to a positive \(C_0\) semigroup on
\[
\mathcal H_{\rm u}=L^2(dx\otimes\pi).
\]
For every \(T<\infty\),
\[
\boxed{
\sup_{0\le t\le T}
\|\mathcal P_t^\epsilon\|_{\mathcal H_{\rm u}\to\mathcal H_{\rm u}}
\le\sqrt{C_{\epsilon,T}^{\rm ph}}.
}
\tag{5.73}
\]
Its generator is exactly the unweighted boundary-value operator \(\mathcal A_\epsilon^{\rm u}\) of Section 5.1, with the edgewise-\(H^2\) domain and the finite-offset interface rows stated there.

**Proof.**
For bounded \(f\), the Markov property and Jensen's inequality give
\[
|\mathcal P_t^\epsilon f|^2
\le \mathcal P_t^\epsilon|f|^2.
\]
Let
\(\rho_t^\epsilon=\mathcal P_t^{\epsilon,\dagger}\mathbf1\) be the density of the forward image of \(dx\otimes\pi\). Then (5.72) yields
\[
\begin{aligned}
\|\mathcal P_t^\epsilon f\|_{\mathcal H_{\rm u}}^2
&\le \int \mathcal P_t^\epsilon|f|^2\,dx\,d\pi\\
&=\int |f|^2\rho_t^\epsilon\,dx\,d\pi\\
&\le C_{\epsilon,T}^{\rm ph}\|f\|_{\mathcal H_{\rm u}}^2.
\end{aligned}
\]
Thus the Markov semigroup has a bounded extension to \(\mathcal H_{\rm u}\), locally uniformly in time.

The class
\[
\mathcal D_0
=\bigoplus_{\sigma\in\Sigma}\bigoplus_{j=1}^{N+1}
C_c^\infty(I_j)
\]
is dense in \(\mathcal H_{\rm u}\). For \(f\in\mathcal D_0\) and every interior point \(x\in I_j\), Brownian path continuity and the \(O(t)\) probability of a phase transition imply
\[
\mathcal P_t^\epsilon f(x,\sigma)\longrightarrow f(x,\sigma)
\qquad(t\downarrow0).
\]
The functions are uniformly bounded by \(\|f\|_\infty\); dominated convergence gives convergence in \(\mathcal H_{\rm u}\). The local operator bound above extends strong continuity to every \(f\in\mathcal H_{\rm u}\). Hence \((\mathcal P_t^\epsilon)_{t\ge0}\) is a positive \(C_0\) semigroup.

For an explicit Hille--Yosida bound, put
\[
M_\epsilon=\max\{1,\sqrt{C_{\epsilon,1}^{\rm ph}}\},
\qquad
\omega_\epsilon=\log M_\epsilon.
\]
The semigroup property and (5.73) imply
\[
\|\mathcal P_t^\epsilon\|
\le M_\epsilon e^{\omega_\epsilon t}.
\]
If \(\mathcal B_\epsilon^{\rm u}\) denotes its generator, then
\[
\boxed{
\|(\lambda-\mathcal B_\epsilon^{\rm u})^{-n}\|
\le
\frac{M_\epsilon}{(\lambda-\omega_\epsilon)^n},
\qquad \lambda>\omega_\epsilon,\quad n\ge1.
}
\tag{5.74}
\]
This is the Hille--Yosida power-resolvent estimate [6].

Choose \(\lambda>\max\{\omega_\epsilon,0\}\). For bounded data, the resolvent of \(\mathcal B_\epsilon^{\rm u}\) is the Laplace transform of the same Markov transition kernel used in Theorem 5.1. The Dynkin-formula identification in that theorem shows that it agrees with the unweighted boundary-value resolvent
\((\lambda-\mathcal A_\epsilon^{\rm u})^{-1}\). Bounded data are dense in \(\mathcal H_{\rm u}\), and both resolvents are bounded, so the equality extends to the whole Hilbert space. Equality of resolvents at one common resolvent point gives
\[
\mathcal B_\epsilon^{\rm u}=\mathcal A_\epsilon^{\rm u},
\qquad
D(\mathcal B_\epsilon^{\rm u})=D(\mathcal A_\epsilon^{\rm u}).
\]
This identifies the generator domain with the edgewise-\(H^2\) boundary-value domain of Section 5.1. The smooth boundary-compatible class \(\mathscr D_\epsilon^{\rm u}\) from (5.65) is therefore a core for the unweighted \(C_0\) generator. \(\square\)

The constants in (5.70)--(5.74) are for fixed \(\epsilon>0\); the return-kernel estimate uses the positive restart distance and is not asserted uniformly as \(\epsilon\downarrow0\). The uniform first-resolvent estimate and strong resolvent limit as \(\epsilon\downarrow0\) remain those of Theorem 5.1. The present theorem supplies the \(C_0\)-generation and Hille--Yosida power bounds for each finite offset.

The construction is a finite-vertex extension of the Feller--Wentzell diffusion-with-jumps framework on metric graphs; see Bonaccorsi, Colantoni, D’Ovidio, and Pagnini [8]. The new estimate here is the forward-density bound obtained from the finite renewal system for boundary fluxes, which transfers the Markov evolution to the unweighted Lebesgue \(L^2\) space. Section 5.8 then uses the finite-dimensional boundary matrix to obtain a uniform sectorial resolvent estimate and compact-time strong semigroup convergence on the unweighted finite-phase space.

### 5.8 Uniform sectoriality and strong semigroup convergence on unweighted \(L^2\)

The constants in the forward-flux estimate of Section 5.7 depend on the positive restart distance. To obtain a bound uniform as \(\epsilon\downarrow0\), we use the finite-dimensional boundary correction for the resolvent. The singular factor in the boundary matrix is paired with the small boundary residual of the zero-offset resolvent.

Fix a physical gate configuration \(\mathbf g\). Let \(A_{\mathbf g,0}\) be the self-adjoint nonpositive zero-offset diffusion operator on the finite layered graph, and let \(A_{\mathbf g,\epsilon}\) be its finite-offset boundary-value realization on \(L^2(dx)\). Write \(s_*>0\) for a fixed frequency determined by the layer lengths and diffusivities, and
\[
\Sigma_{\pi-\theta}
=\{s\in\mathbb C\setminus\{0\}:|\arg s|\le\pi-\theta\},
\qquad 0<\theta<\frac{\pi}{2}.
\]

Let \(n_C(\mathbf g)\) and \(n_O(\mathbf g)\) be the numbers of closed and open interfaces in \(\mathbf g\). Consider the finite-dimensional space \(\mathscr N_{\mathbf g}(s)\) of edgewise solutions of
\[
(s-D_j\partial_x^2)v_j=0
\]
that satisfy the reflecting outer conditions and continuity at every open interface. Its dimension is
\[
m_{\mathbf g}=2n_C(\mathbf g)+n_O(\mathbf g).
\]
Choose a boundary-coordinate isomorphism
\[
\Phi_{\mathbf g}(s):\mathbb C^{m_{\mathbf g}}
\longrightarrow \mathscr N_{\mathbf g}(s).
\]
Let \(B_{\mathbf g,\epsilon}\) collect the remaining finite-offset boundary rows: the two side-specific restart rows at every closed interface and the weighted restart row at every open interface. Define the square boundary matrix
\[
M_{\mathbf g,\epsilon}(s)
=B_{\mathbf g,\epsilon}\Phi_{\mathbf g}(s).
\] We choose the coordinates to be the interface traces of the homogeneous solutions. For a single closed side of length \(L\), with reflecting condition at \(x=0\), the normalized homogeneous solution is
\[
\phi_s(x)=\frac{\cosh(kx)}{\cosh(kL)},\qquad k=\sqrt{s/D},
\]
and its boundary-matrix entry is exactly
\[
M_\epsilon(s)=1-\phi_s(L-\epsilon)
=\frac{2\sinh(k(L-\epsilon/2))\sinh(k\epsilon/2)}
{\cosh(kL)}.
\tag{5.75a}
\]
Thus \(M_\epsilon(s)\sim \epsilon sL/D\) at low frequency, \(M_\epsilon(s)\sim\epsilon\sqrt{s/D}\) when \(L^{-2}D\ll |s|\ll D\epsilon^{-2}\), and \(M_\epsilon(s)\) is bounded away from zero when \(|s|\gtrsim D\epsilon^{-2}\). For a single open interface with reflecting outer endpoints at distances \(L_-\) and \(L_+\), the exact scalar entry is
\[
M_O(s,\epsilon)=
p_-\left[1-\frac{\cosh(k_-(L_--\epsilon))}{\cosh(k_-L_-)}\right]
+p_+\left[1-\frac{\cosh(k_+(L_+-\epsilon))}{\cosh(k_+L_+)}\right],
\qquad k_\pm=\sqrt{s/D_\pm}.
\]

**The four \(N=2\) configurations.** Put
\[
\eta_j=1-\frac{\cosh(k_j(\ell_j-\epsilon))}{\cosh(k_j\ell_j)}
\quad (j=1,3),\qquad
d_2=1-\frac{\sinh(k_2(\ell_2-\epsilon))}{\sinh(k_2\ell_2)},
\quad
q_2=\frac{\sinh(k_2\epsilon)}{\sinh(k_2\ell_2)}.
\]
With the vertex orders displayed below, direct substitution of the four projected boundary rows in Section 5.1 gives
\[
\mathsf M_{CC}=
\begin{pmatrix}
\eta_1&0&0&0\\
0&d_2&-q_2&0\\
0&-q_2&d_2&0\\
0&0&0&\eta_3
\end{pmatrix},
\quad (v_{1,-},v_{1,+},v_{2,-},v_{2,+}),
\]
\[
\mathsf M_{CO}=
\begin{pmatrix}
\eta_1&0&0\\
0&d_2&-q_2\\
0&-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}\eta_3
\end{pmatrix},
\quad (v_{1,-},v_{1,+},v_2),
\]
\[
\mathsf M_{OC}=
\begin{pmatrix}
p_{1,-}\eta_1+p_{1,+}d_2&-p_{1,+}q_2&0\\
-q_2&d_2&0\\
0&0&\eta_3
\end{pmatrix},
\quad (v_1,v_{2,-},v_{2,+}),
\]
and
\[
\mathsf M_{OO}=
\begin{pmatrix}
p_{1,-}\eta_1+p_{1,+}d_2&-p_{1,+}q_2\\
-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}\eta_3
\end{pmatrix},
\quad (v_1,v_2).
\tag{5.75e}
\]
These are the complete boundary matrices for \(N=2\), including both the side-specific closed-state rows and the diffusion-weighted open-state rows. The diagonal symmetrizers for the four configurations, in the same vertex orders, are
\[
\begin{array}{c|c|c}
\mathbf g&\mu&\dim\ker L_{\mathbf g}\\ \hline
CC&(1,1,1,1)&3\\
CO&(1,p_{2,-},1)&2\\
OC&(1,p_{1,+},1)&2\\
OO&(p_{2,-},p_{1,+})&1
\end{array}
\tag{5.75f}
\]
The kernel dimensions equal the number of connected components of the corresponding boundary-vertex forest. For the full configuration, define the boundary-vertex set
\[
\mathcal V_{\mathbf g}
=\{v_{r,-},v_{r,+}:g_r=C\}\cup\{v_r:g_r=O\}.
\]
A closed interface contributes two separate vertices; an open interface contributes one glued vertex. Each layer \(e\) is an edge joining its two endpoint vertices, with a reflecting outer endpoint treated as an external Neumann endpoint. Put \(\omega_{v,e}=1\) at a closed-side vertex, and \(\omega_{v_r,e}=p_{r,-}\) or \(p_{r,+}\) at the left or right incidence of an open vertex. Thus \(\sum_{e\sim v}\omega_{v,e}=1\).

For an edge \(e=(v,w)\) of length \(\ell_e\) with two boundary vertices, use the coordinate \(x=0\) at \(v\), \(x=\ell_e\) at \(w\), and set \(k_e=\sqrt{s/D_e}\). The homogeneous solution with endpoint values \(c_v,c_w\) is
\[
u_e(x)=c_v\frac{\sinh(k_e(\ell_e-x))}{\sinh(k_e\ell_e)}
+c_w\frac{\sinh(k_ex)}{\sinh(k_e\ell_e)}.
\]
Its contributions to the \(v\)- and \(w\)-rows of \(M_{\mathbf g,\epsilon}(s)c\) are respectively
\[
\omega_{v,e}(d_ec_v-q_ec_w),\qquad
\omega_{w,e}(d_ec_w-q_ec_v),
\]
where
\[
d_e=1-\frac{\sinh(k_e(\ell_e-\epsilon))}{\sinh(k_e\ell_e)},
\qquad
q_e=\frac{\sinh(k_e\epsilon)}{\sinh(k_e\ell_e)}.
\tag{5.75b}
\]
If the other endpoint is reflecting, the edge solution is
\(u_e(x)=c_v\cosh(k_e(\ell_e-x))/\cosh(k_e\ell_e)\), and its contribution is
\[
\omega_{v,e}d_e^{N}c_v,\qquad
d_e^{N}=1-\frac{\cosh(k_e(\ell_e-\epsilon))}{\cosh(k_e\ell_e)}.
\tag{5.75c}
\]
These formulas give every entry of the boundary matrix. In particular,
\[
M_{\mathbf g,\epsilon}(0)=\epsilon L_{\mathbf g},
\qquad
(L_{\mathbf g}c)_v
=\sum_{\substack{e=(v,w)\\w\in\mathcal V_{\mathbf g}}}
\frac{\omega_{v,e}}{\ell_e}(c_v-c_w).
\tag{5.75d}
\]
The graph of boundary vertices is a forest because the physical medium is one-dimensional. Hence there are positive weights \(\mu_v\), unique up to one factor on each connected component, such that
\(\mu_v\omega_{v,e}=\mu_w\omega_{w,e}\) on every internal edge. In the weighted inner product with weights \(\mu_v\), \(L_{\mathbf g}\) is self-adjoint and nonnegative, with kernel consisting of vectors constant on each connected component.

For \(u_0=(s-A_{\mathbf g,0})^{-1}f\), the open continuity rows already hold. The self-adjoint nonpositive operator \(A_{\mathbf g,0}\) has, uniformly on \(\Sigma_{\pi-\theta}\),
\[
\begin{aligned}
\|(s-A_{\mathbf g,0})^{-1}\|&\le C_\theta |s|^{-1},\\
\|(-A_{\mathbf g,0})^{1/2}(s-A_{\mathbf g,0})^{-1}\|
&\le C_\theta |s|^{-1/2},\\
\|A_{\mathbf g,0}(s-A_{\mathbf g,0})^{-1}\|
&\le C_\theta.
\end{aligned}
\tag{5.75g}
\]
The last estimate and the edgewise equation
\(D_j u_{0,j}''=su_{0,j}-f_j\) imply
\(\|u_0''\|_{L^2(\bigsqcup I_j)}\le C_\theta\|f\|_2\).
The zero-offset boundary conditions remove the first-order Taylor terms: at a closed interface the one-sided derivatives vanish, while at an open interface
\[
p_{r,-}u_{0,-}'(a_r^-)-p_{r,+}u_{0,+}'(a_r^+)=0
\]
by flux matching and (2.1). The integral Taylor remainder satisfies
\[
\left|u(a)-u(a-\epsilon)-\epsilon u'(a^-)\right|
\le \frac{\epsilon^{3/2}}{\sqrt3}
\|u''\|_{L^2(a-\epsilon,a)},
\]
with the analogous right-side estimate. Consequently,
\[
\|B_{\mathbf g,\epsilon}(s-A_{\mathbf g,0})^{-1}\|
\le C_\theta\epsilon^{3/2}.
\tag{5.75h}
\]
For the complementary high-frequency estimate, the one-dimensional trace inequality on each fixed edge gives
\[
|v(x)|^2\le C\bigl(\|v\|_{L^2(I_j)}
\|v'\|_{L^2(I_j)}+\|v\|_{L^2(I_j)}^2\bigr),
\qquad x\in\overline I_j.
\]
The quadratic form of \(-A_{\mathbf g,0}\) is
\(\sum_jD_j\|v_j'\|_{L^2(I_j)}^2\), so
\(\|v'\|_{L^2(\bigsqcup I_j)}
\le D_{\min}^{-1/2}\|(-A_{\mathbf g,0})^{1/2}v\|_2\).
Applying the trace inequality to \(v=(s-A_{\mathbf g,0})^{-1}f\) and using the first two bounds in (5.75g) yields
\[
\sup_{x\in\overline I_j}
\|\delta_x(s-A_{\mathbf g,0})^{-1}\|_{L^2\to\mathbb C}
\le C_\theta |s|^{-3/4},
\qquad |s|\ge s_*.
\]
Since each row of \(B_{\mathbf g,\epsilon}\) is a fixed finite linear combination of endpoint and restart-point evaluations, this gives the second bound and hence
\[
\boxed{
\|B_{\mathbf g,\epsilon}(s-A_{\mathbf g,0})^{-1}\|
\le C_\theta\min\{\epsilon^{3/2},|s|^{-3/4}\}.
}
\tag{5.75}
\]
The homogeneous boundary Poisson operator has a complementary high-frequency estimate. On an edge \(e=(v,w)\) of length \(\ell_e\), its homogeneous solution is
\[
u_e(x)=c_v\frac{\sinh(k_e(\ell_e-x))}{\sinh(k_e\ell_e)}
+c_w\frac{\sinh(k_ex)}{\sinh(k_e\ell_e)},
\qquad k_e=\sqrt{s/D_e}.
\]
For \(s\in\Sigma_{\pi-\theta}\), \(\operatorname{Re}k_e\ge c_\theta|k_e|\). Choose \(s_*\) so that \(|k_e|\ell_e\ge1\) on every edge whenever \(|s|\ge s_*\). The two hyperbolic quotients are then bounded respectively by
\(C_\theta e^{-c_\theta|k_e|x}\) and
\(C_\theta e^{-c_\theta|k_e|(\ell_e-x)}\). Thus
\[
\int_0^{\ell_e}|u_e(x)|^2\,dx
\le C_\theta |k_e|^{-1}(|c_v|^2+|c_w|^2).
\]
The analogous one-ended formula with a reflecting outer endpoint has the same bound. Summing over the finitely many edges gives
\[
\|\Phi_{\mathbf g}(s)c\|_{L^2}^2
\le C_\theta |s|^{-1/2}
\|c\|_{\mathbb C^{m_{\mathbf g}}}^2.
\]
For bounded \(|s|\le s_*\), the edge solutions and their \(s=0\) limits are uniformly bounded on the compact frequency set. Therefore
\[
\boxed{
\|\Phi_{\mathbf g}(s)\|_{\mathbb C^{m_{\mathbf g}}\to L^2}
\le C_\theta
\begin{cases}
1,& |s|\le s_*,\\
|s|^{-1/4},& |s|\ge s_*.
\end{cases}
}
\tag{5.76}
\]

**Lemma 5.12 (Boundary-matrix scaling).**
For every \(0<\theta<\pi/2\), there are \(\epsilon_0>0\), \(C_\theta<\infty\), and fixed frequencies \(0<s_0<s_*\), independent of the gate configuration, such that \(M_{\mathbf g,\epsilon}(s)\) is invertible for \(0<\epsilon\le\epsilon_0\), \(s\in\Sigma_{\pi-\theta}\), and
\[
\|M_{\mathbf g,\epsilon}(s)^{-1}\|
\le C_\theta
\begin{cases}
(\epsilon|s|)^{-1},&0<|s|\le s_0,\\
\epsilon^{-1},&s_0\le |s|\le s_*,\\
(\epsilon\sqrt{|s|})^{-1},&s_*\le |s|\le D_{\max}\epsilon^{-2},\\
1,&|s|\ge D_{\max}\epsilon^{-2},
\end{cases}
\tag{5.77}
\]
where \(D_{\max}=\max_jD_j\), and \(s_*\) is chosen large enough for the high-frequency edge-transfer estimates.

**Proof.**
The principal roots satisfy \(\operatorname{Re}k_e\ge c_\theta|k_e|\) throughout \(\Sigma_{\pi-\theta}\). We divide the proof into low, compact, and high frequencies.

At \(s=0\), (5.75d) gives \(M_{\mathbf g,\epsilon}(0)=\epsilon L_{\mathbf g}\). The diagonal symmetrizer \(\mu\) constructed above makes \(L_{\mathbf g}\) self-adjoint and nonnegative. Its kernel consists of constants on the connected components of the boundary-vertex forest.

The low-frequency expansions of the exact edge factors are
\[
\begin{aligned}
d_e&=\frac{\epsilon}{\ell_e}
+\frac{s\epsilon(\ell_e-\epsilon)(2\ell_e-\epsilon)}
{6D_e\ell_e}
+O(\epsilon|s|^2),\\
q_e&=\frac{\epsilon}{\ell_e}
-\frac{s\epsilon(\ell_e^2-\epsilon^2)}
{6D_e\ell_e}
+O(\epsilon|s|^2),\\
d_e^N&=\frac{s\epsilon(\ell_e-\epsilon/2)}{D_e}
+O(\epsilon|s|^2).
\end{aligned}
\]
The remainders are uniform for \(0<\epsilon\le\epsilon_0<\ell_{\min}/2\) and \(s\) in a sufficiently small fixed sectorial neighbourhood of zero. Hence the coefficient of \(s\) can be retained at finite \(\epsilon\). For an edge \(e=(v,w)\) joining two boundary vertices, its contribution to \(C_{\mathbf g,\epsilon}\) is
\[
C_{e,\epsilon}
=\frac{1}{6D_e\ell_e}
\begin{pmatrix}
\omega_{v,e}A_e&\omega_{v,e}B_e\\
\omega_{w,e}B_e&\omega_{w,e}A_e
\end{pmatrix},
\quad
A_e=(\ell_e-\epsilon)(2\ell_e-\epsilon),\quad
B_e=\ell_e^2-\epsilon^2.
\]
An edge ending at a reflecting outer endpoint contributes the positive diagonal entry
\[
C_{e,\epsilon}^{N}
=\omega_{v,e}\frac{\ell_e-\epsilon/2}{D_e}.
\]
The exact Taylor expansions of (5.75b)--(5.75c) therefore give
\[
\boxed{
\frac1\epsilon M_{\mathbf g,\epsilon}(s)
=L_{\mathbf g}+sC_{\mathbf g,\epsilon}+O(|s|^2),
\qquad |s|\le s_0,
}
\]
uniformly for \(0<\epsilon\le\epsilon_0<\ell_{\min}/2\).

The same symmetrizer \(\mu\) makes \(C_{\mathbf g,\epsilon}\) self-adjoint in the weighted inner product. For an internal edge \(e=(v,w)\), the corresponding block is
\[
C_{e,\epsilon}
=\frac{1}{6D_e\ell_e}
\begin{pmatrix}
\omega_{v,e}A_e&\omega_{v,e}B_e\\
\omega_{w,e}B_e&\omega_{w,e}A_e
\end{pmatrix}.
\]
Conjugating by \(\operatorname{diag}(\sqrt{\mu_v},\sqrt{\mu_w})\), and then applying the positive diagonal congruence
\(\operatorname{diag}(\omega_{v,e}^{-1/2},\omega_{w,e}^{-1/2})\), gives
\[
\frac{1}{6D_e\ell_e}
\begin{pmatrix}A_e&B_e\\B_e&A_e\end{pmatrix}.
\]
The eigenvalues of this congruent representative are
\[
\frac{(\ell_e-\epsilon)(\ell_e-2\epsilon)}
{6D_e\ell_e},
\qquad
\frac{\ell_e-\epsilon}{2D_e},
\]
which are strictly positive for \(\epsilon<\ell_e/2\). Every outer-edge contribution is also strictly positive. Since every boundary vertex is incident to at least one edge, \(C_{\mathbf g,\epsilon}\) is positive definite. For \(\epsilon\le\epsilon_0<\ell_{\min}/2\), its positive lower bound is uniform over the finite set of configurations.

Consequently,
\[
L_{\mathbf g}+sC_{\mathbf g,\epsilon}
=C_{\mathbf g,\epsilon}^{1/2}
\left(C_{\mathbf g,\epsilon}^{-1/2}
L_{\mathbf g}C_{\mathbf g,\epsilon}^{-1/2}+sI\right)
C_{\mathbf g,\epsilon}^{1/2}.
\]
The operator between parentheses is a nonnegative self-adjoint matrix plus \(sI\). For \(s\in\Sigma_{\pi-\theta}\),
\[
\|(L_{\mathbf g}+sC_{\mathbf g,\epsilon})^{-1}\|_\mu
\le \frac{C_\theta}{|s|}
\]
uniformly in \(\epsilon\). The \(O(|s|^2)\) remainder is a relative \(O(|s|)\) perturbation of this inverse. Choosing \(s_0\) sufficiently small and applying a Neumann estimate proves
\[
\boxed{
\|M_{\mathbf g,\epsilon}(s)^{-1}\|
\le \frac{C_\theta}{\epsilon|s|},
\qquad 0<|s|\le s_0.
}
\]
This is the first line of (5.77), now obtained from positivity of the full finite-\(\epsilon\) capacity matrix rather than only its compression to the Laplacian kernel.

On the compact annulus \(s_0\le |s|\le s_*\), the matrices
\(\epsilon^{-1}M_{\mathbf g,\epsilon}(s)\) converge uniformly as \(\epsilon\downarrow0\) to the zero-offset boundary derivative matrix \(N_{\mathbf g}(s)\). If \(N_{\mathbf g}(s)c=0\), then \(\Phi_{\mathbf g}(s)c\) satisfies the zero-offset Neumann conditions at closed interfaces and the zero-offset flux-matching condition at open interfaces. It is therefore an eigenfunction of the self-adjoint nonpositive operator \(A_{\mathbf g,0}\) with eigenvalue \(s\), which is impossible for \(s\in\Sigma_{\pi-\theta}\). Thus \(N_{\mathbf g}(s)\) is invertible on the compact annulus. There are finitely many configurations, so compactness gives
\(\|M_{\mathbf g,\epsilon}(s)^{-1}\|\le C_\theta\epsilon^{-1}\), proving the second line.

For high frequencies choose \(s_*\) large enough that \(|k_e|\ell_e\ge R_\theta\) for every edge whenever \(|s|\ge s_*\), and choose \(\epsilon_0\le\ell_{\min}/2\). The exact transfer formulas give the following uniform remainders:
\[
\begin{aligned}
d_e-(1-e^{-k_e\epsilon})
&=
\frac{e^{-k_e\epsilon}e^{-2k_e(\ell_e-\epsilon)}
(1-e^{-2k_e\epsilon})}{1-e^{-2k_e\ell_e}},\\
d_e^N-(1-e^{-k_e\epsilon})
&=
-\frac{e^{-k_e\epsilon}e^{-2k_e(\ell_e-\epsilon)}
(1-e^{-2k_e\epsilon})}{1+e^{-2k_e\ell_e}},\\
q_e&=
\frac{e^{-k_e(\ell_e-\epsilon)}(1-e^{-2k_e\epsilon})}
{1-e^{-2k_e\ell_e}}.
\end{aligned}
\]
Since \(\operatorname{Re}k_e\ge c_\theta|k_e|\), \(\epsilon\le\ell_e/2\), and
\[
|1-e^{-2k_e\epsilon}|
\le C_\theta\min\{|k_e|\epsilon,1\},
\]
these identities imply
\[
\begin{aligned}
|d_e-(1-e^{-k_e\epsilon})|
+|d_e^N-(1-e^{-k_e\epsilon})|
&\le C_\theta e^{-c_\theta|k_e|\ell_e}
\min\{|k_e|\epsilon,1\},\\
|q_e|
&\le C_\theta e^{-c_\theta|k_e|\ell_e}
\min\{|k_e|\epsilon,1\}.
\end{aligned}
\]
In particular, both the diagonal approximation error and every off-diagonal entry carry the same small-offset factor as the leading diagonal term. Thus \(M_{\mathbf g,\epsilon}(s)\) is a diagonal matrix with entries
\[
a_v(s,\epsilon)=\sum_{e\sim v}\omega_{v,e}(1-e^{-k_e\epsilon})
\]
plus a remainder whose row sums are bounded by
\[
C_\theta e^{-c_\theta\sqrt{|s|}\ell_{\min}}
\min\{\epsilon\sqrt{|s|},1\}.
\]
Since
\[
\operatorname{Re}(1-e^{-k_e\epsilon})
\ge c_\theta\min\{\epsilon\sqrt{|s|/D_e},1\},
\]
and the incidence weights are positive and sum to one, choosing \(s_*\) sufficiently large makes the diagonal real part dominate the complete row remainder uniformly for \(0<\epsilon\le\epsilon_0\). Strict diagonal dominance therefore gives
\[
\|M_{\mathbf g,\epsilon}(s)^{-1}\|
\le \frac{C_\theta}{\min\{\epsilon\sqrt{|s|},1\}}.
\]
This is the third line when \(|s|\le D_{\max}\epsilon^{-2}\), up to constants depending only on the fixed diffusivities, and the fourth line when \(|s|\ge D_{\max}\epsilon^{-2}\). The finite number of configurations makes all constants uniform. \(\square\)

The resolvent correction is exact:
\[
\boxed{
(s-A_{\mathbf g,\epsilon})^{-1}
=(s-A_{\mathbf g,0})^{-1}
-\Phi_{\mathbf g}(s)M_{\mathbf g,\epsilon}(s)^{-1}
B_{\mathbf g,\epsilon}(s-A_{\mathbf g,0})^{-1}.
}
\tag{5.78}
\]
Combining (5.75)--(5.77) gives the explicit estimates
\[
\left\|\Phi M^{-1}BR_0(s)\right\|
\le C_\theta
\begin{cases}
\sqrt{\epsilon}\,|s|^{-1},&0<|s|\le s_0,\\
\sqrt{\epsilon},&s_0\le|s|\le s_*,\\
\sqrt{\epsilon}\,|s|^{-3/4},&s_*\le|s|\le D_{\max}\epsilon^{-2},\\
|s|^{-1},&|s|\ge D_{\max}\epsilon^{-2},
\end{cases}
\]
where \(R_0(s)=(s-A_{\mathbf g,0})^{-1}\). In the third range,
\(\sqrt{\epsilon}|s|^{1/4}\le D_{\max}^{1/4}\); in the second range \(|s|\le s_*\). Hence every line is bounded by \(C_\theta/|s|\), uniformly in \(\epsilon\).
Since \(A_{\mathbf g,0}\) is self-adjoint and nonpositive,
\[
\boxed{
\sup_{\substack{0<\epsilon\le\epsilon_0\\
s\in\Sigma_{\pi-\theta}}}
|s|\,\|(s-A_{\mathbf g,\epsilon})^{-1}\|_{L^2(dx)\to L^2(dx)}
\le C_\theta.
}
\tag{5.79}
\]

**Theorem 5.13 (Uniform sectoriality and unweighted semigroup convergence).**
For fixed finite \(N\), positive layer widths and diffusivities, and \(0<\epsilon\le\epsilon_0\), the frozen-configuration operators \(A_{\mathbf g,\epsilon}\) are uniformly sectorial on \(L^2(dx)\). Their semigroups satisfy
\[
\sup_{\mathbf g}\sup_{0<\epsilon\le\epsilon_0}
\sup_{t\ge0}\|e^{tA_{\mathbf g,\epsilon}}\|
\le M_\theta
\tag{5.80}
\]
for a constant independent of \(\epsilon\).

For the finite-phase generator, write
\[
\mathcal A_\epsilon
=\mathscr A_\epsilon+Q,\qquad
\mathscr A_\epsilon
=\bigoplus_{\sigma\in\Sigma}A_{\gamma(\sigma),\epsilon}.
\]
Since \(Q\) is bounded and independent of \(\epsilon\), the bounded perturbation theorem gives
\[
\boxed{
\sup_{0<\epsilon\le\epsilon_0}
\sup_{0\le t\le T}
\|e^{t\mathcal A_\epsilon}\|_{\mathcal H_{\rm ph}\to\mathcal H_{\rm ph}}
\le M_\theta e^{M_\theta\|Q\|T}.
}
\tag{5.81}
\]
Together with the strong resolvent convergence (5.5), the Trotter--Kato theorem yields
\[
\boxed{
\sup_{0\le t\le T}
\|e^{t\mathcal A_\epsilon}f-e^{t\mathcal A_0}f\|_{\mathcal H_{\rm ph}}
\longrightarrow0
\quad\text{for every }f\in\mathcal H_{\rm ph}.
}
\tag{5.82}
\]

The key cancellation is visible in (5.78): the boundary matrix inverse grows as the offset shrinks, while the boundary residual of the zero-offset resolvent vanishes at the matching rate. The three frequency regimes in Lemma 5.12 control this product uniformly. The result is a uniform semigroup bound and compact-time strong semigroup convergence on the original unweighted Hilbert space.

The use of sectorial methods for non-local Wentzell boundary operators on \(L^2\)-spaces is developed in Kunze, Mui, and Ploß [9]. The present boundary conditions are finite atomic restart evaluations; their uniform offset estimate is obtained here from the explicit finite-dimensional boundary matrix rather than from a bounded integral-kernel perturbation.

### 5.9 Explicit \(N=2\) matrices and independent configuration audit

We now write the four boundary matrices for two interfaces and three layers. This provides a direct finite-dimensional check of the general edge assembly in Section 5.8.

For layer \(j\), define
\[
d_j=1-\frac{\sinh(k_j(L_j-\epsilon))}{\sinh(k_jL_j)},
\qquad
q_j=\frac{\sinh(k_j\epsilon)}{\sinh(k_jL_j)},
\qquad
n_j=1-\frac{\cosh(k_j(L_j-\epsilon))}{\cosh(k_jL_j)},
\]
where \(k_j=\sqrt{s/D_j}\). The outer-edge factor \(n_j\) is the Neumann-endpoint contribution. Let \(p_{r,\pm}\) be the open-interface weights defined in Section 2.

We order the boundary vertices as indicated in each case. For \(CC\), the vertices are \((v_{1,-},v_{1,+},v_{2,-},v_{2,+})\), and
\[
M_{CC}(s,\epsilon)=
\begin{pmatrix}
n_1&0&0&0\\
0&d_2&-q_2&0\\
0&-q_2&d_2&0\\
0&0&0&n_3
\end{pmatrix}.
\tag{5.83}
\]

For \(CO\), the vertices are \((v_{1,-},v_{1,+},v_2)\), and
\[
M_{CO}(s,\epsilon)=
\begin{pmatrix}
n_1&0&0\\
0&d_2&-q_2\\
0&-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}n_3
\end{pmatrix}.
\tag{5.84}
\]

For \(OC\), the vertices are \((v_1,v_{2,-},v_{2,+})\), and
\[
M_{OC}(s,\epsilon)=
\begin{pmatrix}
p_{1,-}n_1+p_{1,+}d_2&-p_{1,+}q_2&0\\
-q_2&d_2&0\\
0&0&n_3
\end{pmatrix}.
\tag{5.85}
\]

For \(OO\), the vertices are \((v_1,v_2)\), and
\[
M_{OO}(s,\epsilon)=
\begin{pmatrix}
p_{1,-}n_1+p_{1,+}d_2&-p_{1,+}q_2\\
-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}n_3
\end{pmatrix}.
\tag{5.86}
\]

The dimensions are \(4,3,3,2\), respectively, agreeing with \(2n_C+n_O\). The matrices are generally nonsymmetric in the Euclidean inner product. Their positive diagonal symmetrizers are
\[
\begin{aligned}
\mu_{CC}&=(1,1,1,1),\\
\mu_{CO}&=(1,p_{2,-},1),\\
\mu_{OC}&=(1,p_{1,+},1),\\
\mu_{OO}&=(p_{2,-},p_{1,+}).
\end{aligned}
\tag{5.87}
\]
For each configuration, \(W_gM_gW_g^{-1}\) is symmetric when \(W_g=\operatorname{diag}(\sqrt{\mu_g})\). This follows directly from the edge balance relation \(\mu_v\omega_{v,e}=\mu_w\omega_{w,e}\).

At zero frequency,
\[
d_2(0)=q_2(0)=\frac{\epsilon}{L_2},
\qquad n_1(0)=n_3(0)=0.
\]
Thus the four matrices reduce to the corresponding weighted graph Laplacians multiplied by \(\epsilon\). The kernel dimensions are \(3,2,2,1\), respectively: each connected component contributes one constant mode.

For completeness, the compression of the first frequency coefficient to the componentwise-constant kernel is strictly positive. Its vertex row sums are
\[
\begin{array}{c|c}
\text{configuration}&\text{capacity row sums}\\ \hline
CC&
\left(\dfrac{L_1}{D_1},
\dfrac{L_2}{2D_2},
\dfrac{L_2}{2D_2},
\dfrac{L_3}{D_3}\right)\\[2mm]
CO&
\left(\dfrac{L_1}{D_1},
\dfrac{L_2}{2D_2},
p_{2,-}\dfrac{L_2}{2D_2}
+p_{2,+}\dfrac{L_3}{D_3}\right)\\[2mm]
OC&
\left(p_{1,-}\dfrac{L_1}{D_1}
+p_{1,+}\dfrac{L_2}{2D_2},
\dfrac{L_2}{2D_2},
\dfrac{L_3}{D_3}\right)\\[2mm]
OO&
\left(p_{1,-}\dfrac{L_1}{D_1}
+p_{1,+}\dfrac{L_2}{2D_2},
p_{2,-}\dfrac{L_2}{2D_2}
+p_{2,+}\dfrac{L_3}{D_3}\right).
\end{array}
\tag{5.88}
\]
Every entry is strictly positive. Since the capacity coefficient is symmetric in the \(\mu_g\)-weighted inner product, its compression to the kernel is positive definite. This verifies the low-frequency nondegeneracy required in Lemma 5.12 for all four two-interface configurations.

An independent implementation assembles the matrices both edge by edge and in the explicit forms (5.83)--(5.86). For the fixed test input
\[
(L_1,L_2,L_3)=(0.73,0.91,0.68),\quad
(D_1,D_2,D_3)=(0.42,1.35,2.10),\quad
\epsilon=0.013,
\]
the two assemblies agree exactly at all seven sampled complex frequencies. The weighted symmetry errors are below \(2.3\times10^{-16}\), and the smallest limiting capacity eigenvalue is \(0.1123456790\). The independent script also checks 700 sector-frequency matrices and 1680 high-frequency row tests; all sampled tests pass. These finite-dimensional checks validate the explicit assembly and its numerical conditioning for the declared test set. The general sectorial theorem continues to rest on the analytic estimates of Section 5.8.

The source, fixed inputs, native results, SHA-256 fingerprints, and execution environment are archived in the repository under manuscript/verification/n2_boundary_matrix/. The test is an operator-matrix verification and is separate from the N=2 Weibull transport benchmark in Section 6.2.

## 6. Numerical implementation and Weibull applications

### 6.1 Common comparison

Let \(M_a\) be the discretized joint gate-age dimension and \(n_x\) the number of spatial cells per layer in direct FV. The direct space-age discretization has
\[
M_{\rm FV}=(N+1)n_xM_a
\tag{6.1}
\]
unknowns. The Renewal formulation retains two source points per interface:
\[
M_{\rm Ren}=2NM_a.
\tag{6.2}
\]
Hence
\[
\boxed{
\frac{M_{\rm FV}}{M_{\rm Ren}}
=\frac{(N+1)n_x}{2N}.
}
\tag{6.3}
\]
This is a spatial-age unknown-count reduction. The full joint gate-state and age-state factors remain in \(M_a\); the Renewal representation does not eliminate the \(2^N\) gate configurations. The N=2 and N=3 benchmark counts are compared in Figure 2.

Both methods use the same upwind age generator. The Renewal source equations are solved using interface-paired Block Thomas elimination. The physical resolvent is reconstructed with a probe-dependent source right-hand side and the first-hit kernel from the fixed initial point.

### 6.2 Two-interface Weibull model

The N=2 benchmark uses
\[
(k_C,\tau_C)=(1.5,0.8),\qquad
(k_O,\tau_O)=(1.8,1.1),
\]
with three equal-width diffusion layers
\[
(D_1,D_2,D_3)=(0.7,1.2,0.5),\qquad \ell=\frac13,
\]
so the total interval has unit length and the restart offset is \(\epsilon=0.01\ell\) in the main comparison.
The Laplace parameter is \(s=0.7\), the age cutoff is 11, and each layer has eight spatial FV cells. Four and six age bins per physical gate state give \(M_a=64\) and \(144\).

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction |
|---:|---:|---:|---:|---:|
| 4 | 64 | 1,536 | 256 | 6.00x |
| 6 | 144 | 3,456 | 576 | 6.00x |

The corrected N=2 driver defines a stacked-probe relative Frobenius discrepancy
\[
E_{\rm stack}(\epsilon)=
\frac{\left(\sum_{x\in\mathcal P}\|R_{\rm Ren}(x;\epsilon)-R_{\rm FV}(x)\|_F^2\right)^{1/2}}
{\left(\sum_{x\in\mathcal P}\|R_{\rm FV}(x)\|_F^2\right)^{1/2}},
\tag{6.4}
\]
where \(\mathcal P\) contains one observation point in each of the three diffusion layers. The age-state columns are all included. At \(\epsilon/\ell=0.01\), this discrepancy is \(0.6321\%\) and \(0.6297\%\) for four and six age bins per physical gate state. The maximum over the three probes of the corresponding gate-configuration age-marginal relative error is \(0.7219\%\) and \(0.7269\%\). The maximum source-system residual is \(2.96\times10^{-13}\), and the minimum sampled Renewal entry is positive.

The offset-dependent Renewal--FV probe discrepancy is:

| \(\epsilon/\ell\) | Full-probe error, 4 bins | Full-probe error, 6 bins |
|---:|---:|---:|
| 0.04 | 2.6543% | 2.6462% |
| 0.02 | 1.2964% | 1.2921% |
| 0.01 | 0.6321% | 0.6297% |
| 0.005 | 0.3051% | 0.3038% |

The empirical slopes of the reported Renewal--FV probe discrepancy across adjacent offset values are 1.03--1.05. For the corrected six-bin timing, the three-run median is 0.33498 s for direct FV and 0.34948 s for Renewal, so this N=2 implementation does not show a runtime advantage. The sixfold structural reduction and the wall-clock timing are distinct results.

### 6.3 Three-interface Weibull model

The N=3 benchmark uses three independent alternating Weibull gates with
\[
k_C=1.4,\quad k_O=1.8,\quad
\tau_C=0.8,\quad\tau_O=1.05,
\]
and four equal-width diffusion layers
\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),\qquad \ell=\frac14,
\]
with unit total length and main-comparison offset \(\epsilon=0.01\ell\).
The Laplace parameter is \(s=0.8\), the age cutoff is 8.4, and each layer has eight spatial FV cells. Two and three age bins per physical gate state give \(M_a=64\) and \(216\).

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction |
|---:|---:|---:|---:|---:|
| 2 | 64 | 2,048 | 384 | 5.33x |
| 3 | 216 | 6,912 | 1,296 | 5.33x |

For the N=3 Weibull benchmark, the relative resolvent discrepancy is computed from the four-probe arrays
\[
\mathcal R_{\rm Ren}=\bigl(R_{\rm Ren}(x_0),\ldots,R_{\rm Ren}(x_3)\bigr),
\qquad
\mathcal R_{\rm FV}=\bigl(R_{\rm FV}(x_0),\ldots,R_{\rm FV}(x_3)\bigr),
\]
using
\[
\boxed{
E_{\rm rel}(\epsilon)
=\frac{\|\mathcal R_{\rm Ren}(\epsilon)-\mathcal R_{\rm FV}\|_F}
{\|\mathcal R_{\rm FV}\|_F}.
}
\tag{6.4a}
\]
The Frobenius norm includes all four observation probes and every joint gate-age matrix entry. The probe locations are \(x_j=(j+0.69)\ell\), \(j=0,1,2,3\), with \(\ell=1/4\); the initial particle position is \(x_{\rm init}=0.31\ell\). Thus this is a stacked full-resolvent relative error, not an age-marginal error or an operator-norm estimate. The N=3 source uses the probe-dependent right-hand side \(B_i(x)=G_j(x,y_i)\), one common source-matrix factorization, and a separate reconstruction at each probe.

At \(\epsilon/\ell=0.01\), this metric is \(0.6708945\%\) and \(0.6699350\%\) for two and three age bins per physical gate state. The maximum source-system residual is \(1.87\times10^{-13}\), and all sampled Renewal entries are positive. The exact executed source is retained in the corrected N=3 Weibull archive with SHA-256 \`c18f8c7a698177272c755b57d368fe66f03f0b2449b468abeed2648e4008ed80\`; the input SHA-256 is \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`.

The offset-dependent Renewal--FV probe discrepancy is:

| \(\epsilon/\ell\) | Full-probe error, 2 bins | Full-probe error, 3 bins |
|---:|---:|---:|
| 0.04 | 2.8161% | 2.8105% |
| 0.02 | 1.3750% | 1.3724% |
| 0.01 | 0.6709% | 0.6699% |
| 0.005 | 0.3240% | 0.3238% |

The empirical slopes of the reported Renewal--FV probe discrepancy across adjacent offset values are 1.03--1.05.

Pairing the two source points at each interface gives a block-tridiagonal system. The Block Thomas solution agrees with dense LU to within \(2.6\times10^{-14}\), with maximum linear residual \(1.85\times10^{-13}\).

The corrected Renewal--FV comparison run records the following three-run medians:

| Age bins per gate state | Direct FV median | Renewal median | FV/Renewal |
|---:|---:|---:|---:|
| 2 | 0.12044 s | 0.19622 s | 0.614 |
| 3 | 1.52077 s | 0.73367 s | 2.073 |

A separate Block Thomas implementation benchmark, with its own three-run timing record, reports:

| Age bins per gate state | Direct FV median in Block Thomas run | Renewal + Block Thomas median | FV/Renewal |
|---:|---:|---:|---:|
| 2 | 0.07651 s | 0.04231 s | 1.808 |
| 3 | 0.86010 s | 0.37531 s | 2.292 |

The two timing tables are distinct benchmark records, not a single matched run series. Both show the expected resolution dependence: at the smaller age dimension the Renewal implementation may be slower, while at the larger dimension the block implementation is faster. We therefore report the structural unknown-count reduction as the formulation-level result and treat runtime as implementation- and protocol-dependent. The three timing protocols are displayed separately in Figure 4.

### 6.4 Summary and interpretation

| Quantity | N=2 | N=3 |
|---|---:|---:|
| Diffusion layers | 3 | 4 |
| Spatial cells per layer | 8 | 8 |
| Renewal source points | 4 | 6 |
| Spatial-age unknown reduction | 6.00x | 5.33x |
| Full-probe error at \(\epsilon/\ell=0.01\) | 0.630% | 0.670% |
| Empirical offset-scan slope | 1.03--1.05 | 1.03--1.05 |
| Runtime result | No speedup in corrected N=2 run | N=3 timing is protocol-dependent; separate Block Thomas run reaches 2.29x |

The two models provide complementary evidence. N=2 isolates the basic two-interface construction. N=3 demonstrates the same formulation with three independent non-exponential gates and a measured end-to-end speed advantage for the interface-paired Block Thomas implementation. The finite-offset Renewal--FV discrepancy scans for both models are shown in Figure 3.

The calculations retain the full joint gate-state and age-state dimensions. Their purpose is to validate the interface Renewal reduction in non-Markovian multilayer diffusion, not to claim removal of the exponential gate-configuration factor.

### 6.5 Physical interpretation of the Weibull benchmarks

The gate processes are autonomous alternating renewal processes. Their stationary open-state probability is determined by the mean residence times,
\[
\mu_g=\tau_g\Gamma\!\left(1+\frac{1}{k_g}\right),
\qquad
\pi_O=\frac{\mu_O}{\mu_C+\mu_O},
\qquad
\pi_C=1-\pi_O.
\tag{6.5}
\]
For the N=2 benchmark, \((k_C,\tau_C)=(1.5,0.8)\) and \((k_O,\tau_O)=(1.8,1.1)\), giving
\[
\mu_C=0.72220,\qquad \mu_O=0.97822,\qquad \pi_O=0.57528.
\]
For the N=3 benchmark, \((k_C,\tau_C)=(1.4,0.8)\) and \((k_O,\tau_O)=(1.8,1.05)\), giving
\[
\mu_C=0.72914,\qquad \mu_O=0.93375,\qquad \pi_O=0.56152.
\]
These are stationary gate marginals. Since the gates are independent and identically distributed within each benchmark, the number \(K\) of open interfaces has a binomial distribution,
\[
\mathbb P(K=k)=\binom Nk\pi_O^k(1-\pi_O)^{N-k},
\qquad
\mathbb E[K]=N\pi_O.
\tag{6.6}
\]
The corresponding configuration probabilities are:

| Number of open gates \(k\) | N=2 probability | N=3 probability |
|---:|---:|---:|
| 0 | 0.1804 | 0.0843 |
| 1 | 0.4887 | 0.3239 |
| 2 | 0.3309 | 0.4148 |
| 3 | -- | 0.1771 |
| Mean number open | 1.1506 | 1.6846 |

The stationary distributions of the number of open interfaces are shown in Figure 5.

The table quantifies the gate availability in the stationary gate process. It does not give the particle's layer-occupation probabilities, because particle position becomes correlated with gate histories through previous interface encounters. The zero-offset invariant measure derived in Section 5.2 gives the long-time spatial occupation:
\[
P_j^{\rm eq}=\frac{\ell_j}{\sum_m\ell_m}.
\]
Both numerical benchmarks use equal-width layers: the N=2 model has three layers and equilibrium occupation \(1/3\) per layer, while the N=3 model has four layers and equilibrium occupation \(1/4\) per layer. The gate-configuration probabilities describe the autonomous gate marginal, while this layer formula describes the particle's spatial marginal; their joint equilibrium is the product measure \(dx\,\Pi_N\).

The open-state restart weights also encode the contrast between adjacent layers. At interface \(r\),
\[
p_{r,-}=\frac{D_r}{D_r+D_{r+1}},
\qquad
p_{r,+}=\frac{D_{r+1}}{D_r+D_{r+1}}.
\]
For a gate sampled in its stationary state at a single encounter, the corresponding one-encounter transmission baselines are \(\pi_O p_{r,+}\) for arrival from the left and \(\pi_O p_{r,-}\) for arrival from the right. The values for the benchmark diffusivities are:

| Model/interface | \(p_{r,-}\) | \(p_{r,+}\) | Left-to-right baseline | Right-to-left baseline |
|---|---:|---:|---:|---:|
| N=2, 1 | 0.3684 | 0.6316 | 0.3633 | 0.2119 |
| N=2, 2 | 0.7059 | 0.2941 | 0.1692 | 0.4061 |
| N=3, 1 | 0.3684 | 0.6316 | 0.3546 | 0.2069 |
| N=3, 2 | 0.7059 | 0.2941 | 0.1652 | 0.3964 |
| N=3, 3 | 0.3333 | 0.6667 | 0.3743 | 0.1872 |

The interface-specific restart weights and stationary single-encounter baselines are compared in Figure 6.

These are conditional single-encounter restart probabilities averaged over the stationary gate state. The net transport current also depends on the arrival statistics from each side and on the correlations accumulated over successive encounters.

The competition between gate kinetics and diffusion in layer \(j\) is measured by
\[
t_{D,j}=\frac{\ell_j^2}{D_j},
\qquad
\Theta_{r,g}^{(j)}=\frac{\mu_{r,g}}{t_{D,j}}
=\frac{\mu_{r,g}D_j}{\ell_j^2},
\tag{6.7}
\]
where \(\ell_j=a_j-a_{j-1}\). When \(\Theta\ll1\), the gate residence time is short compared with the layer diffusion time; when \(\Theta\gg1\), the gate state is persistent over a typical layer crossing; and \(\Theta=O(1)\) marks competition between the two time scales. The Weibull shape parameter \(k_g\) controls the age dependence of the switching hazard, while \(\tau_g\) sets its time scale. In both numerical benchmarks \(k_C,k_O>1\), so the hazard increases with residence age.

The equal-width benchmark geometry also permits numerical evaluation of the diffusion/gate time-scale ratios. Their values are:

| Model | Layer | \(\Theta_C^{(j)}\) | \(\Theta_O^{(j)}\) |
|---|---:|---:|---:|
| N=2 | 1 | 4.55 | 6.16 |
| N=2 | 2 | 7.80 | 10.56 |
| N=2 | 3 | 3.25 | 4.40 |
| N=3 | 1 | 8.17 | 10.46 |
| N=3 | 2 | 14.00 | 17.93 |
| N=3 | 3 | 5.83 | 7.47 |
| N=3 | 4 | 11.67 | 14.94 |

All tested ratios exceed unity. For these parameter choices, the mean gate residence times are longer than the characteristic diffusion times across an individual layer, so the gate state is relatively persistent during a typical layer crossing.

The joint propagator also determines layer-resolved physical observables. If \(p(x,\mathbf g,\mathbf a,t)\) denotes the forward joint density with respect to \(dx\,d\mathbf a\), the layer occupation and gate-conditioned occupation are
\[
P_j(t)=\sum_{\mathbf g}\int_{I_j}\!\!dx
\int_{\mathbb R_+^N}\!\!p(x,\mathbf g,\mathbf a,t)\,d\mathbf a,
\qquad
P_{j,\mathbf g}(t)=\int_{I_j}\!\!dx
\int_{\mathbb R_+^N}\!\!p(x,\mathbf g,\mathbf a,t)\,d\mathbf a.
\tag{6.8}
\]
Their Laplace transforms follow by integrating the reconstructed resolvent over the corresponding layer and age variables. Proposition 3.3 shows that these layer integrals can be obtained by integrating the source equations before solving: the same interface coefficient matrix is reused, with one integrated right-hand side for each observation layer. Thus all layer-occupation resolvents require one common factorization and only \(N+1\) integrated right-hand sides, rather than a source solve at every spatial observation point. The layer-integrated occupation resolvents have now been computed from the archived N=2 and N=3 source systems and compared with direct finite-volume integration in Section 6.5.1.

### 6.5.1 Layer-integrated occupation resolvents

We now evaluate the layer-occupation resolvents for the fixed initial particle position \(x_0=0.31\ell\) in the first layer. The initial gate-age distribution is the product of the stationary distributions of the discretized upwind Weibull age generators. For the N=2 model, we also evaluate the original benchmark initial gate state \((O,C)\) with both ages in their first bins.

The layer-integrated source equations use the same \(2N\)-source coefficient matrix as the pointwise resolvent. For each target layer, only the integrated Green right-hand side changes. We compare the resulting Renewal values with direct space-age finite-volume integration.

The reported observable is
\[
\widehat P_j(s)=\int_0^\infty e^{-st}P_j(t)\,dt,
\qquad
s\sum_{j=1}^{N+1}\widehat P_j(s)=1.
\tag{6.9}
\]
The second expression gives the normalized Laplace-weighted occupation share of each layer.

For the finer age grids, the results are:

| Model | Layer | Renewal \(\widehat P_j(s)\) | Direct FV \(\widehat P_j(s)\) | Relative difference |
|---|---:|---:|---:|---:|
| N=2, \(s=0.7\), 6 bins/state | 1 | 0.676493 | 0.675943 | 0.0813% |
|  | 2 | 0.429614 | 0.430908 | 0.3003% |
|  | 3 | 0.322465 | 0.321720 | 0.2316% |
| N=3, \(s=0.8\), 3 bins/state | 1 | 0.563181 | 0.562578 | 0.1072% |
|  | 2 | 0.325663 | 0.326507 | 0.2583% |
|  | 3 | 0.209174 | 0.209501 | 0.1561% |
|  | 4 | 0.151981 | 0.151414 | 0.3746% |

Multiplication by \(s\) gives the normalized occupation shares. For N=2 they are
\[
(0.473545,\;0.300730,\;0.225725),
\]
and for N=3 they are
\[
(0.450545,\;0.260531,\;0.167340,\;0.121585).
\]
The particle therefore spends the largest Laplace-weighted fraction of its occupation in the layer from which it starts, with progressively smaller contributions from the more distant layers. The normalized Laplace-weighted layer shares and their direct-FV comparisons are shown in Figure 7.

The independent probability-conservation checks give
\[
\begin{aligned}
\sum_j\widehat P_j(0.7)&=1.4285714285717\quad (N=2),\\
\sum_j\widehat P_j(0.8)&=1.2500000000005\quad (N=3),
\end{aligned}
\]
in agreement with \(1/s\). The maximum row-wise mass-identity errors are \(8.0\times10^{-13}\) for N=2 and \(1.7\times10^{-12}\) for N=3; the maximum Renewal source residual is \(2.1\times10^{-13}\). All integrated resolvent matrix entries are positive.

The layer-integrated Green formula was independently checked against adaptive quadrature, with maximum relative discrepancies \(5.6\times10^{-11}\) for N=2 and \(5.4\times10^{-11}\) for N=3. Increasing the age resolution from four to six bins per state changes the N=2 Renewal occupation vector by \(0.574\%\); increasing from two to three bins changes the N=3 vector by \(0.341\%\).

The N=2 original fixed initial gate state \((O,C)\) gives the Renewal occupation vector
\[
(0.617864,\;0.496585,\;0.314123),
\]
compared with direct FV values
\[
(0.617105,\;0.498001,\;0.313465).
\]
This provides a separate check of the dependence of transient layer occupation on the initial gate configuration.

The derived gate statistics and interface restart baselines are archived in \`figure-data/stationary-gate-physics.json\`.

### 6.5.2 Time-domain layer occupation

We reconstruct the time-dependent layer occupation probabilities by numerically inverting the complex-\(s\) layer-integrated Renewal resolvent with the fixed Talbot contour [10--12]. The primary inversion degree is 16; degree 12 is used at representative times as an independent contour-order check. After age discretization, the one-gate age generator is a finite matrix; its computed spectrum lies in the closed left half-plane, and the joint age spectrum is obtained by Kronecker sums. The fixed Talbot contour is accepted node by node: at every quadrature node the block interface source system must be solvable, its relative linear residual must be below \(10^{-10}\), and the contracted gate-age mass identity must be below \(10^{-10}\). For the shortest and longest sampled times, the largest node-wise source residuals are \(2.16\times10^{-13}\) (N=2) and \(3.69\times10^{-13}\) (N=3); the corresponding mass-identity residuals are \(7.17\times10^{-13}\) and \(2.63\times10^{-12}\). The degree-12/16 comparison tests quadrature-order stability on the accepted discretized contour. Nodewise solvability, the relative residual, and the contracted gate-age mass identity are the operational acceptance checks for the finite age discretization. The node coordinates and residual records are retained in \`reproducibility_minimal/results/talbot_contour_node_checks.json\`. The time series is evaluated at
\[
t\in\{0.1,0.25,0.5,1,2,4,8,12\}.
\]
For each model, the stationary product distribution of the discretized Weibull gate-age generators is used as the primary initial age law. All deterministic gate configurations with every gate age in its first age bin are also evaluated.

The finite-offset values at \(\epsilon/\ell=0.01\) and \(0.005\) are both computed with Talbot degree 16. The reported zero-offset curves are first-order Richardson numerical estimates based on
\[
P_j^{(0)}(t)\simeq 2P_j(t;\epsilon/\ell=0.005)-P_j(t;\epsilon/\ell=0.01).
\]
Their first-order offset dependence is checked independently at \(t=1\) using the same stationary initial age law and the third offset \(\epsilon/\ell=0.0025\), as reported below.
An independent direct finite-volume evolution is obtained from the sparse joint spatial-age generator using \(\exp(tA)\) via \`scipy.sparse.linalg.expm_multiply\`. Four and eight spatial cells per layer are used for the spatial refinement check; the Renewal and FV calculations share the same upwind Weibull age generator.

For the stationary product initial age law, the Richardson-extrapolated layer occupations are:

| \(t\) | N=2: \((P_1,P_2,P_3)\) | N=3: \((P_1,P_2,P_3,P_4)\) |
|---:|---|---|
| 0.1 | (0.746676, 0.214176, 0.039149) | (0.719137, 0.221651, 0.052012, 0.007200) |
| 0.25 | (0.624307, 0.269550, 0.106143) | (0.614862, 0.257126, 0.096314, 0.031698) |
| 0.5 | (0.522701, 0.303231, 0.174068) | (0.506564, 0.282108, 0.141912, 0.069415) |
| 1 | (0.417149, 0.327436, 0.255416) | (0.384822, 0.286279, 0.194940, 0.133959) |
| 2 | (0.350403, 0.333412, 0.316185) | (0.292191, 0.266135, 0.233861, 0.207813) |
| 4 | (0.334081, 0.333356, 0.332563) | (0.254732, 0.251959, 0.248247, 0.245062) |
| 8 | (0.333333, 0.333337, 0.333330) | (0.250060, 0.250028, 0.249979, 0.249933) |
| 12 | (0.333331, 0.333337, 0.333331) | (0.249998, 0.250003, 0.250002, 0.249997) |

The stationary-initial time-domain trajectories and direct-FV comparisons are shown in Figure 8.

For N=2, the original deterministic initial gate state \((O,C)\), with both ages in their first bins, gives
\[
\begin{aligned}
P(0.5)&=(0.457690,0.379926,0.162384),\\
P(2)&=(0.347652,0.334214,0.318134),\\
P(4)&=(0.333978,0.333354,0.332667).
\end{aligned}
\]
For N=3, the all-closed and all-open initial configurations give
\[
P_{CCC}(0.5)=(0.635148,0.250938,0.086898,0.027016),
\]
\[
P_{OOO}(0.5)=(0.350713,0.284232,0.210593,0.154462).
\]
At \(t=4\), these profiles are
\[
P_{CCC}(4)=(0.256568,0.252713,0.247563,0.243155),
\]
\[
P_{OOO}(4)=(0.252163,0.250900,0.249200,0.247736).
\]
The complete eight-configuration profiles at \(t=0.5\) and \(4\) are shown in Fig. 9. The early-time layer distribution retains a clear dependence on the initial gate configuration; the profiles approach the common width-proportional equilibrium as the gate-age process evolves.

The numerical checks give:
- Maximum relative Talbot degree-12/16 difference: \(1.58\times10^{-8}\) for N=2 and \(1.69\times10^{-8}\) for N=3.
- Maximum Richardson-curve mass errors: \(3.71\times10^{-11}\) and \(2.95\times10^{-11}\).
- All reconstructed Renewal layer occupations are positive.
- Direct-FV mass errors: \(6.18\times10^{-13}\) and \(2.69\times10^{-12}\).
- Maximum Richardson-extrapolated Renewal versus direct FV(8 cells/layer) relative curve differences: \(0.0812\%\) and \(0.0502\%\).
- Direct-FV refinement from four to eight cells per layer changes the curves by at most \(0.1329\%\) and \(0.1002\%\).
- The complex-\(s\) source residuals are below \(2.5\times10^{-13}\), and the full gate-resolvent mass-identity residuals are below \(4.3\times10^{-13}\).

The age-grid refinement is reported separately. Increasing from four to six bins per gate state for N=2 and from two to three for N=3 changes the stationary-initial curves by at most \(1.56\%\) and \(1.41\%\), respectively. Across all deterministic initial gate configurations, the maximum changes are \(3.23\%\) and \(3.32\%\). An additional N=2 check at \(t=1\) gives a \(1.007\%\) change in the stationary-initial profile between six and eight age bins per state. We also refined N=3 from three to four age bins per gate state at \(t=(0.1,0.5,1,4,12)\), using the same finite offset \(\epsilon/\ell=0.01\) and Talbot degree 16 for both age grids. The stationary-initial Renewal curves change by \(1.4486\%,0.6265\%,0.5037\%,0.0870\%,5.61\times10^{-5}\%\), respectively. The maximum over the eight deterministic initial gate configurations is \(1.5986\%,3.3743\%,2.9808\%,0.2316\%,1.00\times10^{-4}\%\). Direct FV with four spatial cells per layer reproduces the same age-grid trend. Talbot degree-12/16 differences are below \(2.2\times10^{-8}\), the degree-16 mass error is below \(2.4\times10^{-11}\), and the direct-FV mass error is \(8.1\times10^{-14}\). Thus the four-bin refinement confirms the transient profiles and quantifies the remaining early-time age-discretization sensitivity. The N=3 age-grid refinement is summarized in Figure 10.

A targeted third-offset check tests the first-order error law for the same time-domain observable at \(t=1\). For each \(N\), all three offsets use the same stationary product initial age law, the same initial particle position \(x_0=0.31\ell\), the primary age discretization, and Talbot degree 16. The resulting stationary-initial layer-occupation vectors are:

| \(N\) | \(\epsilon/\ell\) | \(P(t=1)\) |
|---:|---:|---|
| 2 | 0.01 | (0.417814236, 0.326365703, 0.255820061) |
| 2 | 0.005 | (0.417481451, 0.326900768, 0.255617781) |
| 2 | 0.0025 | (0.417315828, 0.327166937, 0.255517235) |
| 3 | 0.01 | (0.385569642, 0.285496250, 0.194521945, 0.134412163) |
| 3 | 0.005 | (0.385195575, 0.285887769, 0.194730921, 0.134185735) |
| 3 | 0.0025 | (0.385009620, 0.286082569, 0.194834734, 0.134073077) |

Let \(\Delta_{01}=P(0.01)-P(0.005)\) and \(\Delta_{12}=P(0.005)-P(0.0025)\). The successive full-vector difference ratios are 2.0102 (N=2) and 2.0108 (N=3); the corresponding deepest-layer scalar ratios are 2.0118 and 2.0099. The Richardson estimates from the two adjacent offset pairs differ by \(5.69\times10^{-6}\) and \(6.31\times10^{-6}\) in relative Euclidean norm. The maximum probability-mass errors over all initial gate configurations are \(8.34\times10^{-12}\) and \(2.17\times10^{-11}\). These values verify first-order offset convergence for the selected time, initial age law, and layer-occupation observable.

At \(t=12\), a second offset extrapolation using \(\epsilon/\ell=0.005\) and \(0.0025\) gives
\[
\begin{aligned}
N=2:\quad &(0.33333287,0.33333426,0.33333287),\\
N=3:\quad &(0.25000023,0.25000093,0.25000029,0.24999856).
\end{aligned}
\]
Their distances to the equal-width equilibrium vectors are \(1.14\times10^{-6}\) and \(1.76\times10^{-6}\). The offset-halving difference ratios are 2.010 and 2.011, consistent with first-order finite-offset error.

### 6.5.3 Isolating non-exponential gate memory: a matched-mean control

To isolate the physical effect of age-dependent switching, we compare the N=3 Weibull model with an exponential-gate control that has the same geometry, diffusion coefficients, and mean open and closed residence times. For the Weibull parameters
\[
(k_C,\tau_C)=(1.4,0.8),\qquad (k_O,\tau_O)=(1.8,1.05),
\]
the mean residence times are
\[
\mu_C=\tau_C\Gamma(1+1/k_C)=0.72913867,\qquad
\mu_O=\tau_O\Gamma(1+1/k_O)=0.93375107.
\]
The control uses exponential residence times with rates \(\lambda_C=1/\mu_C\) and \(\lambda_O=1/\mu_O\), equivalently Weibull shape parameters \(k_C=k_O=1\) and scales \(\tau_C=\mu_C\), \(\tau_O=\mu_O\). The four layer diffusivities remain \((0.7,1.2,0.5,1.0)\), with equal width \(\ell=1/4\).

All three gates start closed at age zero and the particle starts at \(x_0=0.31\ell\). We sample continuous switching times directly, using 8,192 independent pairs of gate histories and sharing the inverse-transform draws within each pair. Conditional on each history, we evolve the conservative zero-offset spatial finite-volume generator between successive switches. We use harmonic face conductances across open interfaces and zero flux across closed interfaces, and distribute the initial point mass linearly between adjacent cell centers. There is no age binning and no simulation time step between switches.

The observable is the probability \(P_4(t)\) of occupying the deepest layer **at time** \(t\), not the probability of having reached it by that time. The results below use 16 spatial cells per layer. Uncertainties in the final column are approximate pointwise 95% Monte Carlo half-widths computed from the paired differences; they do not include spatial discretization error.

| Time \(t\) | Weibull \(P_4(t)\) | Mean-matched exponential \(P_4(t)\) | Difference (percentage points) |
|---:|---:|---:|---:|
| 0.25 | 0.000256 | 0.001407 | -0.115 ± 0.021 |
| 0.5 | 0.006715 | 0.012519 | -0.580 ± 0.057 |
| 1 | 0.060319 | 0.056176 | +0.414 ± 0.082 |
| 2 | 0.175000 | 0.144815 | +3.019 ± 0.146 |

The Weibull occupation is lower at the two early sampled times and higher at the two later ones, despite identical mean open and closed dwell times. The difference at \(t=2\) is about 3.02 percentage points. Doubling the spatial resolution from 8 to 16 cells per layer changes the differences by at most 0.0011 percentage points at these times. This checks spatial sensitivity on two meshes; it is not a continuum error bound or a claim about other initial gate preparations. [Figure 11 (PDF)](figures/figure11_matched_mean_continuous_clocks.pdf) plots the sampled occupations and their contrast.

The earlier age-bin comparison is retained as a historical record, not as evidence for a matched-mean effect: its discretized Weibull dwell means were about 0.475 and 0.507, rather than the continuous means used for the exponential control. See the [reproduction and audit notes](verification/figure11_matched_mean/README.md).

### 6.6 Figure plan and plotting data

The numerical figures are generated from the archived machine-readable records in \`manuscript/figure-data/\`.

- **Figure 1 — Interface Renewal architecture.** Schematic of the \(N+1\) diffusion layers, \(N\) stochastic interfaces, two restart points per interface, and the block-tridiagonal source coupling.
- **Figure 2 — Spatial-age unknown counts.** Direct FV versus Renewal source-point counts for N=2 and N=3 at both age resolutions. The plotted ratio is the structural count in (6.3).
- **Figure 3 — Finite-offset discrepancy scans.** Both models use the stacked full-resolvent relative Frobenius metric. N=2 uses three observation probes, one in each layer; N=3 uses four probes at 69% of each layer width. The probe sets differ with geometry, while the numerator, denominator, and full gate-age matrix aggregation have the same definition.
- **Figure 4 — Runtime benchmarks.** N=2 corrected three-run comparison, N=3 corrected Renewal--FV three-run comparison, and the separate N=3 Block Thomas benchmark are displayed as distinct groups, not merged into a single timing series.
- **Figure 5 — Stationary gate configurations.** The binomial distribution of the number of open interfaces for the N=2 and N=3 Weibull benchmark parameters.
- **Figure 6 — Interface restart statistics.** Diffusion-weighted open-state restart probabilities and stationary single-encounter transmission baselines at each interface.
- **Figure 7 — Layer-integrated occupation.** Normalized Laplace-weighted layer occupation shares \(s\widehat P_j(s)\), comparing Renewal and direct FV for the N=2 and N=3 Weibull models.
- **Figure 8 — Transient layer occupation.** Two-panel N=2/N=3 comparison of the Talbot-inverted Renewal trajectories and direct-FV evolution for the stationary product age initialization.
- **Figure 9 — Initial gate-configuration dependence.** Grouped layer-occupation profiles for all eight N=3 deterministic gate configurations at \(t=0.5\) and \(t=4\).
- **Figure 10 — N=3 age-grid refinement.** Comparison of three- and four-bin gate-age discretizations for the stationary initial age law, with the time-dependent relative change over all deterministic initial gate configurations.
- **Figure 11 — Non-exponential gate-memory control.** Paired continuous-clock estimates of deepest-layer occupation for N=3 Weibull gates and a mean-matched exponential control under identical all-closed, age-zero initialization.


The plotting data files are:
\`figure-data/finite-offset-discrepancy.json\`,
\`figure-data/spatial-age-unknown-counts.json\`,
\`figure-data/runtime-benchmarks.json\`, and
\`figure-data/stationary-gate-physics.json\`,
\`figure-data/layer-time-domain-curve-data.json\`.

## 7. Discussion

The Renewal construction separates spatial propagation from gate-state evolution. Its central reduction is the replacement of spatially distributed unknowns by two restart/source functions per interface. For finite \(N\), the source system couples only neighboring interfaces and is block tridiagonal after pairing the two source points at each interface.

The central contribution is the finite-\(N\) Renewal reduction itself. Its key mechanism is the common-random-time propagation of the full collection of gate states and ages during each layer crossing; this produces an exact \(2N\)-source system with nearest-neighbour interface coupling. The matched-mean exponential control is a secondary physical application of this construction. For the tested all-closed, age-zero N=3 initialization, the continuous-clock calculation gives lower deepest-layer occupation at the early sampled times and higher occupation at the later sampled times, with a maximum sampled difference of +3.019 percentage points at \(t=2\). In the tested models, the spatial-age unknown count is reduced by factors of six for \(N=2\) and \(5.33\) for \(N=3\). The reported Renewal--FV probe discrepancy decreases approximately linearly across the sampled offsets. The measured runtime depends on the timing protocol and implementation. The corrected N=2 run shows no speedup. For N=3, the corrected direct comparison shows no speedup at the smaller age dimension and a 2.07x speedup at the larger one; a separate Block Thomas benchmark reports 1.81--2.29x.

Talbot inversion of the layer-integrated resolvent yields the time-domain layer occupations at eight sampled times. The zero-offset Richardson estimates agree with direct space-age FV evolution to within \(0.0812\%\) for N=2 and \(0.0502\%\) for N=3. The eight N=3 initial gate configurations exhibit distinct early-time penetration profiles and approach the width-proportional equilibrium. The tested age-grid refinements change stationary-initial curves by at most \(1.56\%\) for N=2 (four to six bins) and \(1.45\%\) for N=3 (three to four bins); the corresponding deterministic-initial changes reach \(3.23\%\) and \(3.37\%\). For the N=3 three-to-four-bin refinement, the maximum deterministic-initial change falls to \(0.232\%\) by \(t=4\) and below \(10^{-4}\%\) by \(t=12\), quantifying the concentration of age-discretization sensitivity in the early transient.

The operator-theoretic results have distinct scopes. The finite-phase-type model has a complete uniform Hilbert-resolvent estimate, whole-space strong resolvent convergence, and operator-norm resolvent convergence at rate \(O(\sqrt{\epsilon})\) uniformly on compact subsets of the right half-plane. The continuous-age Weibull model has a stationary-age invariant measure and an \(L^2\)-contractive age semigroup. The finite-offset spatial process preserves a common triangularly depleted invariant density, and its pathwise semigroups and resolvents converge strongly after unitary identification of the offset-dependent Hilbert spaces. For continuous-age Weibull shapes \(k_{r,g}\ge1\), the zero-offset generator domain is characterized by the no-switch tensor-product generator, with the reset gain a perturbation of zero relative bound; the algebraic spatial-age sum has a common core. The finite-offset Markov realization has the corresponding core in its invariant Hilbert space. The numerical Weibull resolvent comparisons provide finite-resolution benchmarks. For the finite-phase finite-offset model, the unweighted boundary-value resolvent and the invariant-space Markov resolvent satisfy an identity-embedding intertwining. The Radon--Nikodym unitary instead produces a singular differential expression with weighted interface traces and derivative jumps. For each fixed \(\epsilon>0\), the unweighted boundary-value operator has an independent smooth generator core and generates a positive \(C_0\) semigroup on unweighted \(L^2(dx\otimes\pi)\). The forward-density renewal estimate supplies its fixed-offset Hille--Yosida bounds. The exact edge-transfer boundary matrix gives the low-frequency graph-Laplacian/capacity decomposition, compact-frequency invertibility, and high-frequency diagonal dominance. The four \(N=2\) configurations have also been expanded explicitly and independently checked against the generic edge assembly. These estimates yield a uniform sectorial resolvent bound, a semigroup bound independent of \(\epsilon\), and compact-time strong semigroup convergence to the zero-offset finite-phase process.

## 8. Conclusion

We have studied single-particle transport through a heterogeneous layered medium in which each internal interface switches independently between reflecting and transmitting states. The physical transport dynamics combine diffusion within layers of different diffusivities, stochastic opening and closing of the barriers, and non-exponential residence times that retain the age of each gate. The key difficulty is that, while the particle crosses one layer, all gates continue to evolve; their states at the next encounter must therefore be evaluated at the same random Brownian first-passage time.

The first-exit construction is the principal result of this work. It resolves the multilayer transport problem by representing each interface encounter through two restart values. For \(N\) interfaces, the resulting exact Renewal system has exactly \(2N\) source functions and couples only neighbouring interface pairs. Its defining feature is that the complete collection of gate states and ages is propagated to the same random Brownian first-passage time through the operator-valued first-hit kernel. The construction therefore gives an exact finite-interface representation of the single-particle propagator while retaining the full joint gate-state and age-state space. The layer-occupation formula and the matched-mean Weibull/exponential comparison are subsequent consequences and applications of this principal reduction.

The operator analysis establishes two distinct levels of results. For finite-phase-type gates, we prove a uniform Hilbert-resolvent estimate for the finite-offset generators, strong resolvent convergence on the entire Hilbert space, and operator-norm resolvent convergence at rate \(O(\sqrt{\epsilon})\) uniformly on compact subsets of the right half-plane. For continuous-age Weibull gates, we establish the stationary-age invariant measure and the \(L^2\)-contractivity of the joint age semigroup. The zero-offset joint process preserves the product measure \(dx\,\Pi_N\), so its equilibrium particle density is uniform in space and the equilibrium occupation of layer \(j\) is \(\ell_j/L_{\rm tot}\). The finite-offset interlaced semigroup and resolvent now converge strongly to the zero-offset realization after unitary identification of the invariant Hilbert spaces. For continuous-age Weibull shapes \(k_{r,g}\ge1\), the full zero-offset generator domain is characterized by the no-switch tensor-product generator plus the reset-gain operator, and the algebraic spatial-age sum is a core. The finite-offset Markov realization has the corresponding core in its invariant Hilbert space. For finite-phase gates, the unweighted and invariant-space resolvents are connected by a bounded dense identity embedding, while their unitary identification yields a distinct singular operator. For each fixed finite offset, the unweighted boundary-value operator has a smooth generator core and generates a positive \(C_0\) semigroup on \(L^2(dx\otimes\pi)\). The boundary-matrix sectorial estimate gives a uniform semigroup bound and compact-time strong semigroup convergence to the zero-offset finite-phase process.

The numerical examples demonstrate the spatial reduction and the layer-resolved transport predictions in two- and three-interface Weibull media. Compared with direct space-age finite-volume discretization, the Renewal formulation reduces the tested spatial-age unknown counts by factors of \(6\) and \(5.33\). The stacked full-probe relative Frobenius discrepancies are below \(0.7\%\), while the computed layer-integrated occupation resolvents agree with direct FV to within \(0.38\%\). The layer sums satisfy \(\sum_j\widehat P_j(s)=1/s\) to within \(10^{-12}\). Runtime depends on the implementation and resolution: the corrected two-interface benchmark shows no speed advantage, while the three-interface Block Thomas benchmark is faster at the higher tested age resolution.

The Talbot time-domain reconstruction makes the gate-history dependence explicit. For the sampled N=2 and N=3 Weibull models, first-order Richardson estimates of the zero-offset Renewal trajectories agree with direct space-age FV to within \(0.0812\%\) and \(0.0502\%\). The third-offset check at \(t=1\) gives successive full-vector difference ratios of 2.0102 and 2.0108, and deepest-layer ratios of 2.0118 and 2.0099. The initial gate configuration changes the early-time probability transferred into deeper layers. The separate matched-mean continuous-clock benchmark gives a deepest-layer occupation contrast of -0.580, +0.414, and +3.019 percentage points at \(t=0.5,1,2\), respectively. Age-grid refinement and spatial-grid refinement remain separately quantified.

The results provide a probabilistic and operator-theoretic framework for analysing transport through serial collections of dynamic barriers. They make it possible to relate the diffusion time scales of the layers to the residence-time statistics of the gates and to calculate the resulting single-particle propagator through a finite system of interface sources.

## Reproducibility record

The N=2 and N=3 layer-integrated and time-domain calculations are reproducible from the source, fixed inputs, native numerical arrays, machine-readable results, and provenance records in \`manuscript/code/\`, \`manuscript/figure-data/\`, and \`manuscript/provenance/\`. The time-domain reconstruction uses the fixed Talbot contour at degree 16 for the primary curves and degree 12 at selected times for the contour-order check. The primary time curves use first-order Richardson numerical estimates from epsilon/ell=0.01 and 0.005. The targeted t=1 offset-order check uses epsilon/ell=0.01, 0.005, and 0.0025 at degree 16; the t=12 equilibrium check additionally uses epsilon/ell=0.0025. Direct-FV semigroup evolution uses four and eight spatial cells per layer. Timing values for N=2 and N=3 are separate model-specific benchmarks rather than a controlled scaling curve in \(N\).

The corrected matched-mean control is reproducible from the continuous-clock runner, native paired results and plotting code in `manuscript/verification/figure11_matched_mean/`. The old age-bin arrays remain available as a historical benchmark, not as a matched-mean control. The Talbot contour-node audit is stored alongside the minimal reproduction materials. The independent \(N=2\) finite-dimensional boundary-matrix check is archived in \`manuscript/verification/n2_boundary_matrix/\`, including its exact source, fixed input, native result, and SHA-256 provenance. It verifies the four gate configurations \(CC,CO,OC,OO\), the low-frequency transfer expansions, weighted symmetry, positive capacity matrices, sampled sector invertibility, and high-frequency row diagonal dominance.

## References

[1] P. C. Bressloff, “Renewal Equations for Single-Particle Diffusion through a Semipermeable Interface,” *Physical Review E* **107**(1), 014110 (2023). https://doi.org/10.1103/PhysRevE.107.014110.

[2] P. C. Bressloff, “Renewal Equations for Single-Particle Diffusion in Multilayered Media,” *SIAM Journal on Applied Mathematics* **83**(4), 1518–1545 (2023). https://doi.org/10.1137/23M1545835.

[3] P. C. Bressloff, S. D. Lawley, and P. Murphy, “Diffusion in an Age-Structured Randomly Switching Environment,” *Journal of Physics A: Mathematical and Theoretical* **51**(31), 315001 (2018). https://doi.org/10.1088/1751-8121/aaca7c.

[4] P. C. Bressloff, “Renewal Theory for Brownian Motion across a Stochastically Gated Interface,” *Journal of Physics A: Mathematical and Theoretical* **59**(10), 105003 (2026). https://doi.org/10.1088/1751-8121/ae49c9.

[5] I. Goychuk and P. Hänggi, “Fractional Diffusion Modeling of Ion Channel Gating,” *Physical Review E* **70**(5), 051915 (2004). https://doi.org/10.1103/PhysRevE.70.051915.

[6] R. Nagel and U. Schlotterbeck, “Basic Results on Semigroups on Banach Spaces,” in R. Nagel (ed.), *One-parameter Semigroups of Positive Operators*, Lecture Notes in Mathematics **1184**, Springer, 1986, pp. 1–24. https://doi.org/10.1007/BFb0074922.

[7] B. Kopytko and R. Schevchuk, “Modeling of the Diffusion Phenomenon in Media with Membranes by Generalized Diffusion Processes,” in *Selected Topics in Contemporary Mathematical Modeling*, 2017, pp. 87–108. https://doi.org/10.17512/STiCMM2017.06.

[8] S. Bonaccorsi, F. Colantoni, M. D’Ovidio, and G. Pagnini, “Non-local Boundary Value Problems, stochastic resetting and Brownian motions on graphs,” arXiv:2209.14135v4 [math.PR], 2025. https://doi.org/10.48550/arXiv.2209.14135.

[9] M. Kunze, J. Mui, and D. Ploß, “Elliptic Operators with Non-local Wentzell--Robin Boundary Conditions,” *Journal of Spectral Theory* **16**(1), 197–242 (2026). https://doi.org/10.4171/JST/595.

[10] A. Talbot, “The Accurate Numerical Inversion of Laplace Transforms,” *IMA Journal of Applied Mathematics* **23**(1), 97–120 (1979). https://doi.org/10.1093/imamat/23.1.97.

[11] J. Abate and P. P. Valkó, “Multi-precision Laplace transform inversion,” *International Journal for Numerical Methods in Engineering* **60**(5), 979–993 (2004). https://doi.org/10.1002/nme.995.

[12] J. A. C. Weideman, “Optimizing Talbot’s Contours for the Inversion of the Laplace Transform,” *SIAM Journal on Numerical Analysis* **44**(6), 2342–2362 (2006). https://doi.org/10.1137/050625837.

[13] P. C. Bressloff, “Diffusion in Cells with Stochastically Gated Gap Junctions,” *SIAM Journal on Applied Mathematics* **76**(4), 1658–1682 (2016). https://doi.org/10.1137/15M1045818.

[14] P. C. Bressloff and S. D. Lawley, “Diffusion on a Tree with Stochastically-Gated Nodes,” *Journal of Physics A: Mathematical and Theoretical* **49**(24), 245601 (2016). https://doi.org/10.1088/1751-8113/49/24/245601.

[15] P. C. Bressloff, S. D. Lawley, and P. Murphy, “Effective Permeability of a Gap Junction with Age-Structured Switching,” *SIAM Journal on Applied Mathematics* **80**(1), 312–337 (2020). https://doi.org/10.1137/18M1223940.

[16] P. C. Bressloff, “Renewal Theory for Brownian Motion with Stochastically Gated Targets,” *Journal of Physics A: Mathematical and Theoretical* **59**(11), 115001 (2026). https://doi.org/10.1088/1751-8121/ae4f40.
