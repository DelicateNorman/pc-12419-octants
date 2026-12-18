# An inverse-square gap for finite sets of qubit POVMs

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-12419 / Partial solution / 18 December 2026

## 1. Result

Let $\eta_{k,2}$ denote the largest visibility guaranteed to make **every** family of $k$ finite qubit POVMs jointly measurable under depolarization [1,2]. There is no bound on the finite number of outcomes. We obtain the constructive estimates
$$
 \boxed{\displaystyle
 \eta_{k,2}\ \ge\ \frac{1}{2(1-1/(8R_k))},\qquad
 R_k=3k^2-5k+3,\quad k\ge2 .
 } \tag{1}
$$
In particular $\eta_{k,2}-1/2\ge 1/(16R_k-2)$, of order $k^{-2}$ as a **guarantee**, not a claim of optimal order. For $k=5$ this gives $212/423$. A different construction gives
$$
 \boxed{\displaystyle
 \eta_{4,2}\ \ge\ \frac{55}{4+18\sqrt{34}}
 =0.5047856705\ldots\ >\frac{54}{107}.} \tag{2}
$$

**Comparison.** We build on Renner's octant representation [3] and Qingyun Qian's [4, §5]. Qian obtains a strictly positive gap for all finite $k$, including $54/107$ at four and a gap of order $k^{-3}$ for large $k$. Specifically the spherical bound there is $1/(2-2/((2k-1)N+2))$ with $N=6k(6k-1)+2$. Equation (1) improves that term since $8R_k<(2k-1)N+2$. The other terms of [4] are below $1/2$ for $k\ge5$: in particular $\sqrt{k}-(k^2/3-k)/[\sqrt{k}(k+\sqrt{k})^2]>\sqrt{k}-1/(3\sqrt{k})>2$. For $k=2,3$ the sharp $1/\sqrt{k}$ guarantees already follow from earlier work [5]. For $k=4$ the numerical values $0.5437$ and $0.5547$ in [6, Table I] refer to **projective** qubit measurements. The planar projective result [7, Corollary 3] is also a different restriction. Our bounds do not identify optimizers or give the general answer for $d>2$.

## 2. Completing a positive tuple family

By spectral refinement and subsequent merging of labels it suffices to handle rank-one effects. The noise map is linear, including its trace term. Discard zero effects and write
$$
 E_{ia}=p_{ia}(I+n_{ia}\cdot\sigma),\qquad
 |n_{ia}|=1,\quad \sum_a p_{ia}=1,\quad \sum_a p_{ia} n_{ia}=0 .
$$
Here $i$ is a setting and $\sigma$ the vector of Pauli matrices. The target effects are $p_{ia}(I+\eta n_{ia}\cdot\sigma)$.

Suppose we have positive semidefinite matrices indexed by outcome tuples whose marginals have the correct vector parts but scalar parts short by $b_{ia}\ge0$. These deficits sum to the same $b$ for every $i$, since the total matrix does not depend on where one marginalizes. If $b>0$, add to tuple $\mathbf a$ the effect
$$
 b I \prod_{i=1}^k (b_{i a_i}/b).
$$
It has marginal $b_{ia}I$. If $b=0$, no repair is needed. This proves compatibility and gives a normalized finite parent. It is not necessary to preserve the scalar distribution on **tuples**.

\newpage

## 3. Removing isotropic mass one octant at a time

Use probability area $\mu$ on the unit sphere. We use [3, Eqs. (7), (9), (14) and Appendix C] as an input: for each setting there is an orthonormal frame and a stochastic response $r_{ia}(z)$ constant on each of its eight octants such that
$$
 \int r_{ia}(z)(I+z\cdot\sigma)\,d\mu(z)
 =p_{ia}(I+\tfrac12 n_{ia}\cdot\sigma).
 \tag{3}
$$
The frames may differ between settings. In [3] the weight in the original rank-one effect is $2p_{ia}$ in our notation. The ability to use just one frame for all outcomes of a setting is essential.

Intersect the octant partitions and ignore zero-area boundaries. For a common cell $C$ write
$$
 m_C=\mu(C),\qquad v_C=\int_C z\,d\mu(z).
$$
Then $|v_C|\le m_C(1-m_C)$. Indeed in the direction of $v_C$ the projection of a uniform point is uniform on $[-1,1]$, and the largest integral on a set of mass $m_C$ is obtained from $[1-2m_C,1]$. The bound is automatic for zero vector. Thus the following effects are positive semidefinite:
$$
 H_C=(m_C-m_C^2)I+v_C\cdot\sigma .
 \tag{4}
$$
The loss of scalar mass $m_C^2$ in (4) is intentional. A uniform rescaling based on the *smallest* cell would not be useful, since some cells can be arbitrarily small.


### Counting inside a single octant

Fix an open octant $O$ of one frame. Radially project it onto the open triangle where the three positive coordinates in that frame sum to one. Great circles cut the triangle by straight lines. Count distinct lines crossing the open triangle. With $l=k-1$ other frames there are at most $3l$ lines. The cell count is at most one plus the number of lines plus the number of pairs crossing inside: insert one line at a time. For parallel, repeated, concurrent and boundary incidences this is still an upper bound.

Within one other frame there is at most one interior crossing. The pairwise intersections of its three great circles lie on its coordinate axes, and no two perpendicular points lie in the same open octant. Between two other frames there are at most six crossing pairs. In fact, on one line of the first frame, at most two of the three coordinates in the second frame can change sign in the open triangle. Otherwise two points of that line within the triangle, on opposite sides of all three zeros, would have negative inner product, whereas it is positive. A coordinate vanishing identically gives no proper crossing. Thus there are at most
$$
 1+3l+l+6\binom{l}{2}=R_k
$$
cells inside $O$. If lines coincide, assign a distinct line to just one of its generating frames before counting.

### Uniform outcome-wise gain

Cauchy–Schwarz inside each $O$ gives $\sum_{C\subset O}m_C^2\ge(1/8)^2/R_k$. Set $\delta=1/(8R_k)$. Since responses are nonnegative and constant on their own octants, (3) implies
$$
 d_{ia}:=\sum_C m_C^2 r_{ia}(C)
 \ge \delta\sum_C m_C r_{ia}(C)=\delta p_{ia}
$$
for **every single outcome**, even of arbitrarily small probability.


Take positive tuple matrices
$$
 G_{\mathbf a}^{(0)}=\frac1{1-\delta}\sum_C H_C\prod_i r_{i a_i}(C).
$$
By (3)–(4), summing away other labels gives the desired vector at visibility (1) with scalar deficit $(d_{ia}-\delta p_{ia})/(1-\delta)$. Complete as in §2. This proves (1). For the actual family one can use the larger $\delta=\min_{ia}d_{ia}/p_{ia}$ by the same proof; all cells have mass at most $1/8$ and this ratio is at most $1/8$.

\newpage

## 4. A different parent for four measurements

Draw one label at each setting independently with probabilities $p_{ia}$, and denote the corresponding random unit vectors by $n_i$. Write $S=\sum_{i=1}^4 n_i$ and $r=|S|$. At visibility $\eta$, consider the tuple matrices
$$
 G_{\mathbf a}^{(0)}=
 \eta\left(\prod_i p_{i a_i}\right)(r I+S\cdot\sigma).
$$
They are positive semidefinite. The vector parts of their marginals are correct since $\mathbb E[S\mid a_i=a]=n_{ia}$. By §2 it suffices that
$$
 \eta\,\mathbb E[r\mid a_i=a]\le1\qquad\text{for every }i,a.
 \tag{5}
$$
An unconditional expectation alone would not suffice.

**Conditional moments.** We use the variance idea of [4, §5] directly at each fixed label. For the rest of this section all expectations are conditional on that label; at most one vector has nonzero mean and independence persists. Set $A_i=\mathbb E[n_i n_i^\top]$. Then
$$
 \mathbb E r^2=4,\qquad
 \mathbb E(r^2-4)^2=4\sum_{i<j}\operatorname{Tr}(A_i A_j)
 \ge 2(16/3-4)=8/3.
$$
Indeed in $r^2-4=2\sum_{i<j}n_i\cdot n_j$ different unordered pairs give zero cross expectation: at least one unpaired variable is centered. The bound uses $\operatorname{Tr}A_i^2\le1$ and $\operatorname{Tr}(\sum A_i)^2\ge16/3$, since the matrices are positive with trace one in dimension three.

**Endpoint majorant.** For $0\le r\le4$ and $m>0$ take the quadratic in $r^2$
$$
 P_m(r)=m+\frac{r^2-m^2}{2m}
       -\frac{(r^2-m^2)^2}{2m(4+m)^2}.
$$
Then
$$
 P_m(r)-r=\frac{(r-m)^2(4-r)(4+r+2m)}{2m(4+m)^2}\ge0.
$$
Its negative fourth-power coefficient lets us insert the lower bound $\mathbb E r^4\ge56/3$. Choose $m=\sqrt{34}/3$. To evaluate, use a scalar comparison law with probabilities $54/55$ at $m$ and $1/55$ at $4$. Its second and fourth moments are exactly $4$ and $56/3$, so
$$
 \mathbb E r\le\mathbb E P_m(r)
 \le\frac{54m+4}{55}=\frac{18\sqrt{34}+4}{55}.
$$
This proves (2) by (5). The scalar comparison is tight for these moment constraints; we do not assert that this two-point law occurs for physical measurements.

\newpage

## 5. Reproduction and limits of the checks

There is no official checking program. The accompanying symbolic and rational tests verify the majorant, the two-point law and a four-setting parent at the slightly smaller rational visibility $50478/100000$, still above $54/107$. They check the two moment estimates conditional on each label, upper-rounding the norms before scalar completion. All 54 effects are positive semidefinite and all 11 marginal equations hold exactly.

A separate numerical test implements §3 using spherical polygons. It uses five rotated tetrahedral POVMs. In each frame take the four unit vectors $s/\sqrt3$ for sign triples $s$ of product $+1$. On a matching-parity octant mix the matching label with probability $(2\sqrt3-1)/3$ and uniform output otherwise. On an opposite-parity octant choose uniformly among the three labels other than the antipode. This realizes (3): conditional on a label the two parities have equal weight. The mean octant sign vector is half the sum of $(2\sqrt3-1)s/3$ and $s/3$, hence $s/\sqrt3$. The spherical centroid contributes another factor $1/2$.

The numerical test clips octants by hemispheres, sums spherical triangle areas and uses $\tfrac12\oint z\times dz$ for the vector area. It rebuilds all $4^5$ tuple effects, tests positivity and compares the 20 marginal matrices including in repeated-frame cases. These instances illustrate the construction; the proof relies on the general octant theorem of [3] and the preceding inequalities.

## References

1. [Physics Commons PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419), extremal measurement incompatibility under depolarizing noise.
2. S. Designolle, M. Farkas and J. Kaniewski, [Incompatibility robustness of quantum measurements: a unified framework](https://arxiv.org/abs/1906.00448), Eq. (22).
3. M. J. Renner, [Compatibility of Generalized Noisy Qubit Measurements](https://arxiv.org/abs/2309.12290), especially Appendix C, Eqs. (C2)–(C5).
4. Q. Qian, [PC-12419 #2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963), [§5: variance and spherical bounds](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-012419-incompatibility/proof.md).
5. S. Designolle, [Most incompatible measurements and sum-of-squares optimisation](https://arxiv.org/abs/2509.10381), Eq. (27) and following discussion in the arXiv version.
6. J. Bavaresco et al., [Most incompatible measurements for robust steering tests](https://arxiv.org/abs/1704.02994), Table I.
7. E. Chitambar and Y. Zhang, [Destroying and Preserving Measurement Incompatibility over a Quantum Channel](https://arxiv.org/abs/2610.06642), Corollary 3.
