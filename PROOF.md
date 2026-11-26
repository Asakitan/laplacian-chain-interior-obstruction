# An interior-cut obstruction for combinatorial-Laplacian transfer on complete layered chains

**Byline:** Chain.Ren · Independent research  
**Version:** [proof-v1.0.0](https://github.com/Asakitan/laplacian-chain-interior-obstruction/releases/tag/proof-v1.0.0) · 2026-11-27 (Australia/Sydney). OpenAI Codex contributed to the derivation, exposition and checks.

Let $C(b_0,\ldots,b_d)$ have disjoint independent layers $V_0,\ldots,V_d$ of positive sizes $b_i$, and all possible edges between successive layers, with no other edges. The Hamiltonian is the **combinatorial** Laplacian $L=D-A$ of this simple graph. Laplacian perfect state transfer (LPST) from $u$ to $v$ means $e^{itL}e_u=\gamma e_v$ for some $t>0$ and $|\gamma|=1$.

**Theorem.** If $d\ge3$ and some interior layer has size one, LPST is impossible between any two *distinct layers*. On every such chain with $d\ge3$ (without the size-one hypothesis), interlayer LPST can therefore occur only from one extreme layer to the other, with both extremes singletons and all interior layers of size at least two.

**Resource consequence.** For every complete layered chain, any LPST pair at graph distance $\delta\ge3$ requires at least $2^{\lfloor\delta/2\rfloor+1}$ vertices. This excludes polynomial-size chains at unbounded transfer distance even when the sites can be chosen anywhere. [Osborne and Houck, §5](https://arxiv.org/html/2611.21567v1) suggested looking for an interior obstruction; their Theorem 4.9 gives the exponential bound under an almost equitable distance partition. Here our new assertion is the placement obstruction that brings *every* far-separated chain pair within the hypotheses of their bound.

## 1. The low-frequency quotient mode separates any two layers

Functions constant on each layer form an invariant subspace of $L$. Identify a layer function with its values $f_i$, using inner product $\sum_i b_i f_i g_i$. Its norm squared is $\sum_i b_i f_i^2$, and its energy is $\sum_{i=0}^{d-1}c_i(f_{i+1}-f_i)^2$, where $c_i=b_i b_{i+1}$. Thus in Euclidean layer coordinates $x_i=\sqrt{b_i} f_i$ the compressed Laplacian is $J=B^\top B$, where
$$
(Bx)_i=\sqrt{c_i}\left(x_{i+1}/\sqrt{b_{i+1}}-x_i/\sqrt{b_i}\right),\qquad 0\le i<d.
$$
The kernel is one-dimensional and consists of constant layer values. The nonzero spectra of $B^\top B$ and $B B^\top$ coincide. The latter matrix is tridiagonal with strictly negative adjacent off-diagonals. For a sufficiently large scalar $K$, $KI-B B^\top$ is nonnegative and irreducible, so its largest eigenvalue has a strictly positive eigenvector by Perron–Frobenius. Equivalently, there is an eigenvector $y>0$ for the smallest eigenvalue $\lambda$ of $B B^\top$, which is positive since $B$ has rank $d$. Taking $x=B^\top y$ gives $Jx=\lambda x$ and $Bx=\lambda y>0$. Consequently $f_i=x_i/\sqrt{b_i}$ is strictly increasing. Lifting $f$ gives an actual $L$-eigenvector, not merely a test function. It vanishes in at most one layer. Here $\lambda$ is the first positive *quotient* eigenvalue; it need not be the first positive eigenvalue of the full graph.

## 2. A singleton interior layer forces this eigenvalue below one

Let $b_k=1$, $0<k<d$. Write $\ell=\sum_{i<k} b_i$ and $r=\sum_{i>k} b_i$. Take layer values $r$ on the left, $0$ at $k$, and $-\ell$ on the right. This function is orthogonal to constants. Its energy is $b_{k-1}r^2+b_{k+1}\ell^2$ and its squared norm is $\ell r^2+r\ell^2$. By the variational principle,
$$
0<\lambda\le
\frac{r}{\ell+r}\frac{b_{k-1}}{\ell}
+\frac{\ell}{\ell+r}\frac{b_{k+1}}{r}<1.
$$
Both ratios are at most one. Since $d\ge3$, at least one side contains a layer beyond the neighbor of $k$, so one ratio is strictly below one. This Rayleigh argument is the cut estimate underlying the proof of Osborne–Houck Theorem 4.9; the monotonic quotient mode in §1 supplies the support information for arbitrary pairs of layers.

## 3. The spectral-support contradiction

For completeness, LPST forces *all* eigenvalues in the support of $e_u$ or $e_v$ to be integers. Projecting the evolution identity to a real eigenspace gives $e^{it\theta}E_\theta e_u=\gamma E_\theta e_v$. Hence the two supports agree. Since the connected graph's constant eigenvector has identical nonzero entries at $u$ and $v$, $\gamma=1$. The projections are real, so $e^{it\theta}=\pm1$ for each supported eigenvalue and $t\theta/\pi$ is an integer. The minimal monic polynomial annihilating $e_u$ under $L$ has rational coefficients: it is the unique relation at the first linear dependence of the integer Krylov vectors $e_u,Le_u,\ldots$. By the spectral decomposition its roots are exactly the distinct support eigenvalues, each simple. Their sum is therefore rational and positive (a connected nontrivial graph has a positive supported eigenvalue). Since all are integer multiples of $\pi/t$, that factor is rational. Each support eigenvalue is a rational algebraic integer, thus an integer.

If $u$ and $v$ lie in different layers, the eigenvector of §1 is nonzero at one of them. Therefore $\lambda$ belongs to at least one of their supports. By §2 it lies strictly between zero and one, contradicting LPST. This proves the first assertion.

For LPST between different layers, the receiving layer must be a singleton: otherwise a permutation within that layer fixes $u$, commutes with $L$, and moves $v$, which is inconsistent with the transfer identity. The argument also applies to the sending layer, using reverse evolution $e^{-itL}e_v=e_u$. The first part of the theorem thus rules out any interior layer as sender or receiver, and even rules out an interior singleton elsewhere. ∎

## 4. Applying the resource bound and interpreting its scope

Two vertices in the same layer are at distance at most two. At distance $\delta\ge3$, the preceding result requires the two terminal singleton layers and hence $\delta=d$. The distance partition from the singleton in $V_0$ is precisely $V_0,\ldots,V_d$. It is equitable (in particular almost equitable) because every vertex in a given layer has the same number of neighbors in each other layer. The LPST vertex bound of [Osborne–Houck, Theorem 4.9](https://arxiv.org/html/2611.21567v1) gives the stated consequence, and connectedness gives at least $2^{\lfloor\delta/2\rfloor+1}-1$ edges. This does not classify transfer *within* a layer, assert that the necessary terminal configuration suffices, or rule out antipodal LPST in exponential-size chains.

[verify.py](verify.py) independently computes the cut quotient from the edges of small chains and checks the formula of §2 with rational arithmetic. The proof for all sizes does not depend on these finite checks.
