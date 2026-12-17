# Smooth local cuts for two-arm quantum clocks

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions

## Result

This is a partial answer to [Physics Commons PC-3101](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3101). We prove the upper exponent $1/3$ for the full diagonal-cost family of [Denis Titov, #2303](https://github.com/OpenRSI-Foundation/physics-commons/issues/2303), even if positions along a propagation path have different potentials. The cut partition comparison in that submission can fail in this case. We use local diagonal instruments instead. This develops [our review #2358](https://github.com/OpenRSI-Foundation/physics-commons/issues/2358) with an explicit finite bound and a shorter entropy argument.

Use natural logarithms. On a chain of $2n$ sites ($n\ge2$), two arms are indexed $1,\ldots,n$ from their outer ends toward their adjoining central sites. A site has data dimension at most $d$ and a clock with orthogonal symbols $0,*,h_1,\ldots,h_m$ ($m\ge1$). Its left and right bits in arm order are
$$
0=(0,0),\qquad *=(1,1),\qquad h_i=(1,0).
$$
Write $l_j,r_j$ for the bits at position $j$. The Hamiltonian $H=H_0+V$ acts on the **entire** product space. $H_0$ is the sum over the two arms of these terms:

* Arbitrary bounded real diagonal costs of each exterior bit $l_1,r_n$ and each internal pair $(r_j,l_{j+1})$ separately. In particular the costs of $00$ and $11$ need not agree.
* A positive semidefinite color test with nonzero kernel at position 1 when a head is present, zero on non-heads.
* At bond $j,j+1$, the propagation term $\sum_i K_{ji}K_{ji}^\dagger$ with
$$
 K_{ji}=a_j |h_i,0\rangle\otimes I-c_j |*,h_i\rangle\otimes U_{ji}.
$$
Here $a_j,c_j$ are positive bounded weights independent of color, $U_{ji}$ any unitary on the two-site data, and the choices may depend on the arm, size and bond. No uniform lower bound on weights is used.

The central $V$ is zero except on the subspace with two terminal heads. There it acts only on their colors, is positive semidefinite and has nonzero kernel. The tests and bit costs act trivially on data. Take bounded local norms and fixed $m,d$; a common positive scaling gives the card's strength convention. All parameters below are for the Hamiltonian after any such scaling.

**Theorem.** Put $J=\max_j a_j c_j$ over both arms, $q=(m+2)d$, and $\rho=e^{-\beta H}/Z$, $\beta>0$. Color the sites by the two parties $A,B$ and let $b$ count crossing bonds, including the center if cut. For every integer $L\ge1$,
$$
\begin{aligned}
 I_\rho(A:B)\ \le\ & 2\log m+\frac{2\pi^2 J\beta}{(n-1)^2}\\
 &+2(b+2)\left[2(L+1)\log q+2\log(2L+2)
                 +\frac{\pi^2 J\beta}{4L^2}\right].
\end{aligned}\tag{1}
$$
Also $I_\rho\le2n\log q$. For $b\ge1$ take $L=\lceil(1+\beta)^{1/3}\rceil$. Use the size bound if $n\le L$, and otherwise $n-1\ge L$. This gives $I_\rho=O(b(1+\beta)^{1/3})$ uniformly; $b=0$ is trivial.

We do not claim the finer additive bound in (1) of #2303 for unequal costs or determine the exponent for general Hamiltonians. Our result concerns the upper estimate; it needs no expander gap as input. For the relation to the general thermal area law and the lower-bound construction see [Kuwahara, Alhambra and Anshu, Eq. (12)](https://arxiv.org/abs/2007.11174) and [Anshu et al., §§2–3](https://arxiv.org/abs/2609.01605).

## Why deleting propagation can be expensive

Take $n=2$, $m=d=1$, both propagation weights one, initial test and contact zero. On one arm penalize $l_1=0$ and $r_2=1$ by one each, and charge an additional one unless $(r_1,l_2)=00$. Delete just this arm's propagation bond. On the ordered span $(h_1,0),(*,h_1)$ the two Hamiltonians, before and after, are
$$
\begin{pmatrix}1&-1\\-1&2\end{pmatrix},\qquad
\begin{pmatrix}0&0\\0&1\end{pmatrix}.
$$
All other words cost at least one. The other arm cancels from the ratio. Thus $\log(Z_{\rm cut}/Z_0)\ge\beta(3-\sqrt5)/2-\log9$, unbounded even at one cut. This refutes the intermediate trace comparison in §4 of the [original version](https://github.com/DTitovAI/physics-commons-research/blob/f9ee694eed7e9bbfffe7bb7b56f6f276d9d7109a/pc-3101-clock-bound/proof.md), not the final mutual-information inequality. The difference between additive and multiplicative heat-trace errors matters when even the lowest energy can change.

## 1. Comparing with the contact removed

Let $Z_0=\operatorname{Tr}e^{-\beta H_0}$ and $\sigma_0=e^{-\beta H_0}/Z_0$. We adapt the sector and isometry argument of #2303, §§2–3. Its scalar comparison must include the position potentials.

Propagation changes only its own middle bit pair $00\leftrightarrow11$. Therefore the exterior bits, the mismatch flags and the actual bit values at every mismatch specify invariant sectors for both $H_0$ and $H$. Cut the arms into intervals at all mismatches. In each interval bits never increase, with a site's decrease possible only at a head. The endpoints fix whether the interval consists of blanks, of stars, or of stars followed by a single colored head followed by blanks. Include only sectors with consistent endpoints. A mismatched bond has no propagation term on this sector.

Data on different intervals are disjoint. In a moving interval choose the data basis controlled by position and color: identity at its start, and at the next position the previous basis multiplied on the left by the forward unitary for that color. In these coordinates propagation becomes the scalar path operator
$$
 \sum_j (a_j |j\rangle-c_j |j+1\rangle)
           (a_j\langle j|-c_j\langle j+1|)
$$
tensored with the color and data identities. **Add the real diagonal position potential** from all internal bit costs to this scalar operator. The bit values away from a mismatch depend on position, not color. Frozen intervals and exterior or mismatch costs are spectators. The initial test, if present, is unchanged at the first position of an interval beginning at site 1. No other interval has an initial test.

Only sectors with both terminal intervals moving require comparison. Remove identical spectator factors. Let $P$ be the Kronecker sum of the last two scalar operators, $D$ the joint data dimension there. Dropping the positive initial tests and using eigenvalue monotonicity gives decoupled trace at most $m^2D\operatorname{Tr}e^{-\beta P}$.

Take a data-to-colors-and-data isometry $J_0$ adjoining one allowed initial color on each arm (arbitrary if untested). At the terminal pair the conjugated contact has kernel dimension at least $D$, so choose an isometry $J_1$ with image there. Extend the identification $J_0v\mapsto J_1v$ to a unitary and write it as $e^{iK}$ with $K$ Hermitian of norm at most $\pi$. In a terminal interval starting at site 1 put $t(j)=(j-1)/(n-1)$; for a shorter one put $t(j)=1$. Use
$$
 J_x=e^{i t_{\rm left}(j)t_{\rm right}(k)K}J_0
 \quad\text{at }x=(j,k).
$$
It meets every active initial test and the contact, with $\|J_x-J_y\|\le\pi/(n-1)$ on each grid edge.

For each real orthonormal eigenvector $\phi$ of $P$ of eigenvalue $\lambda$ and each vector $v$ of an orthonormal data basis, use the trial vector with components $\phi(x)J_xv$. These form an orthonormal set. The diagonal potentials have exactly their scalar expectations. **Reality** of $\phi$ makes the energy change on edge $xy$ exactly
$$
 a_j c_j\,\phi(x)\phi(y)\|(J_x-J_y)v\|^2.
$$
Since the grid degree is at most four, $\sum_{xy}|\phi(x)\phi(y)|\le2$ over unordered edges. Thus each trial has energy at most $\lambda+2\pi^2 J/(n-1)^2$. Scalar Jensen applied to its spectral measure and summation give coupled trace at least $D\exp(-2\pi^2 J\beta/(n-1)^2)\operatorname{Tr}e^{-\beta P}$. Restoring all factors and summing the sector inequalities proves
$$
 D(\rho\Vert\sigma_0)=\log(Z_0/Z)-\beta\operatorname{Tr}\rho V
 \le 2\log m+2\pi^2 J\beta/(n-1)^2 . \tag{2}
$$
Here and below $D(\cdot\Vert\cdot)$ denotes quantum relative entropy. No sector ground energy is assumed to vanish.

## 2. A local instrument on each window

Treat the two arms separately and split each into maximal runs of a single party. There are at most $b+2$ runs. For every run with at least $2(L+1)$ sites take the first and last $L+1$ sites as two disjoint windows. Keep the sites strictly between those windows as the core of that run. Shorter runs have empty core. With $w$ windows and $s$ omitted sites we have
$$
 w\le2(b+2),\qquad s\le2(b+2)(L+1).
$$

In each window apply a diagonal instrument on the clocks. Its outcome vector on a basis word has one entry per Kraus operator, giving that operator's real multiplier on the word. Use the following disjoint labels:

* If a window-internal bond is mismatched, give amplitude one to the first such bond and its pair value ($01$ or $10$), zero to all other labels.
* Otherwise the $L$ internal pair values are $11$ followed by $00$, either part possibly empty. If $z$ of them are $11$, use amplitudes $\cos(\pi z/(2L))$ for fixing the **last** pair at $00$ and $\sin(\pi z/(2L))$ for fixing the **first** pair at $11$, zero elsewhere.

In particular a nonzero multiplier always implies the stated fixed pair, including when $L=1$. Each vector has unit norm. Every window is local to one party. The joint Kraus operators $M_j$ are products across windows and act as identity on all data. They are Hermitian and satisfy $\sum_j M_j^2=I$. The number $R$ of records is at most $(2L+2)^w$.

We claim
$$
 \left\|\sum_j M_j H_0 M_j-H_0\right\|\le wJ\pi^2/(4L^2). \tag{3}
$$
In clock blocks with data inside each block, the channel multiplies matrix entries by inner products of the corresponding unit record vectors. It therefore preserves the diagonal costs and the initial tests, including their color mixing. A hop preserves every mismatch and leaves unchanged every middle pair but its own. In particular, a hop crossing a window endpoint does not affect the record. A hop internal to a window can only affect it in the all-matched case, and then changes $z$ by one. The loss of overlap is $1-\cos(\pi/(2L))$. In an all-matched window there is at most one head, hence at most two internal moves from a fixed clock word, each with data block of norm at most $J$. Sum over windows and use $1-\cos x\le x^2/2$. This bounds the block row sums of norms, and Hermiticity gives the same column bound. Applying the scalar Schur estimate to the matrix of block norms gives (3). The number of other heads elsewhere in the chain does not enter.

## 3. Branch compression, not deletion

For every positive-probability branch put $p_j=\operatorname{Tr}M_j\rho M_j$, $\rho_j=M_j\rho M_j/p_j$. Let $P_j$ impose **only** the two fixed bits on the selected bond of each window, not all other conditions defining the measurement outcome. This is a product of nonzero on-site projections, and $\rho_j$ is supported in its range. Let $H_j$ be the compression of $H_0$ to this product space and let $\sigma_j=e^{-\beta H_j}/Z_j$ on it. By the min-max principle each ordered eigenvalue from the bottom of the compression is at least the corresponding one of $H_0$. Hence $Z_j\le Z_0$; no operator monotonicity of the exponential is invoked.

The compressed Hamiltonian splits at every selected bond. The diagonal cost there is constant. On a mismatch the propagation vanishes. With pair $00$ the right site must be blank; only the left head projection with weight $a_j^2$ remains (here the subscript denotes the bond). With $11$ the left site must be a star; only the right head projection with weight $c_j^2$ remains since $U_{ji}U_{ji}^\dagger=I$. All other terms act on one side of this bond. The two arms were already independent in $H_0$.

Every run core is separated from all other runs by these splits. Although some components without cores can straddle parties, the reduction of $\sigma_j$ to the union $A_c B_c$ of the cores is a product across parties. By data processing of relative entropy and the product-reference identity, $I_{\rho_j}(A_c:B_c)\le D(\rho_j\Vert\sigma_j)$. Adding back the omitted sites increases mutual information by at most twice their log dimension (chain rule and the two conditional entropy bounds). Thus
$$
 I_{\rho_j}(A:B)\le D(\rho_j\Vert\sigma_j)+2s\log q. \tag{4}
$$
Empty cores and the case of no windows are allowed.

## 4. Entropy without a postselection assumption

The averaged marginal on $A$ is the output of its own unital channel on $\rho_A$, since the local instrument on $B$ is trace preserving after summing. Its entropy is at least $S(\rho_A)$, by data processing against the maximally mixed state. The entropy of a mixture is at most the Shannon entropy of its labels plus the average entropy. Consequently
$$
 S(\rho_A)\le H(p)+\sum_jp_j S((\rho_j)_A)
$$
and likewise for $B$. We can keep the **original** joint entropy in the subtraction.

Using (4), $Z_j\le Z_0$ and (3) in sequence,
$$
\begin{aligned}
 I_\rho(A:B)
 &\le 2\log R+2s\log q-S(\rho)
  +\sum_jp_j \big[D(\rho_j\Vert\sigma_j)+S(\rho_j)\big]\\
 &\le 2\log R+2s\log q-S(\rho)+\log Z_0
       +\beta\operatorname{Tr}\rho\sum_jM_j H_0 M_j\\
 &\le 2\log R+2s\log q+D(\rho\Vert\sigma_0)
          +\beta wJ\pi^2/(4L^2).
\end{aligned}
$$
The branch entropies cancel exactly. Inserting (2) and the bounds on $R,s,w$ proves (1). The estimate uses neither a lower bound on a sector partition function nor a claim that conditioning leaves the original mutual information unchanged.
