# Smooth local cuts for two-arm quantum clocks

[Proof (PDF)](proof.pdf) · [Source](proof.md) · [Checks](results/) · [Work log](log.md)

A written partial solution for [PC-3101](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3101), following [Denis Titov's construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2303) and [our earlier review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2358). For fixed local dimensions and bounded interactions we give a thermal mutual information bound of order $b(1+\beta)^{1/3}$ for every cut with $b$ crossing bonds in this family, without equality of matched-bit costs. The proof is analytic. It does not settle the optimal exponent over all local Hamiltonians.

## Reproduce the finite controls

Run with assertions enabled. Tested with Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0. Floating output can vary in the last digits.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB windows.py
python3 -IB bond.py
python3 -IB finite.py
~~~

* [windows.py](windows.py) checks the failed comparison and the diagonal instruments including hops across the ends of short windows. The last column is the largest row loss times the squared number of internal bonds.
* [bond.py](bond.py) computes the four fixed-bit compressions using exact matrix arithmetic and two noncommuting gates. A deliberately nonunitary gate breaks the identity.
* [finite.py](finite.py) checks the contact comparison on small one-head paths with varying potentials, complex phases and a Bell kernel. Separately, it tests the window estimates on coherent mixed states of one arm restricted to one head with two party runs, including the product-reference property on cores. It is not an exhaustive Gibbs calculation on the full tensor product.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. AI assistance: OpenAI Codex (gpt-6.3-astra xhigh). Text under CC BY 4.0; code and test outputs under Apache-2.0.
