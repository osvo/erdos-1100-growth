# An improved upper bound for coprime adjacent divisors

Juan Camilo Osorio Oviedo · 27 December 2026

[Proof (PDF)](translations.pdf) · [LaTeX](translations.tex) · [Python](check.py) · [Certificate](certificate.json) · [Research record](../RESEARCH.md)

This is a partial result on [Erdős 1100(iii)](https://erdosproblemaday.com/problem/1100). Let $g(k)$ denote the maximum number of coprime neighboring pairs in the full divisor list of a squarefree integer with $k$ distinct prime factors. We prove

$$
g(k)\le k^{5/7}\rho^k,\qquad \rho=1.8583897274\ldots<1.85839.
$$

The proof also gives $\rho^k$ for the number of distinct starts of disjoint subset pairs of prescribed difference under any real weights. Here the two sets in a pair are disjoint. Different pairs can reuse coordinates. The [first note](../gaps1100.pdf) on the limit is independent of this argument.

## Reproduce

Run from this directory with Python 3.10 or later and a TeX Live installation including newtx and Source Sans Pro.

~~~sh
python3 -B check.py
latexmk -pdf -outdir=build translations.tex
~~~

The program computes the three positive integer margins in Section 3. It compares the complete output with the saved certificate. Only the displayed decimal approximation uses non-integer arithmetic.

As a separate finite test, the program considers every nondecreasing weight vector of lengths 1 through 6 over the integers from −2 to 3. These 923 vectors suffice up to coordinate permutations on this grid. For each vector it enumerates all ordered disjoint subset pairs and multiplies the summands by $W^{k/2}$ to work with integers. Weighted interval scheduling gives the maximum in case (A) of Lemma 2. Taking the largest weight for each start at each fixed shift gives the maximum in case (B). Squaring both sides makes each bound an integer comparison.

Two negative controls illustrate why the hypotheses matter. Taking every pair with $a_s<b_s$ for six weights all equal to one violates the weighted bound of (A) if overlap is allowed. Taking all three pairs for the single zero weight violates the bound of (B) if starts may repeat. The general proof is analytic.

OpenAI Codex developed the arguments, manuscript and code. The research record summarizes the independent AI reviews. Human peer review is outstanding.
