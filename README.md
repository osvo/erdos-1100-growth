# The exponential rate of coprime adjacent divisors

**Current lower bound** · [Redundant digits (PDF)](highblocks/highblocks.pdf) · [Source](highblocks/highblocks.tex) · [Exact certificate](highblocks/certificate.json) · [Block search](highblocks/search.py)

The [fifth note](highblocks/) gives $g(k)\gg\beta^k$, where $\beta=1.6382603484\ldots$ is the sixth root of the largest real zero of $X^3-20X^2+13X-2$. A four-state rule counts a family of disjoint neighbors even when several digit expansions represent the same sum.

**Earlier lower bound** · [Beyond Fibonacci (PDF)](carrylower/carrylower.pdf) · [Source](carrylower/carrylower.tex) · [Exact certificate](carrylower/certificate.json) · [Block search](carrylower/search.py)

The [fourth note](carrylower/) proves $g(k)\gg\beta^k$ with $\beta=((19+\sqrt{329})/2)^{1/6}=1.62729184785\ldots$. This exceeds the golden ratio. The proof counts carries between blocks of six prime weights. An exact example with 13 certified primes has 370 coprime adjacencies among its 8192 divisors.

**Current upper bound** · [Pairing complements (PDF)](paircuts/paircuts.pdf) · [Source](paircuts/paircuts.tex) · [Rational certificate](paircuts/certificate.json)

For every $k\ge1$ the [third note](paircuts/) proves $g(k)\le k^{9/14}(k+1)^{5/14}\sigma^k$ with $\sigma=1.8454587321\ldots<1.84546$. It gives a self-contained proof of the strongest bound in this repository.

[Second note (PDF)](translations/translations.pdf) · [Source](translations/translations.tex) · [Integer checks](translations/check.py)

For every $k\ge1$ the second note proves $g(k)\le k^{5/7}\rho^k$ with $\rho=1.8583897274\ldots<1.85839$. The proof uses translated subset sums and is independent of the limit theorem in the first note.

Juan Camilo Osorio Oviedo · 27 December 2026

[Manuscript (PDF)](gaps1100.pdf) · [LaTeX source](gaps1100.tex) · [Research record](RESEARCH.md) · [Reproduce the checks](run.py)

This is a **partial result** on [Erdős problem 1100(iii)](https://erdosproblems.ai/wiki/problems/divisors/E1100). For each squarefree integer with $k$ prime factors, sort its divisors and count the neighboring pairs that are coprime. Write $g(k)$ for the largest possible count.

## Results

Theorems 1 and 3 prove that $g(k)^{1/k}$ converges to a number $\gamma$. They give a finite optimization problem $h(k)$ for each $k$ such that

$$
\gamma=\sup_{k\ge 1} h(k)^{1/k}, \qquad g(k)\le (4k-1)\left(1+\left\lfloor\log_2(k^{1+k/2})\right\rfloor\right)\gamma^k .
$$

The same exponential rate holds if one counts only a single layer of divisors with a common number of prime factors. For each fixed $k$ and $\varepsilon>0$, all sufficiently large $X$ permit a realization of the optimal single layer with primes in $[X,(1+\varepsilon)X]$.

The first note quotes the classical upper base $3/2^{2/3}=1.88988\ldots$. The [second](translations/) and [third](paircuts/) notes improve it. The [fourth](carrylower/) and [fifth](highblocks/) notes improve the Fibonacci lower bound. Using the fifth note's notation for $\beta$ gives

$$
1.6382603484 < \beta\le\gamma\le\sigma<1.84546.
$$

The exact base and the order of $g(k)$ up to constant factors remain open.

## Reproduction

Use Python 3.10 or later, with assertions enabled. The programs use only the standard library. The PDFs were built with TeX Live, latexmk, newtx and Source Sans Pro.

~~~sh
python3 -B highblocks/check.py
python3 -B highblocks/search.py
python3 -B carrylower/check.py
python3 -B carrylower/search.py
python3 -B paircuts/check.py
python3 -B translations/check.py
python3 -B run.py
python3 -B check_amplification.py
python3 -B independent.py
latexmk -pdf -outdir=build gaps1100.tex
(cd carrylower && latexmk -pdf -outdir=build carrylower.tex)
(cd highblocks && latexmk -pdf -outdir=build highblocks.tex)
~~~

* [small.py](small.py) regenerates the [upper certificates](small.csv) for $h(1),\ldots,h(4)$ using all allowed sorted primary weight profiles.
* [checks.py](checks.py) supplies matching lower witnesses, tests the main constructions and checks a ten-prime example against all 1,024 divisors. [The data](checks.json) label a subset by a bit mask starting with the least significant bit. Each construction row gives the starts $s,t$ and the two masks.
* [check_amplification.py](check_amplification.py) independently implements the main transformations and checks small cases of $g$. The values $1,2,4,7$ for $g$ and $1,2,3,6$ for $h$ refer to different functions.

[independent.py](independent.py) checks the auxiliary maxima by a second implementation using bit masks. It also verifies the ten primes and the full ordering of their divisors.

OpenAI Codex developed the proofs, text and code. The internal adversarial reviews were by AI agents. Human peer review and formal verification are outstanding.
