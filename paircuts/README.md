# Pairing complements in the coprime divisor problem

Juan Camilo Osorio Oviedo · 27 December 2026

[Manuscript (PDF)](paircuts.pdf) · [LaTeX](paircuts.tex) · [Verifier](check.py) · [Certificate](certificate.json) · [Research record](../RESEARCH.md)

For a squarefree integer with $k$ distinct prime factors, the number of coprime adjacent pairs in the full ordered divisor list is at most

$$
k^{9/14}(k+1)^{5/14}\sigma^k,\qquad
\sigma=\left(\frac{235106677411957}{42283683900000}\right)^{5/14}<1.84546.
$$

This further improves the [single-gap bound](../translations/translations.pdf). The present note includes all arguments for the new bound. Section 3 uses two complements and the length ordering of the original gaps. For disjoint subset pairs with distinct starts and a common difference, the proof gives $\sigma^k$ with no polynomial factor. The exact growth in [Erdős 1100(iii)](https://erdosproblemaday.com/problem/1100) remains open.

## Reproduction

From this directory use Python 3.10 or later with assertions enabled and TeX Live with newtx and Source Sans Pro.

~~~sh
python3 -B check.py
latexmk -pdf -outdir=build paircuts.tex
~~~

The standard-library program checks all constants by integer and rational arithmetic. It compares its output against the saved certificate. The rational matrix is checked entrywise against the symmetric product matrix by squaring the diagonal entries and raising the off-diagonal entries to the fourth power. The final comparison raises the bound to the fourteenth power.

The finite tests run separately on 461 sorted vectors of lengths 1 to 5 with entries in the integers from −2 to 3. For each vector the program selects one family of nonoverlapping gaps by increasing right endpoint if any positive gap exists. For each available shift it also selects one pair per start. The code checks the recovery identities and the quadratic-form estimate on 456 gap families and 5,871 shift families. These examples illustrate the general proof. The numerical search used to select the rows is unnecessary for verifying the result.

OpenAI Codex developed the arguments, text and programs. Two independent AI reviewers checked the proof. Human peer review is outstanding.
