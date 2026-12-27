# Research record

27 December 2026 · Erdős 1100(iii) · Partial result for external review

## Question and status

Given the divisors of a squarefree number in increasing order, count the adjacent pairs with gcd one. The maximum for exactly $k$ distinct prime divisors is $g(k)$. Erdős asks for its growth. The [Formal Conjectures formulation](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1100.lean) asks for the order up to multiplicative constants. The first two parts have earlier answers.

[The note](gaps1100.pdf) proves existence and a finite-system supremum formula for the exponential base. It also proves equality of this base with that obtained using only one cardinality layer. The formula does not supply a numerical value for the base or an effective error bound for truncating the supremum.

## Prior work and checks of scope

* [Erdős, 1981, p. 173](https://www.renyi.hu/~p_erdos/1981-33.pdf#page=3) already describes the subset-sum formulation and bounds with Simonovits. [Erdős and Tenenbaum, 1989](https://www.renyi.hu/~p_erdos/1989-37.pdf) prove the classical exponential upper estimate and results on the other questions.
* [Chevyrev, Searles and Slinko](https://arxiv.org/pdf/1103.3938), Definitions 4 and 5 and Theorem 3(a), imply the Fibonacci lower bound. The distinction between critical and flippable pairs matters. The [problem wiki](https://erdosproblems.ai/wiki/problems/divisors/E1100) already explains the link to this question.
* [Ross](https://zenodo.org/records/20769000) studies within-layer adjacencies in a band of nearly equal weights. The note here uses a deterministic comparison to the unrestricted maximum at exponential scale.
* [javiergp](https://github.com/javiergp/erdos-1100/blob/main/PROOF.md) treats exact small values and a counting relaxation. [Balsa](https://erdosproblemaday.com/submission/lt7zod) supplies finite lower witnesses. The finite table here concerns a separate auxiliary parameter.
* I checked the [Erdős Problem a Day entry](https://erdosproblemaday.com/problem/1100), the [community catalog](https://github.com/teorth/erdosproblems), the above sources and public searches for exponential rates of coprime adjacent divisors and critical pairs in representable comparative probability orders. I found no earlier demonstration of the common limit in Theorem 1. Priority remains subject to independent verification.

## Route to the result

A direct product of two lists need not preserve adjacency. With lexicographic ordering, many additional sums can lie between the desired two endpoints. Starting from exactly equal primary sums without any secondary ordering also leaves the required pair unspecified. The useful information is the last set of one class and the first set of another. Rounding at a fixed gap scale preserves these two extreme positions. A common integer shift can then be shared by many transitions.

A single added coordinate merges the selected classes and places their two endpoints next to one another. It can change the cardinality difference. Two blocks in opposite secondary orders and a choice between two additional coordinates cancel that difference. The proof only needs a polynomial loss from selecting common endpoint sizes.

## Adversarial review and reproduction

Two AI reviewers independently received the mathematical arguments without a proposed verdict. They checked integer compression, the rounding inequalities, the sign and size of the added weights, the count of distinct starts, the passage to a single layer and the limiting argument. A reviewer noted that a vector with distinct sums in the chosen layer alone can have ties in the preceding layer after appending a coordinate. The manuscript requires all subset sums to be distinct and explains the initial generic perturbation. It also makes the dependence on the fixed interval width and on $k$ explicit.

The limit proof is analytic. The independent check in [check_amplification.py](check_amplification.py) includes mixed secondary signs, zero primary coordinates and a second two-block example. [run.py](run.py) checks the four exact auxiliary maxima, the two-block construction, all 1,024 divisors of a ten-prime example and dyadic rounding on 17,830 eligible pairs from 2,441 vectors. Decimal exponentials suggest prime candidates. Integer comparisons, gcd and trial division certify the example. No machine-checked proof or human peer review is claimed.

## New bound via translations

The [second note](translations/translations.pdf) gives the strict upper base $\rho<1.85839$, improving $3/2^{2/3}$ from [Erdős and Tenenbaum, Theorem 1](https://www.renyi.hu/~p_erdos/1989-37.pdf). I also checked [Ross's upper bound](https://zenodo.org/records/20767146), [MathWorld](https://mathworld.wolfram.com/CoprimeConsecutiveDivisors.html), the problem wiki, and searches under both divisor terminology and comparative probability orders. I found no earlier bound below this classical base. Independent checks of priority are welcome.

Initially I restricted translations to subsets of the unused coordinates. Allowing small integer translations on every coordinate improves the estimate. The overlap at a cut is controlled because for a fixed translation the cut specifies at most one original interval. The endpoints specify the translation by coordinatewise minimum. A tree of cuts gives a direct bound for the original gaps, avoiding rounding. A fixed difference gives an even shorter grouping argument.

Two reviewers were independently given both cases of the mathematical argument without a suggested verdict. They tested the recovery map, collisions of projected sums, signed and zero weights, touching gaps, the case of zero shift and the integer certificate. They reported no outstanding objections. Their separate exploratory tests used 220 and 340 weight vectors, with overlap. The public [integer check](translations/check.py) uses an additional grid of 923 sorted vectors and includes two negative controls. The explicit weights were selected by numerical experimentation. The comparisons proving the stated bound are integer inequalities and require no optimality claim.

## Pairing complements

The [third note](paircuts/paircuts.pdf) lowers the base to less than 1.84546. It uses the symmetric difference of two complements at a cut. A cut in the translated gap for $i$ determines the pair for $j$ only after imposing the length order in the proof. With equal complement sizes the resulting product is symmetric in the two indices. A positive definite rational matrix bounds the resulting quadratic form from below, entry by entry. Combining the estimate with the single-gap one gives Theorem 1. The fixed-shift version works even for shift zero and gives a pure exponential bound.

Separate AI reviewers checked the two reconstruction arguments, length ordering, symmetrization, tensor norm and all constants without being given a proposed verdict. The text gives the start-point identity in the fixed-shift case and explains the pairing with the transpose in the arithmetic-geometric mean inequality. No objections remain from these reviews. [The program](paircuts/check.py) checks six strict rational inequalities, positive definiteness and the exact value of the dual form. It tests a further 41,876 terms in finite families.

The relaxed fixed-shift problem can exceed the golden-ratio threshold. For weights $(1,2,4,6,12,18)$ and shift $9$, all starts $0$ through $17$ have disjoint representatives. They cannot all use the same secondary ordering. Starts $3$ and $12$ force opposite rankings of the representations $2+4+6$ and $12$. This obstructs an attempt to identify the exact base using only arbitrary representatives.

## Carry construction beyond the golden ratio

The [fourth note](carrylower/carrylower.pdf) proves a lower base $\beta=((19+\sqrt{329})/2)^{1/6}>1.62729$. This rules out the golden ratio as the exponential rate. A finite witness is $h(36)\ge35{,}190{,}376$ from the third power of the two-block transition matrix. In comparison $\varphi^{36}<\varphi^{36}+\varphi^{-36}=33{,}385{,}282$, by the Lucas recurrence.

The search started with residues and shifts. A favorable count for a single residue shift can disappear on passing to ordinary sums, since every position affects the next carry. The base-14 example survives both incoming carries. For the improvement, alternating complementary digits and reversing the secondary order at every other block turns the two-block transition matrix into the square of a simpler matrix. The [exploration](carrylower/search.py) reproduces the six-coordinate choice by ranking a restricted family of two patterns on blocks of size two through nine. The ranking uses floating point. The [certificate check](carrylower/check.py) uses integer and rational comparisons, without assuming any optimality of the search result.

Two independent AI checks of the base-14 argument reconstructed all its transitions and tested the full order up to 17 coordinates. Two further independent AI checks of the main base-54 argument reconstructed the masks, the reversal of the carries and the lifting to primes. The text spells out the strict separation of every pair of subset sums, the exhaustive table test and the inverse bijection. The direct counts for one and two pairs of blocks are 296 and 102056. The code also certifies the primality of each of thirteen concrete factors, sorts all 8192 divisor products and computes every adjacent gcd. The 296 prescribed pairs are among 370 coprime ones.

The Fibonacci rate used for comparison comes from the representable orders in [Chevyrev, Searles and Slinko](https://arxiv.org/pdf/1103.3938), via the observation in the [problem wiki](https://erdosproblems.ai/wiki/problems/divisors/E1100). The present argument counts disjoint neighbors. It does not assert that they remain adjacent after every common disjoint addition, which would be required for flippability. The search through the publications listed above, the public tracker, and additional searches under both divisor and comparative-order terminology did not locate an earlier lower bound strictly above the golden ratio. Priority remains open to correction.

## Redundant digits

The [fifth note](highblocks/highblocks.pdf) raises the lower base to $1.6382603484\ldots$. Every integer digit from 0 through 48 is available in radix 48. Selecting extrema solely within each exact digit class misses comparisons against other representations of the same total. Conversely, requiring extrema among all congruent digits discards some valid boundaries. Comparing the most significant differing block first makes the test exact by keeping the available space above and below each of the two prefix sums. The number of states is bounded independently of the number of blocks.

The [exploratory program](highblocks/search.py) ranks a restricted set of sign choices and block lengths. The [exact check](highblocks/check.py) uses the selected parameters alone and includes 444 additional examples. Two separate AI reviews reconstructed the state table and the three initial positive counts. One checked a further 144 examples. The second also verified the closed rule for choosing masks, the cancellation of the linear factor in the recurrence, and the rational brackets for the base. The resulting count is exact for the indicated boundaries, a lower bound on all coprime adjacencies. The proof now makes the identification of the Perron root explicit. No issue from the reviews remains open.

## Next step

Determine whether allowing ties to be decided across several neighboring blocks changes the achievable rate. For the upper bound, use the requirement of one secondary order for all classes to control simultaneous choices of representatives. The interval between the lower and upper bases is still open.
