# Without smearing, sprinklings of a flat two-dimensional diamond do not add in phase

Juan González Salgueiro

Preprint, 28 December 2026; slab added 29 December, revised 31 December 2026. Not peer reviewed.

## Abstract

In causal set theory a spacetime region is replaced by a random sprinkling of points, and each causal set enters the quantum sum with the phase of its action. We ask whether the sprinklings of one fixed flat region reinforce each other in that sum.

In two dimensions, with the Benincasa–Dowker action and no smearing, they do not. The average of the phase over sprinklings of n points falls faster than any exponential in n, at every coupling except those where all phases are trivial. The proof exchanges coordinates of nearby points, at all scales at once.

We then look at smearing over a length ℓ<sub>k</sub>. In two dimensions a variance formula stated in an unrefereed record implies that the phases align if ℓ<sub>k</sub> is much larger than (ℓ²L)<sup>1/3</sup>, where ℓ is the discreteness length and L the size of the region. In four dimensions, with ℓ equal to the reduced Planck length, simulations at a fixed number of points, together with a calculation of the first-order term, indicate no such rescue for a causal diamond. At fixed L/ℓ<sub>k</sub> the variance of the action in units of ħ tends to a nonzero limit as L/ℓ grows, and this limit increases with L/ℓ<sub>k</sub>. A slab between two flat faces, which has no joint, shows what remains. Almost all of the first-order part of this variance, per unit area, comes from events within three smoothing lengths of the faces.

## What was known and what is new

| Statement | Source |
| --- | --- |
| Sprinklings of flat space dominate the 2D orders by number | Brightwell, Henson and Surya (2008), from results of El-Zahar and Sauer (1988) and Winkler (1991) |
| Variance of the 2D action, smeared or not; Gaussian limit; threshold ℓ<sub>k</sub> ≫ (ℓ²L)<sup>1/3</sup> for the variance | Anonymous, Zenodo 24770870 (2026), read only through its description |
| Orders of the variance of the 4D action | He (2026, record removed, known through its description) and Yan (2026), both as quoted by Canli; Canli (2026) for the logarithm and constant of the first term |
| Path sums over all causal sets: bounds, and dominance of three-layer orders when the phase per link is within 0.12 of a multiple of 2π | Canli (2026), who does not treat 2D orders |
| Theorem 1: the phases of flat 2D sprinklings cancel faster than exponentially | This note; we know of no earlier proof |
| Simulations of the average phase in 2D and 4D, at fixed n | This note |
| Depth profile of the fluctuations of the 4D action in a slab without a joint | This note; we know of no earlier calculation |

## Theorem

Take n points independently and uniformly in the unit square, with null coordinates u and v. Put x < y if u and v are both smaller at x. This is a sprinkling of n points into a flat causal diamond. Let N<sub>j</sub> be the number of pairs x < y with exactly j points in the open rectangle between them, and

```math
S=N_0-2N_1+N_2 .
```

The two-dimensional action in units of ħ is 2(n − 2N₀ + 4N₁ − 2N₂) = 2n − 4S in the normalisation used here. Its phase is the case b = 4 below, up to a factor that depends only on n and a complex conjugation. Other normalisations change b, for example to 2 or 8. None of these is a multiple of 2π, so the theorem covers them.

Almost surely all coordinates are distinct and not dyadic. S depends only on the relative permutation of the two coordinates, which is uniform.

**Theorem 1.** For every real b that is not a multiple of 2π there are c > 0 and n₀ such that, for n ≥ n₀,

```math
\Big|\frac1{n!}\sum_{\pi\in S_n}e^{ibS(\pi)}\Big|=\big|\mathbb E\,e^{ibS}\big|\le n^{-cn}.
```

The constant from the proof is tiny, at most about 1.6·10⁻¹⁶ (1 − |cos(b/2)|). The theorem describes the limit of large n, not the size of the effect in a given causal set.

## Proof

### A shielded exchange

A **pattern** is a set of 26 points: two central points x and y, and eight groups of three guards. The names of the groups are compass points; S and N are not the action or a number of pairs here. Read from small to large, with the order inside each slot free:

- in v: S; then SE and SW mixed; x; W and E mixed; y; NW and NE mixed; N
- in u: W; then SW and NW mixed; x; S and N mixed; y; SE and NE mixed; E

The **exchange** swaps the u coordinates of x and y. Afterwards the pattern is called exchanged. The two states are distinguished by the order of u at the two central points.

**Lemma 1.** Let J be an interval of u and B an interval of v such that the points in J × B are exactly one pattern. The exchange changes S by an integer D that depends only on the pattern, not on any other point.

Write u₁ < u₂ and v₁ < v₂ for the coordinates of x and y. Before the exchange the central points are (u₁, v₁) and (u₂, v₂); after it they are (u₂, v₁) and (u₁, v₂). The rectangle R = (u₁, u₂) × (v₁, v₂) is empty. A pair with at least three guards between its points before and after contributes nothing. Pairs inside the pattern see only the pattern. The other pairs contain a point outside J × B.

1. **Pairs (z, w) without x and y.** The number of central points between z and w changes only if the u range contains exactly one of u₁, u₂ and the v range exactly one of v₁, v₂. The two lower ends cannot both be the cutting ones, nor the two upper ends, because z or w would lie in R. So z has u in (u₁, u₂) and w has v in (v₁, v₂), or the mirror image. Then z is one of S or lies in J below B, and w is one of E or lies in the band B to the right of J. The three SE guards are between them. The mirror image uses NW.
2. **z outside J × B, with u<sub>z</sub> < u₁ and v<sub>z</sub> < v₁.** If z lies in J below B, the point with abscissa u₂ has the three S guards between it and z in both states. The point with abscissa u₁ moves from height v₁ to v₂ and can gain only points of (u<sub>z</sub>, u₁) × (v₁, v₂). If it gains any, z is to the left of some W guard or left of J, and the three SW guards are between in both states. If z is left of J, below v₁ and in the band B, exchange the roles of u and v and use W and SW. If z is left of J and below B, both arguments apply.
3. **z that precedes only one of the central positions.** If u<sub>z</sub> < u₁ and v₁ < v<sub>z</sub> < v₂, then z precedes only the point at height v₂, in both states, and the region by which the rectangle changes is a part of R. The mirror image is the same. In other positions z precedes neither.
4. **w above.** Reverse both coordinates. ∎

**Lemma 2.** There is a pattern with D = 1. For v ranks 1 to 26 its u ranks are 15 16 12 18 4 22 21 5 7 10 26 2 24 25 1 3 17 19 9 6 20 8 23 11 13 14. This is a finite calculation, done with two independent programs.

### All scales at once

Fix an integer M ≥ 5 and use the binary digits of u. For k = 0, M, 2M, … with 2<sup>k</sup> ≤ n/52, and for each dyadic interval J of length 2<sup>−k</sup>, order the points of J by v and cut them into consecutive blocks of 26, ignoring the rest. A block is **good** if the digits k+1 to k+M of its 26 points are distinct words and their order gives a pattern, exchanged or not, with |D| = 1. Let p > 0 be the probability that 26 random words do this.

A block and its exchange are labelled by k, J and the position in the order of v inside J, not by fixed points. D means the action of the exchanged state minus that of the other state.

**Lemma 3.** The exchanges of all good blocks commute. They preserve the set of good blocks, their numbers D and the states of all other blocks. If S₀ is the action with every good block in the unexchanged state, and g<sub>t</sub> is 0 or 1,

```math
S(g)=S_0+\sum_t g_tD_t .
```

1. **Same scale.** Different blocks share no points. An exchange in J changes no digit up to k.
2. **Effect on a coarser scale k″ ≤ k − M.** The two points have the same digits up to k. Blocks at scale k″ depend on v and on digits up to k″ + M ≤ k.
3. **Effect on a finer scale k′ ≥ k + M.** The exchange amounts to swapping the v coordinates of x and y with u fixed. Let J′ be the interval at scale k′ that contains u₁ or u₂. Since the words are distinct, J′ contains no other point of the block. Points of J with v between v₁ and v₂ belong to the block, so none lies in J′. The order by v inside J′ is unchanged, and each position keeps its digits.
4. **Commutation.** A coarse exchange acts on two positions in v, a fine one on two values of u. By 2 and 3 each remains defined after the other, and both orders give the same matching between u values and v values.
5. **Additivity.** After any other exchanges the points of J × B are still the same pattern, where B is the v range of the block. Lemma 1 gives the change D whatever the other points are. ∎

### Conclusion

For a set G of labels, let A<sub>G</sub> be the configurations whose good set is G. Each exchange in G maps A<sub>G</sub> to itself, is an involution and is piecewise a permutation of coordinates, so it preserves the measure. It changes the state of one block only. The group generated acts freely, and S₀ and the D are constant on orbits. Averaging over the group gives

```math
\big|\mathbb E\,e^{ibS}\big|\le\mathbb E\prod_t\Big|\frac{1+e^{ibD_t}}2\Big|=\mathbb E\,r^{T},\qquad r=|\cos(b/2)|<1,
```

where T is the number of good blocks. Reveal all v first and then the digits of u, M at a time. Given the digits up to k, the blocks at scale k are fixed, and there are at least n/26 − 2<sup>k</sup> ≥ n/52 of them. The next M digits are fresh and independent, so each block is good with probability p, independently. There are at least K = ⌈log₂(n/52)/M⌉ scales. Conditioning scale by scale,

```math
\mathbb E\,r^T\le\big(1-p(1-r)\big)^{nK/52}\le\exp\Big(-\frac{p(1-r)}{52}\,nK\Big),
```

which is at most n<sup>−cn</sup> for every c < p(1 − r)/(52 M ln 2) and large n. ∎

## Smearing in two dimensions

The smeared action (Sorkin 2009; Benincasa, Dowker and Schmitzer 2011) averages over random thinnings that keep each point with probability ε = (ℓ/ℓ<sub>k</sub>)². With m(x, y) the number of points between x and y, it is

```math
2\varepsilon\Big[n-2\varepsilon\sum_{x<y}f(m(x,y))\Big],\qquad f(m)=(1-\varepsilon)^m\Big[1-\frac{2\varepsilon m}{1-\varepsilon}+\frac{\varepsilon^2m(m-1)}{2(1-\varepsilon)^2}\Big].
```

Let T = εn. According to its description, the unrefereed Zenodo record 24770870 states, for a Poisson number of points and uniformly in 0 < ε ≤ 1, that as T → ∞ the variance is asymptotic to (c₁ε + T C(ε)) ln T, with C(ε) ≈ 7ε² for small ε, and that the limit is Gaussian. If T → ∞ and ε²T ln T → 0, the variance tends to zero, and the average phase has modulus tending to 1. In lengths this is ℓ<sub>k</sub> ≫ (ℓ²L)<sup>1/3</sup>, up to a logarithm. The description of another record, Zenodo 25030451, states a leading term for a fixed number of points too. We saw it only in search results and could not open the record.

We simulated it at fixed n without using that formula. The sizes and the growth with ε are compatible with it, but at these n the terms without a logarithm are large: the leading term with C(ε) = 7ε² and without c₁ gives 0.44, 4.1 and 38 for the three rows below. Fits with such terms give between 7 and 8 for the coefficient whose limit is 7, depending on the range and weights, and do not determine c₁.

For n = 4000 points (600 sprinklings, statistical noise of the modulus about 0.04):

| ε | Variance of the action | Modulus of the average phase |
| --- | --- | --- |
| 1/64 | 0.32 | 0.85 |
| 1/32 | 2.80 | 0.28 |
| 1/16 | 26.8 | below noise |

For fixed ε < 1 and n → ∞ the variance grows without bound, but this alone does not prove that the average phase tends to zero: a Gaussian limit of the rescaled action does not control the average of exp(iS). We have no theorem like Theorem 1 here. The exchanges are no longer exactly independent, because long intervals also count.

## Four dimensions

Here ε = (ℓ/ℓ<sub>k</sub>)⁴. We take ℓ equal to the reduced Planck length ℓ<sub>p</sub>, with ℓ<sub>p</sub>² = 8πGħ. In units of ħ the smeared action is then

```math
\frac4{\sqrt6}\sqrt\varepsilon\Big[n-\varepsilon\sum_{x<y}f(m(x,y))\Big],
```

```math
f(m)=(1-\varepsilon)^m\Big[1-9k\,m+8k^2m(m-1)-\tfrac43k^3m(m-1)(m-2)\Big],\quad k=\frac{\varepsilon}{1-\varepsilon}.
```

The coefficients are those of Benincasa and Dowker. We place exactly n points in a flat causal diamond. T = εn is the volume of the diamond in units of ℓ<sub>k</sub>⁴. The table gives the variance of the action in units of ħ.

| n | T = 1 | T = 3 | T = 10 | T = 30 | T = 100 |
| --- | --- | --- | --- | --- | --- |
| 500 | 0.018 | 0.244 | 1.96 | 18.2 | 874 |
| 1000 | 0.018 | 0.242 | 1.84 | 11.1 | 368 |
| 2000 | 0.018 | 0.243 | 1.82 | 7.7 | 168 |
| 4000 | 0.018 | 0.233 | 1.61 | 5.8 | 95 |
| 8000 | 0.017 | 0.238 | 1.88 | 5.9 | 43 |
| Modulus of the average phase, n = 8000 | 0.99 | 0.89 | 0.37 | 0.06 | below noise |

The relative statistical errors of the variance grow from 1% at n = 500 to 9% at n = 8000. A second run with other random numbers agrees: at n = 8000, with 5% errors, it gives 0.268, 1.90, 5.27 and 48.3 for T = 3, 10, 30 and 100.

The table is for fixed n. If n is Poisson with the same mean, the fluctuation of n adds to the variance. At T = 1 it is then about 2.2 instead of 0.018, and the modulus of the average phase is about 0.33 instead of 0.99. At T = 0.1 the modulus is 0.88.

At fixed T up to 10 the variance does not tend to zero as n grows; it settles at a value that depends on T. For T = 30 it is close to its limit, and for T = 100 it is still falling at n = 8000. A separate numerical calculation of the first-order term gives the limits 0.017, 0.24, 1.7, 4.5 and about 14 for T = 1, 3, 10, 30 and 100.

That the limit is not zero is consistent with Canli’s Theorem 5, whose first term, for Poisson n, is √T(2.56 ln T + O(1)) in these units and does not contain n. Our values of T are too small to test the logarithm or its coefficient. In the simulations at fixed n the average phase has modulus close to 1 only for T up to about 3, that is, for ℓ<sub>k</sub> comparable to the size of the diamond.

Two cautions. This term comes from the mean effect of adding one point. For large T it is of the order of the area of the joint in units of ℓ<sub>k</sub>², times ln T. Canli (Theorem 12) proves a lower bound of this form for other causal intervals whose joint has a regular point. The next section treats a region without a joint. The term also carries a factor (ℓ/ℓ<sub>p</sub>)⁴, so at fixed T it is small if (ℓ/ℓ<sub>p</sub>)⁴ √T ln T is small.

### A region without a joint

Take the slab [0, H] × T³, where T³ is a flat torus with side at least 2H. It has two flat spacelike faces and no joint. We use ℓ<sub>k</sub> = 1 as the unit of length, a Poisson number of points and ℓ = ℓ<sub>p</sub>. Let V(x, y) be the volume of the interval between x and y, and

```math
F(V)=e^{-V}\big(1-9V+8V^2-\tfrac43V^3\big).
```

Adding one point z at depth d changes the action on average by (4/√6) √ε g(d), with

```math
g(d)=1-\int_{y<z}F(V(y,z))-\int_{x>z}F(V(z,x))-\iint_{y<z<x}F'(V(y,x)).
```

This holds for every ε, because the mean of f over a Poisson number of points with mean V/ε is F(V). The part of the action that is a sum over single points then gives a lower bound for the variance that does not contain ε:

```math
\mathrm{Var}\ge\frac{8}{3}\int g^2 .
```

Numerically, with the second face at distance 40:

| d | 0.5 | 1 | 1.5 | 2 | 3 | 4 | 6 | 8 | 10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g(d) | 1.017 | 0.559 | −1.449 | −0.634 | 0.098 | 0.0164 | 0.0024 | 0.0007 | 0.0003 |

The bound is 5.30 per face and unit of area. Of it, 3.5% comes from depths greater than 2 and 0.11% from depths greater than 3. At large depth g falls roughly as 2.8/d⁴.

We tested the formula in simulations with exactly n points and side 2H. Fixing n replaces ∫g² by ∫g² − (∫g)²/vol.

| H | First-order term | n = 1000 | n = 4000 |
| --- | --- | --- | --- |
| 1 | 1.262 | 1.300 ± 0.020 | 1.275 ± 0.045 |
| 1.3 | 20.71 | 21.37 ± 0.47 | 21.6 ± 1.0 |

So a joint is not needed: at fixed H and L the variance does not vanish as ℓ → 0, and it grows at least as the area of the faces. But adding a point deep inside costs almost nothing on average. What smearing fails to remove at this order is a boundary effect.

Three limits. The simulated slabs are too thin to have an interior, so they test the formula and not the depth profile, which comes from the integral. The profile concerns the first-order term only; the other terms vanish as ℓ → 0 at fixed H and L, but their size grows quickly with H. And the small tail of g is multiplied by the area: in a slab of side L the part of the variance deeper than d is roughly 6L³/d⁷ for large d, so it is small only if d is much larger than L<sup>3/7</sup>.

## What this does not say

- It concerns sprinklings of one fixed flat geometry. It is not a sum over geometries, and it does not compare flat sprinklings with other causal sets.
- Theorem 1 is an upper bound on a ratio. The sum itself may still be large, because the number of permutations is n!.
- Theorem 1 holds at fixed n. If n is random with a Poisson law at fixed volume, it only gives a decay that is exponential in the volume.
- The sum runs over permutations. An abstract order is counted as often as it arises from them.
- Phases that do not align need not prevent classical behaviour. In a quantum measure it is probabilities of sets of histories that matter, and these were not computed here.

## Programs

The folder `code` has the programs. `exchanges.py` checks the three lemmas. `smearing.py` makes the tables of the sections on smearing and the numbers for a Poisson number of points. `first_order_4d.py` calculates the limits of the first-order term in four dimensions. `slab4d.py` and `slab4d.c` are for the slab.

## Status and use of AI

This text has not been peer reviewed, and no specialist has checked it. The part that most needs one is the proof of Theorem 1. The Zenodo records cited here were read only through their descriptions or through other papers. Our literature searches, the last on 28 December 2026, found no earlier statement of Theorem 1 or of the slab profile, which does not establish priority. Corrections and references to earlier work are welcome.

An AI system (Claude, Anthropic) was used extensively: in finding and writing the proof, in the programs, in the literature search, in the checks and in the text. All reviews before posting were done by AI. The author takes responsibility for the content.

## References

1. G. Brightwell, J. Henson and S. Surya, [A 2D model of causal set quantum gravity: the emergence of the continuum](https://arxiv.org/abs/0706.0375), Class. Quantum Grav. 25, 105025 (2008).
2. M. H. El-Zahar and N. W. Sauer, Asymptotic enumeration of two-dimensional posets, Order 5, 239 (1988).
3. P. Winkler, Random orders of dimension 2, Order 7, 329 (1991).
4. R. D. Sorkin, [Does locality fail at intermediate length-scales?](https://arxiv.org/abs/gr-qc/0703099), in Approaches to Quantum Gravity, Cambridge University Press (2009). Source of the smearing.
5. D. M. T. Benincasa and F. Dowker, [The scalar curvature of a causal set](https://arxiv.org/abs/1001.2725), Phys. Rev. Lett. 104, 181301 (2010).
6. D. M. T. Benincasa, F. Dowker and B. Schmitzer, [The random discrete action for 2-dimensional spacetime](https://arxiv.org/abs/1011.5191), Class. Quantum Grav. 28, 105018 (2011).
7. Anonymous, [Fluctuations of the two-dimensional causal-set action](https://zenodo.org/records/24770870), Zenodo (3 December 2026).
8. S. Yan, Zenodo record 25523945 (22 December 2026), as quoted in reference 9.
9. A. Canli, [Fluctuations of the causal set d’Alembertian and action in regions with caustics](https://github.com/arhancanli/quantavane-causal-set-fluctuations), GitHub preprint (December 2026).
10. A. Canli, [The path sum over all causal sets with the smeared action](https://github.com/arhancanli/quantavane-causal-set-smeared-action), GitHub preprint (December 2026).
11. A. Canli, [Three-layer orders dominate the causal set path sum near zero coupling](https://github.com/arhancanli/quantavane-causal-set-near-zero-coupling), GitHub preprint (December 2026).
