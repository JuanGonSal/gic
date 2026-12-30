# Action against entropy in sums over causal sets

Juan González Salgueiro

Preprint, 29 December 2026; revised 31 December 2026. Not peer reviewed.

## Abstract

In causal set theory a quantum sum over discrete spacetimes should favour the geometries that solve Einstein’s equations. We test whether it can do so when every causal set has the same weight and the phase of its action.

The action does its part. For time-dependent conformal perturbations of flat space in four dimensions, the mean smeared Benincasa–Dowker action responds to the scalar curvature with the coefficient that the Einstein–Hilbert action requires. A numerical extrapolation gives 0.2297, and the exact value is 0.22964. This is the trace of Einstein’s equations only.

The weight does not cooperate. The entropy of a random sprinkling of n points changes with the geometry by an amount of order n. In two dimensions this is known and favours the flat diamond. In four dimensions our simulations with up to 256 points show that, among conformally flat diamonds, positively curved ones have more entropy than the flat one.

Sequential growth does not repair this in its simplest form. Except at isolated values of the parameters, no scalar growth amplitude can have the phase of the action and also satisfy covariance, the Markov sum rule and Bell causality, whatever positive factor multiplies it. The same holds for amplitudes that are operators, if each one is the phase of the action times a positive operator. For numbers it is enough to require Bell causality between births that have some past. If one only asks that unrelated regions be independent, solutions exist at small sizes for some of these actions, though not for the unsmeared one in four dimensions, and they are far from unique.

## What was known and what is new

| Statement | Source |
| --- | --- |
| The mean action tends to the Einstein–Hilbert action, up to boundary terms | Benincasa and Dowker (2010) and later work |
| The uniform sum over 2D orders is dominated by flat space | Brightwell, Henson and Surya (2008) |
| Number of permutations near a given density | Trashorras (2008); Kenyon, Král’, Radin and Winkler (2020) |
| Continuum limits of classical sequential growth are almost surely semiorders | Brightwell and Georgiou (2010) |
| Two natural forms of quantum Bell causality lead back to complex sequential growth | Srivastava and Surya (2026) |
| Numerical check of the response of the mean smeared action to curvature, by adding one point | This note |
| Entropy of sprinklings in conformally flat 4D diamonds | This note; we know of no earlier calculation |
| Propositions 1 to 4, on growth with the phase of the action | This note; we know of no earlier statement |

## The action responds to curvature as it should

Take the discreteness length ℓ equal to the reduced Planck length, ℓ² = 8πGħ, a smoothing length ℓₖ, and ε = (ℓ/ℓₖ)⁴. In units of ħ the smeared four-dimensional action of n points (Sorkin 2009; Benincasa and Dowker 2010; Dowker and Glaser 2013) is

```math
\frac4{\sqrt6}\sqrt\varepsilon\Big[n-\varepsilon\sum_{x<y}f(m(x,y))\Big],
```

where m(x, y) is the number of points between x and y, and

```math
f(m)=(1-\varepsilon)^m\Big[1-9k\,m+8k^2m(m-1)-\tfrac43k^3m(m-1)(m-2)\Big],\quad k=\frac{\varepsilon}{1-\varepsilon}.
```

For a Poisson sprinkling with density ρ/ε in units ℓₖ = 1, adding a point at z changes the mean action by (4/√6) √ε g(z), with

```math
g(z)=1-\int_{y<z}\rho F(V(y,z))-\int_{x>z}\rho F(V(z,x))-\iint_{y<z<x}\rho\rho F'(V(y,x)),
```

```math
F(V)=e^{-V}\big(1-9V+8V^2-\tfrac43V^3\big).
```

Thus g is the derivative of the mean action with respect to the density at z. In the Einstein–Hilbert action, a change of the metric by a local factor gives, for the volume of one point, a phase ℓ²R/4. The two agree if

```math
g(z)=\frac{\sqrt6}{16}\,\ell_k^2R(z).
```

We checked this for metrics conformal to flat space with density ρ = 1 + α δ(t), to first order in α. The curvature is then R = (3/2) α δ″, so g/(α δ″) should tend to 0.22964 when δ varies slowly. For δ = exp(−t²/2w²), at t = 0:

| w/ℓₖ | 3 | 5 | 8 | 12 | 20 | 30 | 45 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| g/(α δ″) | 0.384 | 0.346 | 0.2969 | 0.2676 | 0.2469 | 0.2386 | 0.2342 |

A fit with terms 1/w² and ln w/w² extrapolates to 0.2297. A second program, with another order of integration, gives the same values at w = 8, 20 and 45.

So, to leading order in ℓₖ²R and far from the boundary, the mean action is stationary under local changes of the conformal factor only where R = 0, or where R is constant if n is fixed. This condition is weaker than Einstein’s equations in vacuum. A universe filled with radiation has R = 0 and is not empty.

## The entropy of a sprinkling depends on the geometry

Sprinkle n labelled points into a region M. Let H(M) be the Shannon entropy of the resulting labelled causal set. If all causal sets have equal weight, regions with larger H are represented by more causal sets, in the sense that the size of the typical set is about exp H. This reading assumes that −ln of the probability concentrates around H. In our samples its spread per point falls from 0.55 to 0.38 between n = 128 and n = 256, which is compatible with that but does not prove it.

It is not a literal count. Conformally related regions have the same light cones, so exactly the same causal sets are possible in all of them. H measures over how many of them the sprinkling spreads.

### Two dimensions

With null coordinates, a sprinkling of a diamond is a random permutation. After rescaling the coordinates so that both marginals are uniform, the density ρ(u, v) has entropy −∫ρ ln ρ, which is minus the mutual information I of the two coordinates. The number of permutations near ρ is n! exp(−nI + o(n)). For a diamond, I = 0 exactly when R = 0. The uniform sum therefore selects the flat diamond, as Brightwell, Henson and Surya found. The mean action does not choose: its bulk part is topological, and the rest is of order one against nI.

### Four dimensions

We use the exact identity

```math
-\ln Q(C)=\int_0^\infty\langle E\rangle_\beta\,d\beta ,
```

where Q(C) is the probability of the causal set C, E is the number of pairs whose relation differs from that in C, and the average is over n points with the given density and weight exp(−βE). We evaluate it by Monte Carlo, starting from the sprinkling that produced C. In two dimensions with n = 6 it gives 11.521 ± 0.016, and enumeration gives 11.499.

The regions are the diamond |t| + r < 1 with a density ρ relative to the flat one. For constant curvature, the conformal factor is

```math
\Omega=\frac1{1-\tfrac K4(t^2-r^2)},\qquad\rho=\Omega^4,\qquad R=12K .
```

Change of entropy per point relative to the flat diamond:

| K | R√V | n = 8 | n = 128 | n = 256 | One-point estimate |
| --- | --- | --- | --- | --- | --- |
| −1 | −21 | −0.36 |  | −1.92 | −1.77 |
| 1 | 15 | 0.36 | 1.27 | 1.43 | 1.32 |
| 2 | 28 | 0.69 | 2.18 | 2.40 | 2.27 |
| 2.6 | 36 |  |  | 2.78 | 2.60 |
| 3.5 | 52 |  |  |  | 2.76 |
| 3.9 | 68 |  |  |  | 2.33 |

The columns for n = 128 and 256 come from the identity. The column for n = 8 comes from sampling posets directly. The last column is a different approximation: minus the mean logarithm of the volume in which one point can move without changing its relations to 256 others. Its errors are 0.02 to 0.04. The three methods agree on the sign, and the last two nearly on the size.

Statistical errors at n = 256 are 0.015. The systematic error is larger, about 0.06. The entropies themselves have not converged and are lower bounds: with four times more steps the flat value rises by 3.6%, while a difference we tested moved from 0.75 to 0.70.

So flat space does not have the largest entropy in this family. In the one-point estimate the maximum is near K = 3.5, a radius of curvature comparable to the size of the region. This is not a prediction of a cosmological constant, because the region is the only scale in the problem.

### Short wavelengths

For a density 1 + δ whose wavelength λ is much smaller than the region, a heuristic argument gives a change −(n/2)⟨δ²⟩: given the order, each point is confined by the light cones of distant points, and those hardly notice the perturbation. For δ = ±0.9 cos(4πx), where λ is half the half-height of the diamond, the simulation gives 1.17 times −n∫ρ ln ρ, after averaging over the sign. With 64 points the factor is only 0.33, so it has not settled. This is one wavelength, not a proof.

If the argument holds, a mode of amplitude h and wavelength λ costs an entropy of order (λ/ℓ)⁴h², while its action is of order (λ/ℓ)²h². The entropy wins for every λ much larger than ℓ.

## Which weights could compensate

### A local term

The derivative of a local covariant functional with respect to the density is constant in the interior of a flat region. In two dimensions the leading derivative of H at flat space is constant too. In four dimensions it is not: densities 1 + 3t² and 1 + 2r² change H per point by +1.06 and −1.36, so the derivative varies on the scale of the region, at order n. There, a local term cannot cancel H identically. A real local term with a large coefficient could still dominate it. A phase cannot cancel a positive weight.

### Sequential growth

In the growth models of Rideout and Sorkin, points are born one at a time. Classical models do not help here: Brightwell and Georgiou proved that any continuum limit of them is almost surely a semiorder, so no region of Minkowski space of dimension two or more is such a limit. The theorem concerns the whole causal set, not regions inside it.

In quantum growth the transition probabilities become amplitudes. The resulting measure may fail to extend to infinite causal sets (Dowker, Johnston and Surya 2010) or extend (Surya and Zalel 2020). One can ask whether such an amplitude can carry the phase of the action.

Let ψ(C) be the amplitude of a naturally labelled causal set C, and a(C → C′) = ψ(C′)/ψ(C) the amplitude of a birth. We assume:

1. **Covariance.** ψ does not depend on the labelling.
2. **Markov sum rule.** The amplitudes of all births from C add up to 1. Births are counted by their pasts, so two pasts related by a symmetry count separately.
3. **Bell causality.** The ratio of the amplitudes of two births from C equals the ratio of the corresponding births from the union of the two pasts. This includes the birth with empty past.

**Proposition 1.** Let S = αn + Σₖ cₖNₖ, where Nₖ is the number of pairs with k points between them. If c₁ − c₂ is not a multiple of 2π, no ψ = m(C) exp(i(S(C) − γₙ)), with m(C) > 0 for every C and real constants γₙ, satisfies 1, 2 and 3.

*Proof.* Let gₙ be the amplitude for a birth unrelated to all of the n existing points. It depends only on n. To see this, let C be B plus a maximal point e with past A. Covariance equates the two orders of adding e and an unrelated point to B, and Bell causality gives e the same amplitude, relative to the unrelated birth, in both. Hence C has the same unrelated-birth amplitude as B plus an isolated point, and repeating this reduces C to the antichain. No amplitude vanishes, because m > 0. By Bell causality, a birth with past A has amplitude (gₙ/g<sub>|A|</sub>) times that of the birth above everything in A alone, and the sum rule gives the latter as 1 minus the other births. Apply this to two causal sets with three points: the chain a < b < c, and the set Λ with a < c and b < c only. For both, the birth of x above all three points comes out as (g₂ − g₃)/g₂. Hence the two amplitudes are equal. This already follows from the general solution of Rideout and Sorkin; what we add is the comparison with the phase of the action.

Both births start from three points, so αn and γₙ change equally. In the chain, x has one relation with no point between, one with one and one with two. In Λ it has one with none and two with one. The phases differ by c₁ − c₂. Since m > 0, equal amplitudes require this to be a multiple of 2π. ∎

We take the two-dimensional action 2(n − 2N₀ + 4N₁ − 2N₂), smeared with prefactor 2ε, and ℓ² = 8πGħ in four dimensions. Then c₁ − c₂ in units of ħ is 12 in two dimensions and 100/√6 in four. Neither is a multiple of 2π, because π is transcendental. For another ℓ in four dimensions the value is multiplied by ℓ²/(8πGħ), and isolated values of ℓ are exceptional. For the smeared actions it is

```math
-12\,\varepsilon^3(1-2\varepsilon)\ \text{(2D)},\qquad -\frac{4}{\sqrt6}\,\varepsilon^{5/2}(10-35\,\varepsilon)\ \text{(4D)},
```

which is a multiple of 2π only for a few isolated values of ε in (0, 1], where ε = 1 is the unsmeared action, and for none with ε < 2/7.

For amplitudes that are operators, Srivastava and Surya show that two natural orderings of Bell causality force the operators to commute and lead back to complex sequential growth. For their third ordering, ordered by causal past, they found no such reduction. If every operator carries the phase of the action, it fails as well.

In their setting every birth is an invertible operator, the later ones act on the left, the operators of all births from C add up to the identity I, and covariance is required on an initial state Φ.

**Proposition 2.** Let the operator of each birth be exp(iθ)P, where P is Hermitian and positive definite and θ is the change of S − γₙ. If c₀ is not a multiple of π and c₁ − c₂ is not a multiple of 2π, no such growth satisfies the sum rule, covariance and any of the three orderings of Bell causality.

*Proof.* From one point there are two births, unrelated and related, with operators Q₁ and I − Q₁. So exp(iu)P + exp(iv)P′ = I, with u − v = −c₀. The Hermitian and antihermitian parts give two linear equations for P and P′ with determinant sin(v − u) ≠ 0. Both are therefore multiples of I, and Q₁ is a number q.

In two of the orderings all operators commute, and the argument of Proposition 1 applies. In the third, Srivastava and Surya prove that the unrelated births satisfy GₙGₖ⁻¹Gₘ = GₘGₖ⁻¹Gₙ for k < m, n. With k = 1 and G₁ = q, unrelated births at different stages commute.

Write G₂(c) and G₃(c) for the unrelated births from the chains of two and three points, G₃(Λ) for that from the set Λ of Proposition 1, and Q₂ and Q₃ for those from the antichains. Bell causality and the sum rule give, for the births above all three points,

```math
T_{\rm chain}=I-G_3(c)\,G_2(c)^{-1},\qquad T_\Lambda=I-G_3(\Lambda)\,Q_2^{-1}.
```

Covariance gives G₂(c)Φ = Q₂Φ and G₃(c)Φ = G₃(Λ)Φ = Q₃Φ. For G₃ the equalities first appear multiplied by birth operators of earlier stages. Those are invertible and commute with the G₃, because they are built from q and the unrelated births of stage 2, so they cancel. Both operators then send the vector w = Q₂Φ to Q₂Φ − Q₃Φ. So exp(iθ)P₁w = exp(iθ′)P₂w with P₁ and P₂ positive. The product with w shows that exp(i(θ − θ′)) is positive, and c₁ − c₂ is a multiple of 2π. ∎

Here c₀ is −4 in two dimensions and −4/√6 in four, or −4ε² and −(4/√6) ε<sup>3/2</sup> for the smeared actions. The condition on c₀ only adds the isolated value ε = √π/2 in two dimensions.

The hypothesis is strong, because it asks for the phase in every operator. One could ask for it only in the decoherence functional, that is, in the products of the resulting states. For the third ordering we do not know whether that is possible. Operators without an inverse are not covered either.

### Weaker forms of Bell causality

Return to numbers, with m(C) > 0 for every C. How much of Bell causality must go?

**Without it**, a linear program finds positive factors m(C) that satisfy covariance and the sum rule for all causal sets of up to five points. We found them for the unsmeared actions and for the smeared ones at ε = 0.5 and 0.1, in two and four dimensions.

**Between births that have some past**, it already fails.

**Proposition 3.** Suppose that covariance and the sum rule hold, and Bell causality holds for pairs of births whose pasts are not empty. If ψ = m exp(i(S − γₙ)) with m > 0, then c₁ − c₂ is a multiple of 2π.

*Proof.* Write m(C + A) for the value of m after a birth from C with past A. For A not empty, compare with a birth above one minimal point of A. Bell causality gives m(C + A) = w(C) t(A), where t(A) > 0 depends only on A and is 1 for a single point. Let τ(A) be t(A) times the phase of the birth.

Now let x be born from D with a past B that is not empty, and apply the sum rule to the result. Covariance fixes the other terms, and what remains says that the sum of τ over the pasts that contain x is the same for every B. These pasts are x together with a past A of D that contains B. For B = D there is only one, D with a maximum on top. Apply this to three sets D, with y = exp(ic₁), u = exp(ic₂), v = exp(ic₀), after dividing by common phases:

```math
\begin{aligned}
D=\{a,c\},\ B=\{a\}:&\quad t(\Lambda)\,y=t(\mathrm{chain})+t(L)\,v\\
D=\{a<b,\ c\},\ B=\{a,c\}:&\quad s_1\,yu=t(\Lambda)\,y+t(N)\,vu\\
D=\{a<d,\ c<d\},\ B=\{a\}:&\quad s_2\,u^2=t(\mathrm{chain})+t(L)\,v+t(N)\,vu
\end{aligned}
```

Here Λ is two points below a third, L is a chain of two and a separate point, N is the poset a < b, a < x, c < x, and s₁ and s₂ are the values of t for the second and third set D with a maximum on top. The first and third lines give s₂u² = t(Λ)y + t(N)vu, which is the right side of the second. So s₁yu = s₂u² with s₁ and s₂ positive, and y = u. ∎

This contains Proposition 1, with a weaker hypothesis but causal sets of five points.

**Between unrelated regions only.** A much weaker demand is that a region does not affect births in another region with no relations to it. Then ψ of a disjoint union is the product of the two values, up to factors that depend only on the sizes.

**Proposition 4.** With this condition, covariance, the sum rule and m > 0, sin c₀ and sin c₁ have the same sign or both vanish.

*Proof.* The births from two unrelated points and those from a chain of two must have the same sum, relative to the unrelated birth. With r > 0 for the values of m of the connected sets, relative to one point, this reads

```math
2r_{\rm chain}+r_\Lambda e^{ic_0}=\frac{r_V+r_3\,e^{ic_1}}{r_{\rm chain}},
```

where V is one point below two others and 3 is the chain of three. The imaginary part gives the result. ∎

The unsmeared action passes in two dimensions and fails in four. The smeared action in four dimensions passes for ε < 1/10, that is ℓₖ > 1.78 ℓ, and in two windows, 0.560 < ε < 0.724 and 0.844 < ε < 0.942. In two dimensions it passes for ε < 1/3 and in two windows above 0.77. The condition is necessary, not sufficient: at ε = 0.08 and 0.09 in four dimensions we found no solution with six points.

Solutions exist up to six points for the unsmeared action in two dimensions, and for the smeared ones at ε = 0.1 in two and 0.03 in four. The number of free parameters that each new point adds is 1, 1, 2, 14 and 114. The condition is compatible with the action at these sizes, but it does not select a solution.

**If m may vanish**, there are solutions with full Bell causality. For the unsmeared actions, an example is a chain of three points (four in 4D) on which random trees grow, where the past of each birth is a chain. All these births have phase 1, because the coefficients cₖ add up to zero. They are classical and resemble no spacetime.

### The action that growth rules produce

One can also start from the rules and ask for the action they imply. With covariance, the sum rule and Bell causality, Rideout and Sorkin found that ψ is a product over the points, up to a factor that depends on n. The factor of a point whose past has w points, m of them maximal, is

```math
\lambda(w,m)=\sum_j\binom{w-m}{j}\,t_{j+m},
```

with free constants tₖ, complex in the quantum case. The following is a mean-field argument and not a proof. Take a flat slab in four dimensions with a Poisson number of points, and treat w − m and m for each point as independent Poisson variables. With means V − μ and μ, the mean of λ is

```math
e^{-\mu}\,T(V),\qquad T(V)=\sum_k t_k\frac{V^k}{k!} .
```

In an action like Einstein’s, the effect of adding a point far from the faces does not depend on its depth. Add a point at a time s below a layer at height H (here a length, not the entropy). It raises the mean V of that layer, integrated over space, by 4πs³/3, and the mean μ, for large H, by

```math
M(s)=2\pi\sqrt6\,H\,(4\alpha+3\alpha\ln\alpha-3\alpha^2),\qquad\alpha=s/H .
```

Direct integration agrees with this to 1% at H = 30. The response of the layer is proportional to T′(V) 4πs³/3 − T(V) M(s). Moving the upper face shows that this response must not depend on s, for points far from both faces. But M(s) contains a term in s ln s, which neither s³ nor a constant can cancel. So T(V) = 0 for all large V, and for every V if the series for T converges everywhere.

At this level, no scalar growth of this kind gives flat regions in four dimensions a nonzero amplitude with a local action, neither Einstein’s nor another. The argument ignores correlations, and it does not carry over automatically to a fixed number of points.

### Summing over geometries first

The entropy disappears if one sums over geometries M, sprinkles each, and weights every causal set by its probability P(C | M):

```math
\mu(C)=\int DM\,P(C\,|\,M)\,e^{iS(C)} .
```

Each geometry then contributes the average of exp(iS) over its sprinklings, without the factor exp H. But the measure DM is put in by hand. It belongs to the continuum and does not follow from the causal sets. The average also has a modulus that depends on M, which we have not calculated.

## What this does not say

- Everything in four dimensions concerns conformally flat metrics. We know nothing about how the entropy changes with gravitational waves, or in the field of a mass.
- It does not show that matter fails to curve spacetime in such a sum. In general relativity the conformal factor is fixed by a constraint and is not a free field.
- The simulations have at most 256 points and do not prove a limit.
- Among all causal sets, those with a few layers are far more numerous than those that resemble any spacetime (Kleitman and Rothschild). Here only the latter are compared with each other.
- Propositions 1 to 4 are about the phase of one family of actions, with positive factors that never vanish. They do not exclude other growth amplitudes, nor growth without Bell causality.

## Programs

The folder `code` has the programs. `curvature_response.c` makes the table of the response to curvature. `entropy.c` and `entropy_tables.py` calculate the entropies from the identity, `entropy_exact_2d.py` enumerates the two-dimensional check, `small_posets.cpp` gives the column for n = 8 and `cell_volume.cpp` the one-point estimate. `growth.py` checks Proposition 1 with exact algebra, and `growth_lp.py` is the linear program without Bell causality. `weaker_bell.py` samples the solutions with the weaker conditions, and `emergent_action.py` checks the two mean-field formulas.

## Status and use of AI

This text has not been peer reviewed, and no specialist has checked it. The literature searches were short, so “we know of no earlier” does not establish priority. Corrections and references to earlier work are welcome. We read the papers of Brightwell and Georgiou and of Srivastava and Surya only in part.

An AI system (Claude, Anthropic) was used extensively: in the ideas, the calculations, the programs, the literature search, the checks and the text. All reviews before posting were done by AI. The author takes responsibility for the content.

## References

1. D. M. T. Benincasa and F. Dowker, [The scalar curvature of a causal set](https://arxiv.org/abs/1001.2725), Phys. Rev. Lett. 104, 181301 (2010).
2. R. D. Sorkin, [Does locality fail at intermediate length-scales?](https://arxiv.org/abs/gr-qc/0703099), in Approaches to Quantum Gravity, Cambridge University Press (2009).
3. G. Brightwell, J. Henson and S. Surya, [A 2D model of causal set quantum gravity: the emergence of the continuum](https://arxiv.org/abs/0706.0375), Class. Quantum Grav. 25, 105025 (2008).
4. J. Trashorras, Large deviations for symmetrised empirical measures, J. Theor. Probab. 21, 397 (2008).
5. R. Kenyon, D. Král’, C. Radin and P. Winkler, [Permutations with fixed pattern densities](https://arxiv.org/abs/1506.02340), Random Struct. Algorithms 56, 220 (2020).
6. D. P. Rideout and R. D. Sorkin, [A classical sequential growth dynamics for causal sets](https://arxiv.org/abs/gr-qc/9904062), Phys. Rev. D 61, 024002 (2000).
7. G. Brightwell and N. Georgiou, [Continuum limits for classical sequential growth models](https://doi.org/10.1002/rsa.20278), Random Struct. Algorithms 36, 218 (2010).
8. R. Srivastava and S. Surya, [Implementing Bell causality in quantum sequential growth](https://arxiv.org/abs/2603.25503), arXiv:2603.25503 (2026).
9. F. Dowker and L. Glaser, [Causal set d’Alembertians for various dimensions](https://arxiv.org/abs/1305.2588), Class. Quantum Grav. 30, 195016 (2013).
10. D. J. Kleitman and B. L. Rothschild, [Asymptotic enumeration of partial orders on a finite set](https://doi.org/10.2307/1997200), Trans. Amer. Math. Soc. 205, 205 (1975).
11. F. Dowker, S. Johnston and S. Surya, [On extending the quantum measure](https://arxiv.org/abs/1007.2725), arXiv:1007.2725 (2010). A complex growth model whose measure does not extend.
12. S. Surya and S. Zalel, [A criterion for covariance in complex sequential growth models](https://arxiv.org/abs/2003.11311), arXiv:2003.11311 (2020). Models whose measure does extend.
