# Causal-set links in 1+1 dimensions count mutual information

Juan González Salgueiro

Preprint, 28 December 2026; revised 31 December 2026. Not peer reviewed.

## Abstract

A link in a causal set is a relation with nothing in between. We compute the mean number of links in a random sprinkling of a causal interval in any smooth 1+1 dimensional spacetime whose space is a line.

To leading order, curvature removes exactly I links per element, where I is the mutual information between the two null coordinates of a random element. The same number is lost by pairs with any fixed number of elements in between. In the limit of many elements, the flat interval is therefore the unique maximiser. For constant curvature I has a closed form that depends only on the product of curvature and volume.

## Setting

We consider globally hyperbolic 1+1 dimensional spacetimes whose Cauchy surfaces are lines, not circles. An interval between two timelike related events can then be written as the unit square of null coordinates (u, v). One event precedes another when both coordinates increase. Geometry enters only through the density of volume.

Let h(u, v) be that density, normalised to total mass one, with marginals g₁(u) and g₂(v). A sprinkling of N elements is then N independent points drawn from h. Let N<sub>k</sub> be the number of related pairs with exactly k elements in between, so N₀ counts links. The mutual information of u and v is

```math
I=\int_0^1\!\!\int_0^1 h\,\ln\frac{h}{g_1g_2}\,du\,dv\;\ge 0
```

The scalar curvature is proportional to ∂ᵤ∂ᵥ ln h divided by h. Hence I = 0 exactly when h is a product, that is, when the interval is flat.

## Theorem

**Theorem.** Suppose h is Hölder continuous with exponent α in (0, 1] and 0 < m ≤ h ≤ M. For each fixed k, as N → ∞,

```math
\langle N_k\rangle = N\big[\ln N-\psi(k+1)-2-I\big]+O\big(N^{1-\alpha/2}\big)
```

Here ψ is the digamma function, so −ψ(1) = γ. The hypotheses hold for every compact causal interval in a smooth spacetime of this kind, with α = 1.

The statement can also be read without geometry. It gives the mean number of covering pairs in the Hasse diagram of a random permutation sampled from the permuton with density h.

## Proof

We treat k = 0 first. Constants C and c depend only on m, M, α and the Hölder constant.

### Reduction to one element

Let V(x, y) be the mass of the interval between x and y. By linearity ⟨N₀⟩ = N∫h(x)Φ(x)dx, with

```math
\Phi(x)=(N-1)\int_{y>x}h(y)\,\big(1-V(x,y)\big)^{N-2}dy
```

Replacing (N−1)(1−V)<sup>N−2</sup> by N e<sup>−NV</sup> changes Φ by O(ln N/N).

Fix x = (u, v), write y = (u+a, v+b) and h₀ = h(x). Define the ray integral A(a) and its full length R₁(x), and define R₂(x) in the same way along v:

```math
A(a)=\int_0^a h(u+s,v)\,ds,\qquad R_1=A(1-u),\qquad R_2=\int_v^1 h(u,t)\,dt
```

### The region b ≤ a

Here V = bA(a)[1 + O(b<sup>α</sup>)] and h(y) = A′(a) + O(b<sup>α</sup>), while V ≥ m ab. The error from both replacements is at most

```math
C N\iint_{b\le a} b^\alpha(1+Nab)\,e^{-cNab}\,db\,da=O\big(N^{-\alpha/2}\big)
```

The part a < N<sup>−1/2</sup> is bounded by N∫a<sup>1+α</sup>da. The part a > N<sup>−1/2</sup> is bounded by N<sup>−α</sup>∫a<sup>−1−α</sup>da. Both are of the stated order.

The variable b runs up to min(a, 1−v). Extending it to a costs at most C E₁(cN(1−v)²), where E₁ is the exponential integral. Averaged over v this is O(N<sup>−1/2</sup>). What remains is

```math
\int_0^{1-u}\frac{A'(a)}{A(a)}\Big(1-e^{-N a A(a)}\Big)\,da
```

Since a = (A/h₀)[1 + O(a<sup>α</sup>)], replacing aA by A²/h₀ costs O(N<sup>−α/2</sup>). With A as the variable the integral is elementary:

```math
\int_0^{R_1}\Big(1-e^{-NA^2/h_0}\Big)\frac{dA}{A}=\frac12\Big[\ln\frac{NR_1^2}{h_0}+\gamma+E_1\Big(\frac{NR_1^2}{h_0}\Big)\Big]
```

Because R₁ ≥ m(1−u), the average of the E₁ term is O(N<sup>−1/2</sup>).

### Sum and average

The region a < b gives the same with R₂. Adding the two halves, and up to errors whose average is O(N<sup>−α/2</sup>),

```math
\Phi(x)=\ln N+\gamma+\ln R_1+\ln R_2-\ln h_0
```

At fixed v, R₁ decreases from g₂(v) to 0 as u goes from 0 to 1, with dR₁ = −h du. Therefore

```math
\int h\ln R_1\,du\,dv=\int_0^1\!dv\int_0^{g_2(v)}\!\ln R\,dR=\int g_2\ln g_2\,dv-1
```

The same holds for R₂ with g₁. The average of Φ is ln N + γ − 2 + ∫g₁ ln g₁ + ∫g₂ ln g₂ − ∫h ln h, which is ln N + γ − 2 − I.

### Pairs with k elements in between

The weight e<sup>−z</sup>, with z = NV, becomes z<sup>k</sup> e<sup>−z</sup>/k!. All error bounds hold with this weight. The elementary integral becomes the following, up to exponentially small terms in Z = NR₁²/h₀, which replaces γ by −ψ(k+1):

```math
\frac12\int_0^{Z}\ln\frac Zz\,\frac{z^ke^{-z}}{k!}\,dz=\frac12\big[\ln Z-\psi(k+1)\big]+\dots
```

This completes the proof. ∎

## Consequences

- **The flat interval is the unique asymptotic maximiser.** Among smooth causal intervals in 1+1 dimensions, it alone maximises the limit of ⟨N<sub>k</sub>⟩/N − ln N, for every fixed k. At finite N a small positive curvature can raise the mean slightly. For constant curvature the gain in our scan is at most about one link in total.
- **The loss does not depend on k.** It cancels at order N in the Benincasa–Dowker combination N − 2N₀ + 4N₁ − 2N₂. For smooth h the mean of that combination tends to 1 + ¼∫R dV. This does not follow from the error term above and is proved separately below. Link counts carry the further information I, which starts at order R².
- **Small intervals.** For curvature R and volume V, I = R²V²/1152 at leading order. This agrees with the first-order series of Machet and Wang for 1+1 links, which leaves no term linear in R at order N once expressed through the mean number of elements.
- **Locality test of Glaser and Surya.** The standard deviation of N₀ is O(√N ln²N), as shown below. For a fixed curved interval the link count therefore leaves the band ±√N around the flat value with probability tending to one.

### Bound on the fluctuations

1. By the Efron–Stein inequality, Var N₀ is at most N times the mean square change Δ when one point x is removed.
2. Let L₊ and L₋ be the numbers of future and past links of x. Removing x destroys those links, and creates one for each pair that had only x in between. Both members of such a pair are linked to x, so |Δ| ≤ L₊ + L₋ + L₊L₋.
3. The j-th factorial moment of L₊ is an integral over antichains of j points. Since m ≤ h ≤ M, it is at most a constant times the same moment for the minimal points of a homogeneous Poisson process.
4. For n ≥ 1 such points, the number of minimal ones is a sum of independent Bernoulli variables with means 1, 1/2, …, 1/n. Its j-th factorial moment is at most (1 + ln n)<sup>j</sup>, to be averaged over the Poisson number n. Hence the fourth moments of L₊ and L₋ are O(ln⁴N), uniformly in x.
5. By Cauchy–Schwarz the mean of Δ² is O(ln⁴N), so Var N₀ = O(N ln⁴N). ∎

The power of ln N is probably not sharp.

### Links of the first element

The formula for Φ(x) in the proof also holds at the lower corner of the square. If the lower tip of the interval is added as an element, its mean number of links is

```math
\Phi(0)=\ln N+\gamma+\ln\frac{R_1R_2}{h(0,0)}+O\big(N^{-\alpha/2}\big),\qquad R_1=\int_0^1h(u,0)\,du,\quad R_2=\int_0^1h(0,v)\,dv
```

In flat space the third term vanishes, in agreement with the exact value H<sub>N</sub>. For constant curvature it equals ln[ε/(Θ(1+ε)²)], in the notation of the section on constant curvature. Bolognesi and Lamb simulated a de Sitter interval of proper time 5 in units of the curvature radius. There the term is −1.315, with nothing left to adjust.

| N | This formula | Our sprinklings | Fit by Bolognesi and Lamb (their Figure 9), 0.890 ln N | Flat, H<sub>N</sub> |
| --- | --- | --- | --- | --- |
| 500 | 5.48 | 5.495 ± 0.014 | 5.53 | 6.79 |
| 1,000 | 6.17 | 6.174 ± 0.015 | 6.15 | 7.49 |
| 2,000 | 6.86 | 6.853 ± 0.016 | 6.76 | 8.18 |

## The Benincasa–Dowker mean: an exact identity

Let E be the mean of N − 2N₀ + 4N₁ − 2N₂. The theorem shows that its terms of order N cancel. A separate argument gives the value of what remains, for every N.

Write x = (u, v) and y = (u′, v′). Let H be the distribution function of h, and put f(w) = (1−w)<sup>N−2</sup>. Define

```math
L(x,y)=\partial_u\partial_v\ln V(x,y),\qquad K(y)=\partial_{u'}\partial_{v'}\ln H(y),\qquad \Xi(w)=wf(w)+\int_0^w f(t)\,dt
```

**Proposition.** Let h be positive and four times continuously differentiable on the closed square. For every N ≥ 2,

```math
E=1-N(N-1)\Big[\int H^2K\,f(H)\,dy+\iint_{x<y}h(y)\,V^2L\,\Xi''(V)\,dx\,dy\Big]
```

and, as N → ∞,

```math
E=1+\frac14\int R\,dV+O\Big(\frac{\ln N}{N}\Big)=1+\frac12\ln\frac{h(0,0)\,h(1,1)}{h(0,1)\,h(1,0)}+O\Big(\frac{\ln N}{N}\Big)
```

In flat space L and K vanish, so E = 1 for every N.

### Proof of the identity

V(x, y) is the product (u′−u)(v′−v) times F(x, y), the average of h over the interval, which is smooth and positive. So L is the same mixed derivative of ln F. It is bounded up to the diagonal, together with the derivatives of L used below; the highest one needs four derivatives of h. The same holds for K.

The binomial weights of N₀, N₁ and N₂ combine into a second derivative:

```math
E=N-N(N-1)\iint_{x<y}h(x)\,h(y)\,\big(w^2f\big)''\Big|_{w=V}\,dx\,dy
```

Since ∂ᵤ∂ᵥV = h(x), the definition of L gives, for any smooth function G,

```math
\partial_u\partial_vG(V)=h(x)\,\big(wG'\big)'\Big|_{w=V}-V^2L\,G''(V)
```

1. Take G = Ξ. Then wΞ′ = (w²f)′, so h(x)(w²f)″ = ∂ᵤ∂ᵥΞ(V) + V²LΞ″(V). Integrate over x < y. Because V = 0 when u = u′ or v = v′, and Ξ(0) = 0, the first term gives Ξ(H(y)).
2. Take G(w) = ∫₀ʷ(w−t)f(t)dt, for which (wG′)′ = Ξ and G″ = f. The same formula applied to H gives ∫h(y)Ξ(H)dy = G(1) + ∫H²K f(H)dy.
3. Here G(1) = 1/N, so N − N(N−1)G(1) = 1. This is the identity.

### Proof of the limit

V is at least min h times the product of the sides of the interval. The set of y with H(y) < w therefore has area O(w ln 1/w). The same bound holds for the set of pairs with V < w, and for those with y on an outer edge or at the outer corner of the square. The first integral is then O(ln N/N) after multiplication by N(N−1), because f decays like e<sup>−NH</sup>.

For the second, apply the same formula in the variables of y, with G = Λ and

```math
\Lambda(w)=w^2f(w)-2\int_0^w t f(t)\,dt,\qquad \big(w\Lambda'\big)'=w^2\,\Xi''
```

It becomes ∬L ∂ᵤ′∂ᵥ′Λ(V) plus a term with V²LL′Λ″(V), where L′ = ∂ᵤ′∂ᵥ′ ln V is bounded, which is again O(ln N/N). The function N(N−1)Λ(V) is bounded, vanishes at V = 0 and tends to −2 for V > 0. Integrate by parts in y, where the edges V = 0 contribute nothing. The remaining boundary and bulk terms add up to −2L(x, x), with the same error.

At coincident points L(x, x) = ¼ ∂ᵤ∂ᵥ ln h(x), because F(x, y) equals h at the midpoint up to terms in (u′−u)² and (v′−v)² that do not contribute there. Hence E tends to 1 + ½∬∂ᵤ∂ᵥ ln h, which is the stated limit. ∎

## Constant curvature

For an interval of volume V in de Sitter or anti-de Sitter space, set Θ = RV/16. The density is proportional to (1 − εUV)<sup>−2</sup> on the square −1 ≤ U, V ≤ 1, with ε = tanh Θ. The integrals can be done, and

```math
I(\Theta)=\ln\frac{\Theta}{\tanh\Theta}-2+\frac2\Theta\int_0^\Theta\big(\theta\coth\theta-\ln\cosh\theta\big)\,d\theta
```

This function is even in Θ. At order N, de Sitter and anti-de Sitter intervals of equal volume and opposite curvature therefore lose the same number of links. At finite N they differ by an amount of order Θ ln N/N per element. For small Θ it equals 2Θ²/9, which is R²V²/1152. For a long de Sitter interval it grows as ln Θ − 2 + 2 ln 2.

| Θ | I(Θ) | 2Θ²/9 |
| --- | --- | --- |
| 0.2 | 0.00880 | 0.00889 |
| 0.5 | 0.05246 | 0.05556 |
| 1 | 0.18108 | 0.22222 |
| 2 | 0.49026 | 0.88889 |
| 3 | 0.75906 | 2.00000 |

## Positivity is needed

Remove the band 1 < u + v < 1 + δ from a uniform density, which becomes ρ = 1/(1 − δ + δ²/2) outside it. Pairs facing each other across the gap add (π/2)ρδ(1−δ) links per element to the value given by the theorem. The predicted excess over flat space is therefore (π/2)ρδ(1−δ) − I. For δ = 0.3 it is 0.443 − 0.282 = 0.161.

The theorem has no such term, so it fails for every δ between 0 and 1. For δ below about 0.86 the total even exceeds the flat value. Causal intervals never have such gaps.

## Checks

The closed form agrees with direct integration of I to eight digits for the five values of Θ above, with either sign. An independent derivation and computation reproduced it. For a non-symmetric polynomial density, both sides of the exact identity for E agree to ten digits or better at N = 4, 10, 40 and 160. For constant curvature its limit is 1 + 4Θ; quadrature at N = 20,000 gives 4.984 for Θ = 1 and −3.000 for Θ = −1. Link counts were compared with the flat case. The finite-N column is a numerical integral of the exact mean, which does not use the theorem.

| Case | Sprinkled | Exact mean at finite N | Limit −I |
| --- | --- | --- | --- |
| De Sitter, Θ = 1, N = 20,000 | −0.1794 ± 0.0014 | −0.17959 | −0.18108 |
| Anti-de Sitter, Θ = −1, N = 20,000 | −0.1823 ± 0.0016 | −0.18251 | −0.18108 |
| De Sitter, Θ = 1, N = 200,000 |  | −0.18088 | −0.18108 |
| Anti-de Sitter, Θ = −1, N = 200,000 |  | −0.18126 | −0.18108 |
| De Sitter, k = 1, Θ = 1, N = 20,000 | −0.1755 ± 0.0013 | −0.17830 | −0.18108 |
| Empty band, δ = 0.3, N = 20,000 | +0.160 ± 0.006 |  | +0.161 |

The last entry for the empty band is the predicted excess of the previous section, (π/2)ρδ(1−δ) − I, not −I. The included program runs that case at N = 5,000, where it gives +0.151 ± 0.011. The sprinkled value for k = 1 differs from the exact mean by 2.2 standard errors.

## Relation to other work

The closest result is that of T. G. Hamilton (2026), who computes the links at the tip of a small curved diamond in every dimension d ≥ 3. There, links lie along the light cone and respond to the focusing of its rays, at first order in the Ricci tensor. The case of 1+1 dimensions is not included. It behaves differently: there is no focusing, and the response begins at second order in curvature. In 1+1 dimensions, Bolognesi and Lamb (2016) showed that the first element of a flat interval has H<sub>N</sub> links on average, the harmonic number. For a de Sitter interval they measured logarithmic growth by simulation, without a formula. The theorem concerns the total number of links, for any smooth curvature; its local form also accounts for their de Sitter data.

Glaser and Surya (2013) give the interval abundances of flat diamonds, to which the theorem reduces when I = 0. Machet and Wang (2020) give the first-order curvature corrections in small diamonds. For uniform points the mean is known exactly: ⟨N₀⟩ = (N+1)H<sub>N</sub> − 2N. It is the expected number of permutations that a random permutation covers in the strong Bruhat order (Adin and Roichman 2006, Theorem 4.1). Eppstein and Simons (2013) discuss Hasse diagrams of two-dimensional orders and the order N ln N of their edges for uniform points. Kenyon et al. study the entropy of permutons, which equals −I once each coordinate is transformed to have a uniform marginal.

Kastrati (2026) studies the propagator built from links in 1+1 dimensions with constant curvature, not the number of links. We read that paper only in part.

The limit 1 + ¼∫R dV is not new. Machet and Wang have it at first order in R. A Zenodo record of December 2026 (24871356) also stated it, for general regions with corners. Zenodo removed that record on 18 December 2026; we saw only its description and do not rely on it. We found no earlier statement of the exact identity at finite N.

The corner ratio R₁R₂/h(0,0), which gives the links of the first element, also appeared in a Zenodo record of 10 December 2026 (25033435). There its logarithm enters the variance of the two-dimensional action, not the mean number of links. Zenodo removed that record on 18 December 2026 as well; we saw only its description and do not rely on it.

## Status and use of AI

This text has not been peer reviewed, and no specialist has checked it. The proof, the exact identity, the closed form and the tables have been checked by numerical tests and by separate AI reviews only. Our literature searches found no earlier statement of the theorem, which does not establish priority. Corrections and references to earlier work are welcome.

An AI system (Claude, Anthropic) was used extensively: in finding and writing the proofs, in the programs, in the literature search, in the checks and in the text. The author takes responsibility for the content.

## References

1. D. M. T. Benincasa and F. Dowker, [The scalar curvature of a causal set](https://arxiv.org/abs/1001.2725), Phys. Rev. Lett. 104, 181301 (2010).
2. D. Eppstein and J. A. Simons, [Confluent Hasse diagrams](https://arxiv.org/abs/1108.5361), J. Graph Algorithms Appl. 17, 689 (2013).
3. L. Glaser and S. Surya, [Towards a definition of locality in a manifoldlike causal set](https://arxiv.org/abs/1309.3403), Phys. Rev. D 88, 124026 (2013).
4. T. G. Hamilton, [Causal-set links see light-cone focusing](https://doi.org/10.5281/zenodo.23851815), Zenodo preprint (1 November 2026).
5. R. Kenyon, D. Král’, C. Radin and P. Winkler, [Permutations with fixed pattern densities](https://arxiv.org/abs/1506.02340), Random Structures and Algorithms 56, 220 (2020).
6. L. Machet and J. Wang, [On the continuum limit of Benincasa–Dowker–Glaser causal set action](https://arxiv.org/abs/2007.13192), Class. Quantum Grav. 38, 015010 (2021).
7. T. Bolognesi and A. Lamb, Simple indicators for Lorentzian causets, Class. Quantum Grav. 33, 185004 (2016), arXiv:1407.1649.
8. R. M. Adin and Y. Roichman, [On degrees in the Hasse diagram of the strong Bruhat order](https://arxiv.org/abs/math/0505020), Sém. Lothar. Combin. 53, B53g (2006).
9. A. Kastrati, [Effective curvature coupling of link-based causal set propagators in 1+1 dimensions](https://arxiv.org/abs/2608.18753), arXiv:2608.18753 (2026).
