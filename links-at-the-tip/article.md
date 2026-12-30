# Links at the tip of a causal diamond: beyond leading order

Juan González Salgueiro

Preprint, 28 December 2026; revised 31 December 2026. Not peer reviewed.

## Abstract

T. G. Hamilton (2026) showed that the mean number of links at the tip of a small causal diamond is governed, at leading order in the density ρ, by the focusing of light rays. He gave the next two terms in flat space and left them open in curved spacetime. We compute them in four dimensions.

The next term is −3 ln ρ, with the same coefficient for every diamond in a convex normal neighbourhood of a smooth four-dimensional spacetime. We give the constant that follows as an integral over the light cone. It involves the volume density and the volume of thin intervals, with their first derivatives off the cone, plus an edge term. The next term is a fixed multiple of R ln ρ/√ρ, where R is the scalar curvature at the tip. The remainder is then O(1/√ρ).

## What is Hamilton’s and what is new

| Statement | Source |
| --- | --- |
| Flat diamond, leading term | Rideout and Zohren |
| Flat diamond: 3√(πN) − 3 ln N − 3γ, with N the mean number of elements | Hamilton (2026), eq. (12) |
| Leading term, of order √ρ, as an integral over the light cone | Hamilton (2026), for small diamonds |
| Volume of thin intervals at p = 0 from the focusing of light rays, and the lower bound on V | Hamilton (2026), Lemmas B and C, for small diamonds; Canli (2026), Theorem 3, without that restriction; the rescaling is due to Benincasa and to Belenchia, Benincasa and Dowker |
| Response of the leading term to Ricci and Weyl curvature | Hamilton (2026) |
| Leading term in any convex normal neighbourhood, without assuming a small diamond | This note; left open in Hamilton’s Remark 3.5, and close to a direct consequence of Canli’s Theorem 3 |
| Coefficient −3 of ln ρ in any such diamond | This note |
| Constant term as a light-cone integral, including the edge of the diamond | This note |
| Term in R ln ρ/√ρ | This note |

Hamilton extrapolated his curved numerical means with the finite-N form of the flat diamond, which already suggests that the logarithm is the same. He states no such result and lists the subleading orders as an open problem.

A. Canli (2026) proved, independently, that the volume of a thin interval in four dimensions is smooth up to the light cone. The proof below needs that fact, and we also give our own argument for it.

## Setting and theorem

Let x be the past tip of a causal diamond with future tip z, whose closure is compact and contained in a geodesically convex normal neighbourhood of a smooth four-dimensional spacetime. Sprinkle elements at density ρ and add x as an element. By time reversal the result also applies to the future tip. The mean number of links between x and the sprinkled elements of the diamond is

```math
E=\rho\int_{I(x,z)}e^{-\rho V(x,y)}\,dV_y
```

where V(x, y) is the volume of the interval between x and y. Choose any unit timelike vector u at x. For a direction n on the unit sphere, write points in normal coordinates as y = exp(qℓ + pℓ̄) with 0 ≤ p ≤ q, where ℓ = (1, n) and ℓ̄ = (1, −n). The proper time from x to y is then 2√(qp), and the light cone is p = 0. Define D, κ and Q by

```math
dV=2(q-p)^2D\,dq\,dp\,d\Omega,\qquad V(x,y)=\pi(2qp)^2\kappa,\qquad Q=\frac D\kappa
```

In flat space D = 1, κ = 1/6 and Q = 6. At p = 0, κ is 4/π times the coefficient that Hamilton also calls κ, in his eq. (17).

The past light cone of z is smooth near the edge of the diamond. It is transversal to the null ray from x there, since otherwise x and z would be null related. By the implicit function theorem it is the surface q = L(n) + b(n)p + O(p²), with L and b smooth and the error uniform in n.

**Theorem.** As ρ → ∞,

```math
E=A\sqrt\rho-3\ln\rho+C+O\Big(\frac{\ln\rho}{\sqrt\rho}\Big)
```

```math
A=\frac12\int d\Omega\int_0^{L}\frac{q\,D}{\sqrt\kappa}\Big|_{p=0}dq
```

```math
C=-\frac{3}{4\pi}\int d\Omega\Big[\ln\frac{2\pi L^4}{3}+\gamma\Big]+\int d\Omega\Big\{\int_0^L\Big[\frac{6-Q}{2\pi q}+\frac{\partial_pQ}{4\pi}\Big]_{p=0}dq+\frac{b\,Q(L)}{4\pi}\Big\}
```

The functions L, b and Q depend on the choice of u. The numbers A and C do not, because E does not.

## Proof

### Thin intervals

**Lemma.** κ is a smooth function of (q, p/q, n) on a neighbourhood of the closed diamond in 0 ≤ p ≤ q, including p = 0 and q = 0. It is bounded below by a positive constant, and κ − 1/6 is q² times a smooth function of the same variables. Hence κ(q, p, n) = κ(q, 0, n) + O(qp), uniformly in n.

The neighbourhood is needed because the edge can lie at q < L. Here and in the proof, causal relations are taken inside the convex neighbourhood. For y in the diamond this changes nothing, because every causal curve from x to y then stays in the closed diamond. Since the causal relation of a convex neighbourhood is closed, J(x, y) is still compact and contained in it for y close to the closed diamond.

1. Write points as sℓ + wℓ̄ + ξ, with ξ orthogonal to both. Put ε² = p/q and rescale s by q, w by qε² and ξ by qε. By the Gauss lemma the metric divided by (qε)² extends smoothly to ε = 0, where it is a plane wave, and to q = 0, where it is flat.
2. In these variables the two tips are fixed. In the limiting plane wave, the section of the interval at each point of the ray lies between two quadrics. It is bounded if and only if S₋ + S₊ > 0, where S₋ and S₊ are the shape operators of the two light cones (Hamilton 2026, Lemma B). A zero eigenvalue would give a Jacobi field that vanishes at both ends of the ray segment, which the convex neighbourhood excludes. The sum is positive near x, where S₋ → +∞, so it is positive throughout. In the rescaled variable s, at each end one operator grows like the inverse distance and the other stays bounded, so the sum is bounded below by a positive constant, uniformly in 0 ≤ q ≤ L and n. The sections are uniformly bounded, and the interval of the plane wave is compact.
3. The interval stays in a fixed compact set when the metric is close to the plane wave. In the rescaled coordinates (s, w, ξ) let y(t) = (1, t, 0) with 0 ≤ t ≤ 1, and let K be a compact neighbourhood of the plane-wave interval between x and y(1). In the plane wave ∂/∂w is null, so that interval contains those for all t ≤ 1. The rescaled metrics are defined on K once ε or q is small, and converge there smoothly. For a metric in the family, J(x, y(0)) is the ray segment. If J(x, y(1)) is not inside the interior of K, let t\* be the first t at which J(x, y(t)) meets the boundary of K. Every point of I(x, y(t\*)) lies in I(x, y(t)) for t slightly smaller, so J(x, y(t\*)) is contained in K. It contains a causal curve from x through a point of the boundary to y(t\*). If this happened for metrics arbitrarily close to the limit, those curves would have a causal limit curve, because s + δw with δ small is a time function on K for the limit metric and all nearby ones. The limit would join x to some y(t) through a point of the boundary of K, which is impossible.
4. The interval is bounded by two light cones. They are smooth away from the tips and cross transversally, because parallel null normals would give an unbroken null geodesic between timelike separated points. At each tip the cone is fixed in the normal coordinates of that tip. So the rescaled volume is smooth in (q, ε, n).
5. Reflecting ξ exchanges ε and −ε. The volume is even in ε, hence smooth in p/q. At q = 0 it has its flat value, and the metric differs from flat by O(q²).
6. This covers a neighbourhood of p = 0 and of q = 0. On the rest of the diamond y is timelike separated from x and stays away from the light cone, and V is smooth by the same transversality argument. The limiting volumes at p = 0 and q = 0 are positive, so compactness gives the lower bound.

The density D is smooth in normal coordinates, with D = 1 + O(q²). Since q ≥ p, the lemma gives V ≥ c₀q²p² ≥ c₀p⁴ for some c₀ > 0, so points with p bounded away from zero contribute an exponentially small amount.

### The integral over p

Put a² = 4πρq²κ(q, 0, n). For fixed q and n, the integrand is 2ρ(q−p)²D exp(−4πρq²p²κ).

- **Order zero in p** gives half √ρ times qD/√κ, which is the leading term.
- **First order in p** collects −4qp from the measure and the first derivatives of D and κ. With ∫p e<sup>−a²p²</sup>dp = 1/(2a²) and ∫p³e<sup>−a²p²</sup>dp = 1/(2a⁴), it gives the following, at p = 0:

```math
-\frac{Q}{2\pi q}+\frac{1}{4\pi}\Big(\frac{\partial_pD}{\kappa}-\frac{D\,\partial_p\kappa}{\kappa^2}\Big)=-\frac{Q}{2\pi q}+\frac{\partial_pQ}{4\pi}
```

- **The edge.** The strip between q = L and q = L + bp adds 2ρL²D b∫p e<sup>−a²p²</sup>dp = bQ(L)/(4π).

### The logarithm

Since Q = 6 + O(q²), only −6/(2πq) is singular at the tip. The flat problem with the same L can be done exactly. With m = qp and c = 2πρ/3, each direction contributes

```math
2\rho\int_0^{L^2}e^{-cm^2}\Big[\frac{L^2}{2}-2m\ln\frac{L}{\sqrt m}-\frac{m^2}{2L^2}\Big]dm
=\frac{\sqrt{6}}{4}L^2\sqrt\rho-\frac{3}{4\pi}\Big[\ln(cL^4)+\gamma\Big]+O(\rho^{-1/2})
```

The length L enters only inside the logarithm, so the coefficient of ln ρ is −3/(4π) in every direction. Integrated over the sphere it is −3.

### The remainder

Subtract from the integrand its flat counterpart, with D = 1, κ = 1/6 and the same L. By the lemma, D − 1 and κ − 1/6 are q² times smooth functions of (q, p/q, n), and V ≥ c₀q²p². All bounds below are uniform in n.

Fix a small δ > 0. In both integrals the part with p ≥ δ is exponentially small, so we take p ≤ δ. There the diamond is exactly p ≤ q ≤ L + bp + O(p²), and by the lemma D and κ are defined and smooth on a neighbourhood of it.

1. **Corner, q ≤ ρ<sup>−1/4</sup>.** The difference is O(ρq⁴), on a region p ≤ q of area O(ρ<sup>−1/2</sup>). It contributes O(ρ<sup>−1/2</sup>). The parts of A√ρ and C with q ≤ ρ<sup>−1/4</sup>, after the same subtraction, are also O(ρ<sup>−1/2</sup>).
2. **Rest of the cone, q ≥ ρ<sup>−1/4</sup>.** After the terms of order zero and one in p, the remainder of the subtracted integrand is O(ρq²p²) times a Gaussian of width 1/(q√ρ). Every second-order term carries a factor q² from D − 1 or κ − 1/6, and powers of ρq²p² are absorbed in the Gaussian. Its integral over p is O(ρ<sup>−1/2</sup>/q), and the integral of that over q is O(ρ<sup>−1/2</sup> ln ρ). Extending the p integral of the subtracted terms of order zero and one from p ≤ q to infinity costs O(q exp(−c₁ρq⁴)) at each q, with c₁ > 0, hence O(ρ<sup>−1/2</sup>) in total.
3. **Edge.** The O(p²) terms in the boundary, and the variation of the integrand across the strip, give ρ∫p²e<sup>−a²p²</sup>dp = O(ρ<sup>−1/2</sup>). ∎

## The scalar curvature term

The next correction again has a logarithm that comes only from the tip:

```math
E=A\sqrt\rho-3\ln\rho+C-\frac14\Big(\frac32\Big)^{3/2}R(x)\,\frac{\ln\rho}{\sqrt\rho}+O\Big(\frac1{\sqrt\rho}\Big)
```

The sign convention is R > 0 for de Sitter space.

1. Subtract the flat counterpart as before; by the exact formula above it has no term in ln ρ/√ρ. Put σ = p/q and v = √ρ qp. By the lemma the difference of the integrands is ρq⁴ exp(−c₁v²) times a function of (q, σ, n, v) that is smooth in (q, σ, n), with derivatives polynomially bounded in v. Expand it in σ at fixed v. Orders zero and one give A√ρ and C. Order two integrates over p to ρ<sup>−1/2</sup> G(q, n)/q, with G smooth.
2. The rest is O(ρqp³) times a Gaussian. Its integral over p is O(ρ<sup>−1</sup>q<sup>−3</sup>), and the integral of that over q ≥ ρ<sup>−1/4</sup> is O(ρ<sup>−1/2</sup>). The corner, the edge and the extension of the p integral are O(ρ<sup>−1/2</sup>) by the bounds of the previous section; extending the term of order two costs O(q exp(−c₁ρq⁴)) in the same way. The integral of dq/q from ρ<sup>−1/4</sup> to L is (1/4) ln ρ + ln L, so the coefficient of ln ρ/√ρ is one quarter of the integral of G(0, n) over the sphere.
3. G(0, n) involves only the parts of D and κ of degree two in the normal coordinates. A part of degree k gives q<sup>k−3</sup>dq, there is no degree one, and squares of degree-two terms have degree four. The degree-two parts are linear in the Riemann tensor at x. So the coefficient is a universal linear function of the Riemann tensor at x.
4. E does not depend on u, and the coefficients of an asymptotic expansion are unique, so this function is Lorentz invariant. The trace-free Ricci and Weyl tensors admit no invariant linear function. Only a multiple of R remains.
5. It is therefore enough to compute it for constant curvature. With τ² = 4qp the small-interval expansions are then D = 1 + Rτ²/24 and κ = (1/6)(1 − Rτ²/72).
6. Insert them in the flat integral, with m = qp and c = 2πρ/3. The part with a logarithm is

```math
8\pi\rho\,R\int_0^\infty e^{-cm^2}\Big[\frac{m}{6}+\frac{c\,m^3}{18}\Big]m\ln m\,dm\;\to\;-\frac{\ln\rho}{2}\cdot8\pi\rho\,R\,\frac{\sqrt\pi}{16\,c^{3/2}}
```

This equals the stated term. The volume expansion in step 5 is the standard one of Gibbons and Solodukhin, used here and not derived again.

In principle this term isolates the scalar curvature at one element from the mean link count as a function of ρ, because no other term up to this order has the same dependence on ρ. In practice it is far below the statistical noise of a single sprinkling, and hard to separate from the 1/√ρ term.

## Checks

In every case E was computed by quadrature from its definition, without the theorem. The constants A and C were computed separately from the geometry of the light cone.

### De Sitter space

For a diamond of proper time T and unit curvature radius, L = tanh(T/2). The theorem predicts that C exceeds the flat expression with the same L by 10L². At ρ = 10⁹ the measured excess is 9.984L² for T = 1 and 9.994L² for T = 2. The remainder follows the R term: for T = 1 it is −0.00343, against −0.00361 from that term alone.

### Expanding and contracting universes

The metric is Ω(t)² times the flat one, on a diamond of coordinate height 1 starting at t = 0. “Boost” is the rapidity of the axis relative to comoving observers.

| Ω(t) | Boost | A | C predicted | C fitted |
| --- | --- | --- | --- | --- |
| 1 + 0.2t | 0 | 2.333739 | 3.1923161 | 3.1923161 |
| 1 + 0.8t | 0 | 3.869899 | −0.0502025 | −0.0502025 |
| 1 + 0.8t | 0.6 | 4.377469 | −0.9232169 | −0.9232170 |
| 1 − 0.4t | 0.6 | 1.162129 | 7.2820728 | 7.2820728 |
| 1 + 0.5t² | 0 | 2.370633 | 4.7018020 | 4.7018018 |
| 1 + 0.3t + 0.4t² | 0.5 | 3.285042 | 2.4311507 | 2.4311506 |

A free fit of the coefficient of ln ρ gives −3 to about eight decimals. The coefficient of ln ρ/√ρ was fitted in the last two cases: −2.75562 and −2.20449, against −2.75568 and −2.20454 predicted. For Ω = 1 − 0.2t we find A = 1.563899809, in agreement with the value 1.56389981 published by Hamilton for the time-reversed diamond.

### A gravitational wave in vacuum

The metric is the exact plane wave ds² = −2 dU dV − k(X² − Y²) dU² + dX² + dY², with k constant. It has zero Ricci tensor and nonzero Weyl tensor. The diamond has proper time 1. Rays along the wave refocus when √(k/2) reaches π, so the last case is close to a caustic.

| k | A (flat: 1.923825) | C predicted | E − A√ρ + 3 ln ρ at ρ = 10⁶ | At ρ = 10⁸ |
| --- | --- | --- | --- | --- |
| 4 | 1.949302 | 4.20295 | 4.19621 | 4.20175 |
| 9 | 2.074003 | 3.38690 | 3.38358 | 3.38588 |
| 16 | 2.822384 | −1.72662 | −1.70529 | −1.72613 |

At ρ = 10⁸ the differences from C are at most 0.0012. That is no larger than the quadrature error, about one part in 10⁷ of E. The table therefore confirms C to about 10⁻³, but it does not test how the remainder decays.

A separate calculation in Brinkmann coordinates does. There E, A and C reduce to low-dimensional integrals, which give the same A and C. With all coefficients left free, the coefficient of ln ρ is −3.000000, −2.999998 and −2.99985.

| k | (E − A√ρ + 3 ln ρ − C)√ρ at ρ = 10⁶ | At ρ = 10⁷ | At ρ = 10⁸ | Fitted coefficient of ln ρ/√ρ |
| --- | --- | --- | --- | --- |
| 4 | −6.6711 | −6.6699 | −6.6695 | −0.00002 |
| 9 | −3.2488 | −3.2409 | −3.2384 | −0.0002 |
| 16 | 21.500 | 21.587 | 21.615 | −0.010 |

The products settle to constants, so the remainder falls as 1/√ρ. The fits, with A, C and −3 fixed, are consistent with no logarithm, as the R term requires when R = 0. The last case is the least precise because it is close to a caustic.

## Scope

The theorem concerns the mean number of links of one tip, in four dimensions, before any caustic. It does not cover fluctuations, other dimensions, or the total number of links in the diamond.

## Programs

The folder `code` has one program for each of the three checks: `tip_de_sitter.py`, `tip_friedmann.py` and `tip_plane_wave.py`. They compute E from its definition and compare it with the theorem. The first plane-wave table comes from a slower program that is not included; the second table supersedes it.

## Status and use of AI

This text has not been peer reviewed, and no specialist has checked it. The step that most needs a specialist is the lemma on thin intervals. Our literature searches, the last on 28 December 2026, found no earlier statement of the subleading terms in curved spacetime, which does not establish priority. Corrections and references to earlier work are welcome.

An AI system (Claude, Anthropic) was used extensively: in finding and writing the proof, in the programs, in the literature search, in the checks and in the text. All reviews before posting were done by AI. Hamilton (2026) also declares substantial help from Claude, so agreement between the two works is not fully independent evidence. The author takes responsibility for the content.

## References

1. T. G. Hamilton, [Causal-set links see light-cone focusing](https://doi.org/10.5281/zenodo.23851815), Zenodo preprint (1 November 2026).
2. A. Canli, [The continuum limit of the four-dimensional causal set action in regions without null conjugate points](https://github.com/arhancanli/quantavane-causal-set-continuum-limit), GitHub preprint (December 2026).
3. G. W. Gibbons and S. N. Solodukhin, [The geometry of small causal diamonds](https://arxiv.org/abs/hep-th/0703098), Phys. Lett. B 649, 317 (2007).
4. D. Rideout and S. Zohren, [Evidence for an entropy bound from fundamentally discrete gravity](https://arxiv.org/abs/gr-qc/0606065), Class. Quantum Grav. 23, 6195 (2006).
5. D. M. T. Benincasa, The Action of a Causal Set, PhD thesis, Imperial College London (2013).
6. A. Belenchia, D. M. T. Benincasa and F. Dowker, [The continuum limit of a 4-dimensional causal set scalar d’Alembertian](https://arxiv.org/abs/1510.04656), Class. Quantum Grav. 33, 245018 (2016).
