# Causal-set links in 1+1 dimensions count mutual information

Preprint and code. Not peer reviewed.

A link in a causal set is a relation with nothing in between. For a random sprinkling of N elements into a causal interval of a 1+1 dimensional spacetime whose space is a line, the mean number of links is

```math
\langle N_0\rangle = N\,[\ln N+\gamma-2-I]+O(\sqrt N)
```

where I is the mutual information between the two null coordinates of a random element. It vanishes only when the interval is flat. For constant curvature R and volume V it has a closed form in Θ = RV/16.

The article also gives an exact identity, at every N, for the mean of the Benincasa–Dowker combination in 1+1 dimensions.

- Read the article: [article.md](article.md) or [article.pdf](article.pdf)
- Run the checks: see below

## Second article: links at the tip of a causal diamond

T. G. Hamilton (2026) found the leading term, at high density ρ, of the mean number of links at the tip of a small causal diamond in curved spacetime. The second article gives the next terms in 3+1 dimensions:

```math
E=A\sqrt\rho-3\ln\rho+C-\frac14\left(\frac32\right)^{3/2}R\,\frac{\ln\rho}{\sqrt\rho}+O\left(\frac{1}{\sqrt\rho}\right)
```

A and C are integrals over the light cone, and R is the scalar curvature at the tip.

- Read it: [article.md](links-at-the-tip/article.md) or [article.pdf](links-at-the-tip/article.pdf)
- Programs: `links-at-the-tip/code`. `tip_de_sitter.py` and `tip_plane_wave.py` take seconds; `tip_friedmann.py` takes about 10 minutes and also needs mpmath.

## Third article: phases of flat sprinklings

In a quantum sum over causal sets each one enters with the phase of its action. Do the random sprinklings of one flat region reinforce each other? In two dimensions, with the Benincasa–Dowker action and no smearing, they do not. For n points and every coupling b that is not a multiple of 2π,

```math
\left|\mathbb E\,e^{ibS}\right|\le n^{-cn},\qquad S=N_0-2N_1+N_2,\quad c>0
```

for large n. The constant c from the proof is tiny. The article also has simulations of the smeared action in two and four dimensions.

- Read it: [article.md](phases-of-flat-sprinklings/article.md) or [article.pdf](phases-of-flat-sprinklings/article.pdf)
- Programs: `phases-of-flat-sprinklings/code`. The compile commands are at the top of `exchanges.py` (seconds) and `smearing.py` (about 5 minutes). `first_order_4d.py` takes about 7 minutes. `slab4d.py` takes about 1 minute.

## Fourth article: action against entropy

Can a quantum sum over causal sets find the geometries of Einstein's equations if every causal set has the same weight and the phase of its action? The article has three results:

1. The mean smeared action responds to curvature with the coefficient that general relativity requires. This was checked for the conformal factor only.
2. The entropy of a random sprinkling also depends on the geometry, at order n. In four dimensions, among the conformally flat diamonds we simulated, positively curved ones have more entropy than the flat one.
3. Except at isolated values of the parameters, no scalar amplitude for sequential growth can carry the phase of the action and also satisfy covariance, the Markov sum rule and Bell causality. The same holds for operator amplitudes if each operator is that phase times a positive operator. For numbers, it is enough to require Bell causality between births that have some past.

- Read it: [article.md](action-against-entropy/article.md) or [article.pdf](action-against-entropy/article.pdf)
- Programs: `action-against-entropy/code`. The compile commands are at the top of each file. `growth.py` and `entropy_exact_2d.py` take seconds, `growth_lp.py`, `weaker_bell.py` and `emergent_action.py` less than a minute each, and `entropy_tables.py` about 35 minutes.

## Code of the first article

Python 3 with NumPy, SciPy and SymPy, and a C compiler.

| File | What it does | Time |
| --- | --- | --- |
| `code/constant_curvature.py` | Closed form of I against direct integration | seconds |
| `code/exact_mean.py` | Exact mean at finite N, without using the theorem | about 1 minute |
| `code/action_identity.py` | Exact identity for the mean of N − 2N₀ + 4N₁ − 2N₂ | seconds |
| `code/first_element.py` | Links of the first element of a de Sitter interval | seconds |
| `code/void_band.py` | Shows that the theorem fails when the density has gaps | seconds |
| `code/sprinkle.c` | Counts links in random sprinklings | minutes |

```
cd code
python3 constant_curvature.py
python3 exact_mean.py
python3 action_identity.py
python3 first_element.py
python3 void_band.py
gcc -O3 -o sprinkle sprinkle.c -lm && ./sprinkle 1 20000 300 1
```

## Status

No specialist has checked the proofs. We found no earlier statement of the main results of the four articles, which does not establish priority. If you know of one, or find an error, please open an issue.

The closest related work is T. G. Hamilton, [Causal-set links see light-cone focusing](https://doi.org/10.5281/zenodo.23851815) (2026), which treats dimension 3 and higher.

An AI system (Claude, Anthropic) was used extensively in the proofs, programs, literature search, checks and text. The author takes responsibility for the content.

## Author

Juan González Salgueiro

## Licence

Text under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under the [MIT License](code/LICENSE). See [LICENSE.md](LICENSE.md).
