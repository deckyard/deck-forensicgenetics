# Match probability

## Minimum allele frequency

```
pmin = 5 / (2N)
```

Applied on read by `alleleFrequency`, per locus, with that locus's own `N`. An
unlisted allele is scored at `pmin`; a listed allele below `pmin` is raised to
it; the result is capped at 1. No floor when `N = 0`.

*NRC II (National Research Council, "The Evaluation of Forensic DNA Evidence",
1996), the minimum-allele-frequency recommendation.*

## Single-locus genotype frequency

NRC II recommendation 4.2, the Balding-Nichols sampling formula, conditioned on
one copy of the genotype already observed:

```
homozygote  aa:  [2θ + (1-θ)pa] · [3θ + (1-θ)pa] / [(1+θ)(1+2θ)]

heterozygote ab: 2 · [θ + (1-θ)pa] · [θ + (1-θ)pb] / [(1+θ)(1+2θ)]
```

At `θ = 0` these reduce to Hardy-Weinberg: `pa²` and `2 pa pb`. `θ` is in
`[0, 1)`; the result is capped at 1.

*NRC II recommendation 4.2; Balding & Nichols (1994).*

## Random match probability and the single-source LR

```
RMP = Π over loci of the genotype frequency
LR  = 1 / RMP
```

`log10 RMP` sums `log10` of the per-locus frequencies.

For an uncertain population with priors `w_i` (non-negative, summing to 1):

```
RMP_across = Σ over populations i of w_i · RMP_i
```

## Pooling frequency tables

```
p_pooled(a) = Σ_i p_i(a) · 2N_i / Σ_i 2N_i        N_pooled = Σ_i N_i
```

over the loci every input carries.

## Sampling uncertainty of a match probability

Counts are read back from the table: `x_a = p_a · 2N` (unrounded; 0 for an
unlisted allele). No `5/(2N)` floor.

Size-bias correction: the suspect's and the offender's genotype are added to
the database before the frequency is taken:

```
heterozygote ab:  p'_a = (x_a + 2) / (2N + 4)      p'_b = (x_b + 2) / (2N + 4)
homozygote  aa:   p'_a = (x_a + 4) / (2N + 4)
```

`sizeBiasGenotypeFrequency` evaluates NRC II 4.2 at `p'`; at `θ = 0` that is
`2 p'_a p'_b` or `p'_a²`. The combination with `θ` is the deck's (the
sources read state the frequencies only).

*Size-bias ("pseudocounting") method of Balding & Nichols (1994), "DNA profile
match probability calculation: how to allow for population stratification,
relatedness, database selection and single bands", Forensic Sci. Int.
64:125-140, as stated in Forensic Science Regulator, "Guidance: The use of
allele frequency databases to assign a likelihood ratio (LR) in human DNA
cases", FSR-GUI-0012 Issue 1 (February 2026), section 11.3 "Pseudocounting
(Size Bias method of Balding and Nichols)",
[FSR-GUI-0012 Issue 1, PDF](https://assets.publishing.service.gov.uk/media/5f5253a68fa8f54298e94927/FSR-G-213_DNA_profile_interpretation_Issue_2_Final.pdf)
(read 2026-11-05; the file at that address is FSR-GUI-0012 Issue 1, 29 pages,
under an older FSR-G-213 file name).
The original paper was not read.*

Bayesian estimator (`bayesianFrequency`), FSR-GUI-0012 section 11.4 with
`k` the listed alleles, also for an unlisted allele (`x = 0`):

```
PRIOR_UNIFORM:              f = (x + 1) / (2N + k)
PRIOR_ONE_OVER_K:           f = (x + 1/k) / (2N + 1)          (11.4.1)
PRIOR_ONE_OVER_K_PLUS_TWO:  f = (x + 1/(k + 2)) / (2N + 1)    (11.4.2)
```

FSR writes `n` for the allele total (`2N` here) and defines `k` as the
alleles with non-zero observations; `withLocus` refuses a zero frequency, so
that is the listed alleles. `bayesianRandomMatchProbability`
evaluates NRC II 4.2 at `f`; the combination with `θ` is the deck's.

*FSR-GUI-0012 Issue 1 (February 2026), sections 11.4.1-11.4.2 (same PDF as
above, read 2026-11-05). The uniform-prior form is the Dirichlet(1) posterior
mean; the section names the uniform prior without writing it out.*

Posterior bound (the highest-posterior-density approach): at each locus

```
(p_1, ..., p_k, p_rest) ~ Dirichlet(x_1 + α, ..., x_k + α, r)

α = 1        PRIOR_UNIFORM,  k = listed + profile alleles the table lacks
α = 1/k      PRIOR_ONE_OVER_K, same k
α = 1/(k+2)  PRIOR_ONE_OVER_K_PLUS_TWO, k + 2 categories = listed alleles +
             two unobserved slots; an unlisted profile allele takes a slot,
             unused slots' α join p_rest
r = 2N - Σ x_i, the count a partial table leaves (no prior; dropped if 0)
x_i scaled by 2N / Σ x_i when Σ x_i > 2N (a table summing above 1)
```

Both non-uniform priors are proper Dirichlets of total mass 1, so an
allele's posterior mean is `(x + α) / (2N + 1)`. For `PRIOR_ONE_OVER_K` that
is 11.4.1 when every profile allele is listed (`k = listed`), 11.4.2 when both
alleles of a heterozygote are unlisted (`k = listed + 2`), and neither with
one unlisted allele (`1/(listed + 1)`). `PRIOR_ONE_OVER_K_PLUS_TWO` has mean
11.4.2 in every case.

Only the profile's alleles enter the RMP, so the other classes are summed
into one (the Dirichlet aggregation property; exact). Per draw:
`G_j ~ Gamma(α_j, 1)` independently, `p_j = G_j / Σ G`, the genotype
frequency is NRC II 4.2 at `p`, and the RMP the product over independent
loci. The reported value is the nearest-rank quantile of `draws` simulated
`log10 RMP`, the `ceil(q · draws)`-th smallest, the product taken exactly in
decimal from `q`'s shortest decimal form (in float `0.07 · 100` is
`7.000000000000001`, rank 8); `likelihoodRatioLowerBound` is `10^-(level quantile)`.

Gamma deviates, `α ≥ 1` (Marsaglia & Tsang 2000):

```
d = α - 1/3,  c = 1 / sqrt(9d)
repeat: x ~ N(0, 1), v = (1 + c x)³ (retry if 1 + c x ≤ 0), u ~ U(0, 1)
until u < 1 - 0.0331 x⁴  or  ln u < x²/2 + d (1 - v + ln v)
return d v
```

and for `α < 1`, `Gamma(α + 1) · U^(1/α)`, taken in logarithms so a small `α`
cannot underflow. Normal deviates by the polar method: `v1, v2 ~ U(-1, 1)`,
`s = v1² + v2²` (retry unless `0 < s < 1`), `v1 m` and `v2 m` with
`m = sqrt(-2 ln s / s)`. Uniforms from Park-Miller (multiplier 48271), as
`popstats.hwePermutationTest`.

*Curran, Buckleton, Triggs & Weir (2002), "Assessing uncertainty in DNA
evidence caused by sampling effects", Science & Justice 42(1):29-37 (abstract
read: they prefer the highest-posterior-density method, with non-zero θ);
Curran & Buckleton (2011), "An investigation into the performance of methods
for adjusting for sampling uncertainty in DNA likelihood ratio calculations",
Forensic Sci. Int. Genet. 5(5):512-516 (abstract read: uniform against 1/k
prior); FSR-GUI-0012 section 11.4 (the 1/k and 1/(k + 2) priors); Cowell (2015),
arXiv:1509.08361, section 3 (the Dirichlet posterior `Dir(α_i + m_i)` from
database counts). Marsaglia & Tsang (2000), "A simple method for generating
gamma variables", ACM Trans. Math. Softw. 26(3):363-372; Marsaglia & Bray
(1964), "A convenient method for generating normal variables", SIAM Rev.
6(3):260-264. The full texts of Curran et al. (2002), Marsaglia & Tsang and
Marsaglia & Bray were not read; the two sampling algorithms were checked
against the GNU Scientific Library's implementations (`randist/gamma.c`,
which cites Marsaglia & Tsang, and `randist/gauss.c`).*

## Verbal equivalents of a likelihood ratio

| LR | Label (`VerbalEquivalent.label`) |
| --- | --- |
| `= 1` | no support |
| `(1, 10]` | weak support |
| `(10, 100]` | moderate support |
| `(100, 1000]` | moderately strong support |
| `(1000, 10⁴]` | strong support |
| `(10⁴, 10⁶]` | very strong support |
| `> 10⁶` | extremely strong support |

Below 1 the same labels apply to `1/LR` as support for the alternative:
`[0.1, 1)` weak, ..., `< 10⁻⁶` extremely strong. `statement` is the
guideline's first phrasing ("The forensic findings provide moderate support
for the first proposition rather than the alternative."), with the table's
elided "The forensic findings" written out and, below 1, the two propositions
exchanged.

The guideline's table lists the ranges as "2 - 10", "10 - 100", ...,
"1,000,000 and above" without saying which end is inclusive and calls them
indicative; upper-inclusive bands follow the guideline's speaker-recognition
example scale (p. 64: `1 < LR ≤ 10`, `0.1 ≤ LR < 1`, ...), and `(1, 2)` is put
in the weak band. Both are the deck's reading.

*ENFSI, "ENFSI Guideline for Evaluative Reporting in Forensic Science",
approved version 3.0 (2015), guidance note 4, table on p. 17,
<https://enfsi.eu/wp-content/uploads/2016/09/m1_guideline.pdf> (read
2026-11-05). The guideline cites Nordgaard, Ansell, Drotz & Jaeger (2012),
"Scale of conclusions for the value of evidence", Law, Probability and Risk
11:1-24.*
