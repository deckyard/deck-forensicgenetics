# Mutation models

## Stepwise mutation model

For allele `s` transmitted as `t`, a change of `k` repeat steps in one
direction:

```
P(t | s) = 1 - rate                                   if t = s
         = rate · (1 - decay) · decay^(k-1) / 2       otherwise

k = max(1, round(|value(s) - value(t)|))             exact decimal, halves up
F(x) = ½ · P(x | f1) + ½ · P(x | f2)                 alleged father (f1, f2)
```

The non-zero changes in both directions sum to `rate`. A microvariant
difference below one repeat counts as `k = 1`. Applied to the alleged father's
transmission only. `rate` and `decay` are in `[0, 1)`.

## Familias mutation models

`mutation.j`. At a locus with detectable alleles `1..n`, frequencies `π_i`
(floored table values times `1 - q`) and an optional silent allele `s`
(frequency `q`), a model is a matrix `M[i][j]` = P(`i` transmitted as `j`):

```
Equal          M[i][j] = rate / (n - 1)                     i ≠ j
               M[i][i] = 1 - rate

Proportional   p_j = π_j / S,  S = Σ_detectable π
               alpha = rate / S / Σ_j p_j (1 - p_j)
               M[i][j] = alpha · p_j                        i ≠ j
               M[i][i] = 1 - alpha + alpha · p_i

Stepwise       class(v) = round(10 (v - round(v)))         microvariant class,
                                                            round half to even (R)
               C_i = alleles with class(v_j) = class(v_i), j ≠ i
               O_i = alleles of other classes
               M[i][j] = rate · range^k_ij / Σ_{l in C_i} range^k_il    j in C_i, k = |v_i - v_j|
               M[i][j] = rate2 / |O_i|                                  j in O_i
               M[i][i] = 1 - rate          if O_i is empty
                       = 1 - rate2         if C_i is empty
                       = 1 - rate - rate2  otherwise

Silent         M[s][s] = 1,  M[s][j] = M[i][s] = 0
```

Stepwise needs distinct repeat values `v_i` (labels `15` and `15.0` would be
two alleles with `k = 0`, so a `.0` label and duplicate values throw) and
`range^k` representable for the largest `k` within a class.

Stepwise with `rate2 = 0` is Familias' "Stepwise"; with `rate2 > 0` its
"Extended stepwise". Every row sums to 1; an entry outside `[0, 1]` throws.
Proportional's expected rate `Σ π_i (1 - M[i][i])` is `rate` and it is
stationary.

**PM stationarisation.** With `p` the detectable frequencies normalised to 1,
`v` the stationary distribution of `M` (`v M = v`, `Σ v = 1`, by Gaussian
elimination), `R = 1 - Σ p_i M[i][i]` and `c = 1 - Σ v_i M[i][i]`:

```
d_i = R v_i / (c p_i)
S[i][j] = d_i M[i][j]                  i ≠ j
S[i][i] = 1 - d_i (1 - M[i][i])
```

Then `p S = p` and `Σ p_i (1 - S[i][i]) = R`. It throws when some
`d_i (1 - M[i][i]) > 1` or `v` is not unique.

**Parentage.** For a parent with genotype `(g1, g2)` and matrix `M`,
`T(x) = ½ M[g1][x] + ½ M[g2][x]`. Trio, child `(c1, c2)`:

```
P(C | M, F) = T_M(c1) T_F(c2) + T_M(c2) T_F(c1)        (one term if c1 = c2)
X uses T_F of the alleged father; Y uses T_F(x) = D(x | mother's, alleged father's alleles)
```

`T_M` uses the maternal matrix in both `X` and `Y`; the random man does not
mutate. The duo is the `kinship.j` duo with `T_F` from the paternal matrix.
`D` is the sampling formula of the theta section over the locus frequencies.

*Egeland, Kling & Mostad, "Relationship Inference with Familias and R",
Academic Press (2016); model definitions as implemented in the Familias R
package 2.6.4 (`FamiliasLocus`), cross-checked with pedmut 0.9.1
(`mutationMatrix`); Simonsson & Mostad (2016) for stationary models, PM as in
Familias' `stabilize` and pedmut's `makeStationary`.*

## Published mutation counts

`mutation.aabb2003Counts`: "Apparent Mutations Observed at STR Loci in the
Course of Paternity Testing", data from the AABB 2003 Annual Report (a
compilation of several years, 44 laboratories), as published by NIST STRBase
at <https://strbase.nist.gov/mutation.htm>. Read on 5 November 2026 from the
Internet Archive copy of 18 December 2020
(<https://web.archive.org/web/20201218004320/https://strbase.nist.gov/mutation.htm>);
the live STRBase site no longer serves the page. For each of 18 loci it gives
maternal and paternal mutations / meioses, mutations from either parent, and
totals; every row's parts add up to its totals (asserted). Rates:

```
total     = total mutations / total meioses
paternal  = paternal mutations / paternal meioses     (unassigned excluded)
maternal  = maternal mutations / maternal meioses     (unassigned excluded)
```

Each total rate rounds to STRBase's printed percentage (asserted).
