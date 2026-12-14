# Population statistics

`popstats.j`. `p_i` are the listed frequencies rescaled to sum to 1 (no
`5/(2N)` floor); `Sk = Σ p_i^k`; `N` individuals, `2N` alleles. Frequency
statistics assume Hardy-Weinberg proportions.

```
He        = 1 - S2                                          Nei (1973)
He_unb    = 2N / (2N - 1) · (1 - S2)                        Nei (1978), eq. 2
MP        = Σ over genotypes of P(g)² = 2 S2² - S4          Fisher (1951); Jones (1972)
PD        = 1 - MP
PIC       = 1 - S2 - Σ_{i<j} 2 p_i² p_j² = 1 - S2 - (S2² - S4)
                                                            Botstein et al. (1980), p. 320
TPI       = 1 / (2 S2)                                      Brenner & Morris (1990), V.C.3
PE_trio   = 1 - 2 S2 + S3 + 2 S4 - 3 S5 - 2 S2² + 3 S2 S3   Jamieson & Taylor (1997), eq. 1a
PE_duo    = 1 - 4 S2 + 2 S2² + 4 S3 - 3 S4                  Jamieson & Taylor (1997), eq. 2a
```

`PE_trio` is the exclusion probability with the mother typed, `PE_duo` with
only child and alleged father typed. Both were checked against direct
enumeration over all mother, child and man genotypes; two alleles at .5 give
3/16 and 1/8.

Across independent loci:

```
MP_comb  = Π MP          log10 MP_comb = Σ log10 MP
PD_comb  = 1 - Π MP
PE_comb  = 1 - Π (1 - PE)              log10 (1 - PE_comb) = Σ log10 (1 - PE)
TPI_comb = Π TPI
```

From a sample of `n` people with `H` the heterozygote share and `h = 1 - H`
(Brenner & Morris use the letters the other way round):

```
p̂_i      = copies of allele i / 2n                          gene counting
MP_obs   = Σ over observed genotypes of x_g²                 Fisher (1951)
TPI_obs  = 1 / (2h)                                          Brenner & Morris (1990), V.C.3
PE_obs   = H² (1 - 2 H h²)                                   Brenner & Morris (1990), V.B.2
```

## Hardy-Weinberg tests

Conditional on the allele counts `n_i`, a genotype table `n_ij` has the
Levene-Haldane probability

```
P(n_ij | n_i) = n! · Π n_i! · 2^H / ((2n)! · Π_{i<=j} n_ij!)
```

with `H` the number of heterozygotes (Levene 1949; Haldane 1954; Guo &
Thompson 1992). The p-value is the total probability of tables no more
likely than the observed one; probabilities within a relative `1e-7` are
ties.

- `hweExactTest`, biallelic: the heterozygote-count distribution from its
  mode by the recurrences of Wigginton et al. (2005), eq. 2:

  ```
  P(h - 2) = P(h) · h (h - 1) / (4 (hom_r + 1)(hom_c + 1))
  P(h + 2) = P(h) · 4 hom_r hom_c / ((h + 2)(h + 1))
  ```

  then normalised. Terms are relative to the mode's; an observed count below
  float range relative to it gives `p = 0`.
- `hwePermutationTest`, any number of alleles: the `2n` alleles are shuffled
  (Fisher-Yates) and re-paired `B` times, which samples tables from the
  conditional distribution above (Guo & Thompson 1992, Monte Carlo test). With
  `r` shuffled tables no more likely than the observed one,
  `p = (r + 1) / (B + 1)` (Phipson & Smyth 2010). The generator is Park-Miller,
  `x ← 48271 x mod (2^31 - 1)` (Park & Miller 1988; Park, Miller & Stockmeyer 1993), with rejection so each
  draw is exactly uniform.

## F-statistics

Weir & Cockerham (1984), *Evolution* 38(6):1358-1370. Per allele, `r`
population samples, `n_i` individuals in sample `i`, `p_i` the allele's
frequency and `h_i` the share of individuals heterozygous for it:

```
n̄  = Σ n_i / r                    n_c = (r n̄ - Σ n_i² / (r n̄)) / (r - 1)
p̄  = Σ n_i p_i / (r n̄)            h̄   = Σ n_i h_i / (r n̄)
s² = Σ n_i (p_i - p̄)² / ((r - 1) n̄)
a  = n̄ / n_c · [s² - (p̄ (1 - p̄) - (r - 1) s² / r - h̄ / 4) / (n̄ - 1)]
b  = n̄ / (n̄ - 1) · [p̄ (1 - p̄) - (r - 1) s² / r - (2 n̄ - 1) h̄ / (4 n̄)]
c  = h̄ / 2

θ = Σ a / Σ (a + b + c)     F = Σ (a + b) / Σ (a + b + c)     f = Σ b / Σ (b + c)
```

Sums run over alleles for one locus, over alleles and loci for the multilocus
estimate. With one sample (`r = 1`) the `s²` terms vanish and only `f` is
defined:

```
f = 1 - 2 (n - 1) Ho / (2 n He - Ho)        He = 1 - Σ p̂², Ho observed
```

Verified (5 November 2026) against the Genepop documentation (R package
`genepop` 1.2.17, `inst/doc/GenepopS.tex`, section "ANOVA estimators: single-
and multilocus definitions"): its worked example `Fmulti.txt` (3 samples, 3
loci) gives per-locus and 1984-multilocus FIS, FST and FIT that
`fStatistics` reproduces to the 4 places printed (asserted in
`src/popstats_test.j`), and its single-group form
`FIS = (MSI - MSG) / (MSI + MSG)` equals `b / (b + c)` at `r = 1`. The
components also agree to rounding with hierfstat's ANOVA implementation
(`R/nwc.R`, `sigma² = MSG, (MSI - MSG)/2, (MSP - MSI)/(2 n_c)`) on random
data. Genepop's own multilocus weighting and Weir's (1996) `S1, S2, S3`
weighting differ slightly from the 1984 sums and are not implemented.

## Linkage disequilibrium

Genotypic disequilibrium between two loci, phase unknown (the test of
Genepop's option 2; Raymond & Rousset 1995, *J. Hered.* 86(3):248-249). The
`n` individuals form a contingency table, rows the genotypes at the first
locus, columns those at the second. Under independence, given the margins,

```
P(n_ij | r_i, c_j) = Π r_i! · Π c_j! / (n! · Π n_ij!)
```

`ldPermutationTest` shuffles the second locus's genotypes among individuals
(Fisher-Yates, the Park-Miller generator above), which draws tables from
exactly this distribution. Zaykin, Zhivotovsky & Weir (1995, *Genetica*
96(1-2):169-178) permute alleles and score the conditional probability of the
multi-locus array, which tests within- and between-locus association
together; here single-locus genotypes are permuted whole (conditioning on
them), so only between-locus association is tested. With `r` of `B` shuffled tables no more probable than the
observed one (ties within a relative `1e-7`), `p = (r + 1) / (B + 1)`
(Phipson & Smyth 2010). Genepop evaluates the same conditional distribution
by Markov chain and by default uses the G statistic; this is its probability
test.

## Kit panels

Locus lists only; no estimator. Autosomal STRs per panel, non-autosomal
markers excluded (`panels.Panel.otherMarkers`):

- **CODIS13**: Budowle B, Moretti TR, Niezgoda SJ, Brown BL (1998), "CODIS and
  PCR-based short tandem repeat loci: law enforcement tools", *Proc. 2nd
  European Symposium on Human Identification*, Promega, 73-88.
- **CODIS20**: Hares DR (2015), "Selection and implementation of expanded CODIS
  core loci in the United States", *Forensic Sci. Int. Genet.* 17:33-34.
- **ESS**: Council Resolution 2009/C 296/01 of 30 November 2009, *OJ* C 296,
  Annex 1; Gill P et al. (2006), *Forensic Sci. Int.* 156:242-244.
- **Kits**: the manufacturers' manuals - Thermo Fisher GlobalFiler™, NGM SElect™
  and Identifiler™ Plus user guides; Promega PowerPlex™ Fusion, Fusion 6C and
  ESX 17 technical manuals; QIAGEN Investigator™ ESSplex™ SE QS and IDplex™ Plus
  handbooks.

## Database search

Allele sharing at a locus is identity by state: the size of the multiset
intersection of the two genotypes,

```
IBS(Ga, Gb) = |{a1, a2} ∩ {b1, b2}|  (multisets),  IBS ∈ {0, 1, 2}
```

Direct-search verdicts are counting rules, not statistics (see
[search](../reference/search.md)). A familial search ranks by the pairwise
kinship LR of [Kinship: joint genotype probability](formulae-kinship.md#kinship-joint-genotype-probability),
`rel` against unrelated, evaluated by `kinship.kinshipLRAt` per locus and
multiplied over the loci both profiles carry.

*Bieber FR, Brenner CH, Lazer D (2006), "Finding criminals through DNA of
their relatives", Science 312:1315-1316, for LR-ranked familial searching.*
