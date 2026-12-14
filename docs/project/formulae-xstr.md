# X-chromosomal STRs

`xstr.j`, θ = 0. A male has one allele (or haplotype) `x`, a female an
unordered pair `G`. With `P(G)` the Hardy-Weinberg genotype frequency and
`Q(G, i)` as in [Kinship](formulae-kinship.md#kinship-joint-genotype-probability):

```
male match probability        px
female match probability      P(G)

male A, male B                k0 · px py + k1 · [x == y] · px
male A, female B              px · (k0 · P(Gb) + k1 · Q(Gb, x))
female A, female B            k0 · P(Ga) P(Gb) + k1 · T1(Ga, Gb) + k2 · [Ga == Gb] · P(Ga)

LR = P(A, B | rel) / P(A, B | alt)
```

`k2 = 0` for a pair with a male. X coancestry, the probability that an allele
drawn from each is IBD: `k2/2 + k1/4` (two females), `k1` (two males),
`k1/2` (mixed). The relationship constants are derived from X transmission (a
father passes his X to daughters only, whole; a mother passes one of her two)
and checked against the coancestry values of Gomes et al. (2020), Table 5.

Daughter `C = (c1, c2)`, mother `M`, alleged father's allele `f`, `F(x)` the
probability he passes `x` (the stepwise `P(x | f)` of `kinship.j`, 1 or 0
without mutation):

```
trio   X = T(M, c1) F(c2) + T(M, c2) F(c1)        Y = T(M, c1) p(c2) + T(M, c2) p(c1)
duo    X = F(c1) p(c2) + F(c2) p(c1)              Y = P(C)
       (one term each when c1 == c2)              PI = X / Y
```

`T(M, x)` is the mother's Mendelian transmission probability. Without
mutation the duo index equals the father-daughter LR.

Linkage groups: a group's alleles form one haplotype, scored from the
group's table (`max(listed, minFrequency)`). A female's probability at a group
sums over the unordered haplotype pairs her genotypes allow (`2^(h-1)` for `h`
heterozygous loci); a pairwise term sums over both persons' pairs. In the trio
the mother's transmission averages over her pairs weighted by
`P(pair) / Σ P(pair)`. The pair sum is evaluated factorised, in time linear
in the pair counts: the `k0` part is `P(A) P(B)`; a haplotype `x` lies in at
most one of B's pairs, so `Σ_B Q(Gb, x)` is the frequency of its partner
there and `[Ga == Gb]` is a lookup. Mutation within a group is the product of per-locus
probabilities. A group is inherited without recombination; groups and
ungrouped loci multiply.

*Pinto N, Gusmão L, Amorim A (2011), "X-chromosome markers in kinship
testing: a generalisation of the IBD approach identifying situations where
their contribution is crucial", Forensic Sci. Int. Genet. 5(1):27-32, for the
X-chromosomal IBD approach; Gomes I, Pinto N, Antão-Sousa S, Gomes V, Gusmão L,
Amorim A (2020), "Twenty years later: a comprehensive review of the X
chromosome use in forensic genetics", Front. Genet. 11:926, Table 5 (X
coancestry by sex), read 2026-11-05. Argus™ X-12 linkage groups: QIAGEN,
Investigator Argus X-12 QS Handbook, 07/2022, Table 1, read 2026-11-05.
Models with recombination and linkage disequilibrium, not implemented:
Tillmar AO, Egeland T, Lindblom B, Holmlund G, Mostad P (2011), Forensic Sci.
Int. Genet. 5(5):506-511; Kling D, Dell'Amico B, Tillmar AO (2015),
"FamLinkX", Forensic Sci. Int. Genet. 17:1-7.*
