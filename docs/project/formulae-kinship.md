# Kinship and paternity

## Kinship: joint genotype probability

For a non-inbred pair with IBD coefficients `(k0, k1, k2)` (values in
[Kinship](../casework/kinship.md#ibd-coefficients)):

```
P(Ga, Gb) = k0 · P(Ga) P(Gb)
          + k1 · T1(Ga, Gb)
          + k2 · [Ga == Gb] · P(Ga)
```

`P(G)` is the Hardy-Weinberg genotype frequency (`θ = 0`). The IBD-1 term
conditions on one of B's alleles being a copy of one of A's:

```
T1(Ga, Gb) = P(Ga) · Σ over i in {Ga.a, Ga.b} of ½ · Q(Gb, i)

Q(G, i) = P(genotype G | one allele fixed at i, the other drawn from the population)
        = pb            if G is (b, b) and i == b
        = pb2           if G is (b1, b2) and i == b1
        = pb1           if G is (b1, b2) and i == b2
        = 0             otherwise
```

`T1` is symmetric, and `Σ over all Gb of P(Ga, Gb) = P(Ga)`; the test overlay
asserts both.

```
kinship LR = P(Ga, Gb | rel) / P(Ga, Gb | alt)
```

Closed forms the tests check:

```
parent/child, aa × ab        1 / (2 pa)
full sibs, both aa           (1 + 1/p)² / 4
full sibs, both ab           1/4 + (1 + pa + pb) / (8 pa pb)
identical, genotype g        1 / P(g)
```

*Standard IBD decomposition; Thompson, "Statistical Inference from Genetic
Data on Pedigrees"; Evett & Weir, "Interpreting DNA Evidence".*

## Paternity: the trio index

With `T(G, x)` the Mendelian transmission probability (the count of `x` in `G`,
over 2) and `C = (c1, c2)` the child's genotype:

```
P(C | mother M, father F) = T(M,c1)·F(c2) + T(M,c2)·F(c1)     if c1 ≠ c2
                          = T(M,c1)·F(c1)                      if c1 = c2

X = P(C | M, alleged father)     with F(x) = mutation-aware transmission
Y = P(C | M, random man)         with F(x) = p(x)

PI  = X / Y
CPI = Π over loci of PI
```

`Y = 0` is a maternal exclusion and throws.

## Probability of paternity

```
W = CPI / (CPI + 1)                                 prior 0.5
W = CPI·π / (CPI·π + (1 - π))                       prior π in (0, 1)
```

## Kinship and paternity with theta

The `...Theta` functions of `kinship.j` and the duo index. Every allele not
identical by descent is drawn from one sub-population in sequence by the
sampling formula:

```
D(x | S) = (m θ + (1-θ) px) / (1 + (n-1) θ)       n = |S|, m = copies of x in S
Pθ(x1, ..., xr) = Π over i of D(xi | x1, ..., x(i-1))
```

`D(x | ∅) = px`. For genotypes `Ga = (a1, a2)`, `Gb = (b1, b2)` and `o(G)` = 2
for a heterozygote, 1 for a homozygote:

```
P(Ga, Gb) = k0 · o(Ga) o(Gb) Pθ(a1, a2, b1, b2)
          + k1 · o(Ga) Pθ(a1, a2) · Σ over i in {a1, a2} of ½ · Qθ(Gb, i)
          + k2 · [Ga == Gb] · o(Ga) Pθ(a1, a2)

Qθ(G, i) = Q(G, i) with the free allele x scored D(x | a1, a2), not px
```

IBD 1 draws three alleles: B's IBD allele is a copy, not a draw. The terms
are exchangeable, so `P(Ga, Gb)` is symmetric; at `θ = 0` each reduces to
the product-rule term above. Closed forms the tests check, with
`u = θ + (1-θ) pa`, `v = θ + (1-θ) pb`:

```
parent/child, aa × aa        (1 + 2θ) / (3θ + (1-θ) pa)
parent/child, ab × ab        (1 + 2θ)(u + v) / (4 u v)
parent/child, ab × ac        (1 + 2θ) / (4 u)
identical, genotype g        1 / (NRC II 4.2 frequency of g)
full sibs                    1/4 + 1/2 · LR(parent/child) + 1/4 · LR(identical)
```

Trio, mother `M = (m1, m2)`, alleged father `(f1, f2)`: `X` as in the theta-0
index; `Y` with

```
F(x) = D(x | m1, m2, f1, f2) = (m θ + (1-θ) px) / (1 + 3θ)
```

Mother, child and alleged father all `aa`: `PI = (1 + 3θ) / (4θ + (1-θ) pa)`.
Mutation acts only on `X` and theta only on `Y`, so the two combine without
interaction; the random man does not mutate.

Duo, child `C = (c1, c2)`, alleged father `f = (f1, f2)`, `F` the
mutation-aware transmission:

```
X = F(c1) D(c2 | f) + F(c2) D(c1 | f)              c1 ≠ c2
  = F(c1) D(c1 | f)                                c1 = c2
Y = o(C) · D(c1 | f) · D(c2 | f, c1)
```

With no mutation the duo index equals the parent/child kinship LR at the same
`θ`.

*Balding & Nichols (1994) for the sampling formula; Balding & Nichols (1995)
for paternity; Fung & Hu, "Statistical DNA Forensics" (2008), ch. 4
(parentage) and ch. 5 (kinship), and Buckleton, Bright & Taylor, "Forensic
DNA Evidence Interpretation", 2nd ed. (2016), ch. 4 (relatedness) and ch. 11
(parentage), for the kinship and paternity forms with θ.*

## Pedigree likelihood

At one locus, over all genotype assignments `g` to the pedigree's members:

```
L = Σ over g of  Π over founders i of P(gi)
               · Π over non-founders i of P(gi | g_father(i), g_mother(i))
               · Π over i of pen(i, gi)

P(gc | gf, gm) = T(gf, x)·T(gm, y) + T(gf, y)·T(gm, x)   for gc = (x, y), x ≠ y
               = T(gf, x)·T(gm, x)                        for gc = (x, x)

pen(i, g) = 1                    if i is untyped
          = [g == observed(i)]   otherwise
```

Evaluated by Elston-Stewart peeling in its message-passing form. The
individual/family graph of a simple pedigree is a tree; each edge carries a
vector over the joining person's genotypes:

```
m(i → F)(g) = pen(i, g) · prior(i, g) · Π over F' ≠ F incident to i of m(F' → i)(g)

m(F → i)(g), i a child of F, parents f and m:
  = Σ over gf, gm of  m(f → F)(gf) · m(m → F)(gm) · P(g | gf, gm)
                    · Π over siblings s of [ Σ over gs of P(gs | gf, gm) · m(s → F)(gs) ]

m(F → i)(g), i a parent of F with spouse s:
  = Σ over gs of  m(s → F)(gs)
                · Π over children c of [ Σ over gc of P(gc | g, gs) · m(c → F)(gc) ]

L = Σ over g of pen(r, g) · prior(r, g) · Π over F incident to r of m(F → r)(g)
```

`prior(i, g)` is the Hardy-Weinberg genotype frequency for a founder and 1
otherwise. Any member may be the root `r`; a pedigree in several components is
peeled once per component and the results multiplied.

Alleles no typed member shows are pooled into one class with their combined
frequency; untyped members' alleles are exchangeable, so this is exact. If the
observed alleles' floored frequencies sum to 1 (within `1e-9`, for float
rounding) there is no lumped class. If they sum past that (a small `N` with every allele observed) the locus
throws: kept as they are, an untyped founder's prior would sum to more than 1
and the ratio would depend on how many untyped people each hypothesis names;
rescaled to 1, a floored allele would fall below its `5/(2N)` floor and the
module would stop agreeing with `kinship.j`. Leave the locus out with
`restrict`, or use a larger table.

The implementation computes each message once, bottom-up over a depth-first
order of the graph from `r`, without recursion.

*Elston & Stewart (1971); the message-passing form is equivalent to the
classical anterior/posterior recursion.*

## Silent alleles

A single-peak genotype `a` is `{a/a, a/s}`; a two-peak genotype is itself.
Each likelihood sums over the true genotypes behind the typed ones:

```
P(typed) = Σ over true genotypes G consistent with the typed ones of P(G)
```

with the trio and duo weighting each parental pair by its joint probability
(product rule, or the sampling formula with `θ`), and the pairwise kinship
summing `P(Ga, Gb)` of the kinship section over the true pairs. Closed forms
the tests check (`θ = 0`, `πx = (1-q) px`):

```
duo, child a, alleged father b                 PI = q / ((πa + 2q)(πb + 2q))
trio, mother a/c, child a, alleged father b    PI = q / ((πb + 2q)(πa + q))
Σ over phenotypes B (and B = s/s) of P(A = a, B) = πa² + 2 πa q
```

At `q = 0` every function equals its `kinship.j` original.

*Familias' treatment: a silent allele is the last allele of the frequency
vector, matching a single typed peak with one copy (C++ `pers::execute`, R
`FamiliasLocus`).*
