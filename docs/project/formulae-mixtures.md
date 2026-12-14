# Mixtures

## Mixtures: inclusion and exclusion

```
PI  = (min(1, Σ over observed alleles at the locus of p))²
PE  = 1 - PI
CPI = Π over loci of PI
CPE = 1 - CPI
```

No `θ`: PI counts who cannot be excluded.

## Mixtures: semi-continuous likelihood ratio

At one locus, `E` the observed alleles, `K` the known contributors with
drop-out `d_k`, `u` unknowns with drop-out `d_u` and genotypes `G`:

```
P(E | H) = Σ over G of P(E | K, G) · P(G | typed)

P(E | K, G) = Π over alleles a carried by someone of
                  (1 - D_a)   if a ∈ E
                  D_a         if a ∉ E
            · Π over a ∈ E carried by nobody of c · p_a      (drop-in)
            · (1 - c)   if no allele dropped in

D_a = Π over contributors i of d_i^(copies of a in i)        homozygote: d²

LR = Π over loci of P(E | Hp) / P(E | Hd)
```

`P(G | typed)` draws the unknowns' alleles one at a time by the
Balding-Nichols sampling formula, after the `n` alleles of the typed profiles
(every known contributor of either hypothesis) and earlier draws:

```
P(next = a) = (n_a θ + (1-θ) p_a) / (1 + (n-1) θ)
```

with a factor 2 per heterozygous unknown. The product depends only on how
many copies `c_a` of each class the 2u draws take, so it is computed as

```
Π over a of Π_{j<c_a} ((n_a + j) θ + (1-θ) p_a)  /  Π_{m<2u} (1 + (n + m - 1) θ)
```

At `θ = 0` this is `Π P(G_i)` under Hardy-Weinberg. Alleles in neither `E` nor a typed profile
form one class of frequency `1 - Σ p` (exact: none of them is observed).
Unknowns share `d_u`, so combinations are enumerated as multisets weighted
by their number of orderings.

Identity the tests check: one known `S`, `d = 0`, `c = 0`, against one
unknown gives `1 / genotypeFrequency(S, θ)` (NRC II 4.2).

*Curran, Gill & Bill (2005), "Interpretation of repeat measurement DNA
evidence allowing for multiple contributors and population substructure",
Forensic Sci. Int. 148; Gill et al. (2007), "LoComatioN", Forensic Sci. Int.; Haned, Slooten & Gill (2012), "Exploratory data analysis for the
interpretation of low template DNA mixtures", Forensic Sci. Int. Genet. 6;
Gill & Haned (2013), "A new methodological framework to interpret complex DNA
profiles using likelihood ratios", Forensic Sci. Int. Genet. 7; Curran et al.
(1999), "Interpreting DNA mixtures in structured populations", J. Forensic
Sci. 44; Balding & Nichols (1994).*
