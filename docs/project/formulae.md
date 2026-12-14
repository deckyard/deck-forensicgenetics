# Formulae and sources

Notation: `pa`, `pb` are allele frequencies after the floor; `θ` is the
co-ancestry coefficient; `N` is a sample or database size.

## Primary sources

- **NRC II**: National Research Council, *The Evaluation of Forensic DNA
  Evidence*, National Academies Press, 1996. Recommendations 4.1 and 4.2
  (Equations 4.10 are Balding & Nichols 1994); theta 0.01, or 0.03 for
  isolated populations (ch. 4); rare alleles rebinned to a count of at least
  five (ch. 4, 5), which the deck applies as the 5/(2N) floor.
- **STRidER**: the ENFSI STR reference database, <https://strider.online/>,
  and its [formulae page](https://strider.online/formulae), the intended
  validation target for these estimators.
- **EMPOP**: <https://empop.online/>, mtDNA haplotypes and alignment
  conventions.
- **YHRD**: <https://yhrd.org/>, Y-STR haplotypes.
- **LRmix**: Haned et al. (2012); Gill & Haned (2013); Curran, Gill & Bill
  (2005); Gill et al. (2007).
- Balding & Nichols (1994, 1995); Fung & Hu, *Statistical DNA Forensics*
  (2008); Buckleton, Bright & Taylor, *Forensic DNA Evidence Interpretation*,
  2nd ed. (2016); Clopper & Pearson (1934); Elston & Stewart (1971);
  Needleman & Wunsch (1970); Evett & Weir, *Interpreting DNA Evidence* (1998);
  Thompson, *Statistical Inference from Genetic Data on Pedigrees* (2000).
- Population statistics: Botstein, White, Skolnick & Davis (1980), *Am. J.
  Hum. Genet.* 32:314-331; Brenner & Morris (1990), *Proceedings for the
  International Symposium on Human Identification 1989*, Promega, 21-53; Fisher (1951),
  *Heredity*; Guo & Thompson (1992), *Biometrics*; Haldane (1954), *J.
  Genet.*; Jamieson & Taylor (1997), *Anim. Genet.*; Jones (1972), *J.
  Forensic Sci. Soc.*; Levene (1949), *Ann. Math. Stat.*; Nei (1973), *PNAS*; Nei
  (1978), *Genetics*; Park & Miller (1988), *Commun. ACM* 31:1192-1201;
  Park, Miller & Stockmeyer (1993), *Commun. ACM* 36(7):108-110; Phipson & Smyth
  (2010), *Stat. Appl. Genet. Mol. Biol.*; Wigginton, Cutler & Abecasis
  (2005), *Am. J. Hum. Genet.*
- Population structure and linkage: Weir & Cockerham (1984), *Evolution*
  38(6):1358-1370; Zaykin, Zhivotovsky & Weir (1995), *Genetica*
  96(1-2):169-178; Raymond & Rousset (1995), *J. Hered.* 86(3):248-249; the
  Genepop documentation (Rousset, R package `genepop` 1.2.17, CRAN) for the
  worked F-statistics example and the genotypic-disequilibrium test.
- Reporting: Forensic Science Regulator FSR-GUI-0012 (2026), sections 11.3
  and 11.4; Curran, Buckleton, Triggs & Weir (2002), *Sci. Justice*
  42(1):29-37; Curran & Buckleton (2011), *Forensic Sci. Int. Genet.*
  5(5):512-516; Cowell (2015), arXiv:1509.08361; Marsaglia & Tsang (2000),
  *ACM Trans. Math. Softw.* 26(3):363-372; Marsaglia & Bray (1964), *SIAM
  Rev.* 6(3):260-264; ENFSI Guideline for Evaluative Reporting in Forensic
  Science, approved version 3.0 (2015).
- Mutation models and silent alleles: Egeland, Kling & Mostad, *Relationship
  Inference with Familias and R*, Academic Press (2016), ISBN
  978-0-12-802402-7; the Familias R package 2.6.4 (CRAN) and pedmut 0.9.1
  (CRAN); Simonsson & Mostad (2016), "Stationary mutation models", *Forensic
  Sci. Int. Genet.* 23:217-225, doi:10.1016/j.fsigen.2016.04.005; NIST
  STRBase, "Mutations Observed at STR Loci" (AABB 2003 annual report data).

## The formulae by topic

| Page | Formulae |
|---|---|
| [Match probability](formulae-match.md) | allele and genotype frequencies, the random match probability, pooled tables, sampling uncertainty, verbal equivalents |
| [Mixtures](formulae-mixtures.md) | inclusion and exclusion, the semi-continuous likelihood ratio |
| [Kinship and paternity](formulae-kinship.md) | joint genotype probability, the trio index, probability of paternity, theta, pedigree likelihood, silent alleles |
| [Mutation models](formulae-mutation.md) | the stepwise model, Familias models, published mutation counts |
| [Lineage markers](formulae-lineage.md) | lineage markers and alignment |
| [Population statistics](formulae-population.md) | population statistics, kit panels, database search |
| [X-chromosomal STRs](formulae-xstr.md) | X-STR genotypes and kinship |
