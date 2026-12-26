# Limitations

## Not a validated forensic tool

The deck implements published estimators and is tested against them, but it has
not been through the validation any jurisdiction requires of software used in
casework. Treat it as a library for research, teaching and cross-checking, and
validate independently before it informs a real conclusion.

### Not for legal or court use

**Do not use this deck for a legal proceeding.** It is not intended for, and is
not recommended for, any calculation that informs a prosecution, a defence, a
paternity ruling, an immigration decision, a disaster-victim identification, or
any other legal or official determination. Jurisdictions require validated,
accredited software for that purpose, operated under an accredited process;
this deck is neither. If a number from here would ever reach a court, reproduce
it with validated software and let that result be the one you rely on.

### No warranty, no liability

This software is provided **as is**, without warranty of any kind, express or
implied, including but not limited to the warranties of merchantability,
fitness for a particular purpose, and non-infringement. **You use it entirely
at your own risk.**

The author accepts no responsibility and no liability for any claim, damage,
loss, or other consequence arising from this software or from any number it
produces, however that number was reached and whoever relied on it. Verifying
that a result is correct, appropriate, and lawful for your purpose is your
responsibility alone.

This restates - and does not narrow, extend, or replace - the warranty and
liability disclaimers of the
[LGPL-3.0-only](https://www.gnu.org/licenses/lgpl-3.0.html) licence this deck
is released under. Where the two differ, the licence governs.

Everything below is a specific, technical limitation. None of it narrows the
two statements above.

## Data

### The example frequency table is synthetic

`examples/lib/exampledb.j` builds a table of made-up numbers. Every figure an
example prints illustrates the arithmetic, not a real population. Use a real
table, for example from [STRidER](https://strider.online/), for anything you
intend to rely on.

### Pooling populations is not an uncertain population

`combineFrequencies` merges tables into one. When the inputs' frequencies
differ, the merged table violates Hardy-Weinberg (the Wahlund effect): it
scores homozygous loci too rare, overstating the evidence, and heterozygous
loci too common, understating it, so the error is not a conservative bound in
either direction. For "the donor was German or Austrian" use
`randomMatchProbabilityAcross`. In the test suite's example the two differ by a
third at one homozygous locus, and the gap compounds across a profile. See
[Reference frequency data](../concepts/frequency-data.md#when-the-population-is-uncertain).

### Reading a published table is a separate deck

The core reads no file format; `emp` reads EMPOP's EMP files.
[`@skiffyard/strider`](https://github.com/skiffyard/deck-strider-frequency-converter)
converts STRidER-style XML and has its own limitations, chief among them that
it has not been validated against a real STRidER export.

### No reference sequence is bundled

`lineage.align` takes the rCRS (NC_012920.1) region you sequenced as an
argument. Without it `emp.readEmp` cannot catch a difference that names the
reference base itself (`73A`), which EMPOP's EMPCheck refuses.

## Performance

### Alignment cost grows with the region, and with divergence

`align` computes a band around the diagonal and widens it (doubling) until
its score beats the best score any path leaving the band can reach, so the
result is the full-matrix optimum. For near-identical sequences (a haplotype
against its own reference) the first band of half-width 16 suffices and the
cost is roughly linear in the region length, up to `lineage.MAX_ALIGN_LENGTH`
(5000), the longest accepted. Divergent sequences widen the band towards the
full quadratic matrix, which is much slower. A band pass over
`lineage.MAX_ALIGN_CELLS` (1,250,000 cells) throws instead, which refuses
unrelated sequences past about 1100 bases and, at 5000 bases, anything
needing a band wider than 124 (roughly 10% substitutions). Sliding indels 3'
is linear.

### EMP file cost is linear in the haplotype count

`emp.readEmp`, `emp.writeEmp` and `emp.empCount` are all linear in the number
of haplotypes; `empCount` is much cheaper than `readEmp` on `jennifer`, and
all three are several times slower on `jennifer-tiny`. Most of `empCount` on
`jennifer-tiny` is the copy of the whole file as it enters the module;
counting several haplotypes against one file pays it once per call.

### Peeling slows as observed alleles accumulate

Pedigree size costs linear time: validation and peeling are iterative and
build their indexes once per call.

Cost grows steeply with the number of distinct alleles the typed members show
at a locus, so a large family at a highly polymorphic locus is slow per
locus. Lumping already limits this to the observed alleles;
`pedigree.MAX_PEDIGREE_ALLELES` (20) makes a locus with more throw. The
expensive case is untyped founders with many typed children. A typed parent
contributes one genotype instead of `G`, so families with typed parents are
cheap, and a missing-person `pedigreeLR` over a full STR panel is fast.
Peeling memory does not grow with pedigree size.

### Building a database or profile one entry at a time is quadratic

The copy-returning builders copy the whole container before writing, so a loop
of `withLocus` over `n` loci costs `1 + 2 + ... + n` entry copies. At the size
of a real STR panel (15 to 45 loci) the cost is small; it matters only for
synthetic tables of hundreds of loci.

`profile(id, genotypes)` builds in one pass; prefer it to folding
`withGenotype` over a list. `FrequencyDb` has no bulk builder: constructing the
structs directly would skip the validation that rejects a misread table, which
is not worth the saving at this size.

### Iterating a list of large values copies each element

`for (def d in $dbs)` binds a copy of each element, and copying a `FrequencyDb`
copies its locus map; inside a loop over loci that is quadratic. Indexing the
list reads the element in place. The same holds for rotating buffers by
assignment and for `lists.push` / `lists.pop`, which return new lists. The
deck's own code indexes instead (`combineFrequencies`, `align`'s two score
rows, the pedigree graph walks).

### Building a large pedigree is quadratic

`withFounder` and `withChild` return copies, so an `n`-member pedigree copies
the member map `n` times, which becomes slow at thousands of members.
`pedigree.pedigreeOf(name, people)` builds in one pass with the same checks;
prefer it for large pedigrees.

### The mixture LR enumerates genotypes

`mixture.j` sums over every genotype combination of the unknowns: about
`(k(k+1)/2)^u / u!` terms for `k` allele classes, so cost grows steeply with
both the alleles at a locus and the number of unknowns. `locusLR` evaluates
both hypotheses and pays for the unknowns of each.
`MAX_UNKNOWNS` (3) and `MAX_LOCUS_ALLELES` (10) make larger loci throw;
`MAX_COMBINATIONS` (250000) caps a whole-mixture call, checked up front.
Score larger mixtures in groups of loci (`restrictMixture`) and multiply the
results.

### The permutation HWE test is linear in sample size times permutations

`hwePermutationTest` costs time per person per permutation, so
`DEFAULT_PERMUTATIONS` (10000) on a large sample is slow. Lower the count for
screening and raise it for the loci near the threshold. The LD tests cost time
per pair, person and permutation: `ldPermutationTests` over a full STR panel
of a large sample is impractical at the default count, so screen with a few
permutations. Memory is
linear in sample size whatever the number of alleles or genotype classes:
count tables up to 65536 cells (256 alleles, or 256 x 256 genotype classes)
are indexed directly, larger ones hashed into at least `2n` slots.

### The posterior bound is Monte Carlo

`reporting.log10RmpQuantiles` draws two or three gamma deviates per locus per
draw, so its cost is linear in draws times loci. Its answer carries Monte
Carlo error, about `sqrt(q (1 - q) / draws)` on the probability scale; fix the
seed to reproduce it.

### Mutation matrices are rebuilt per locus and call

Every `mutation.paternityIndexAt` / `duoPaternityIndexAt` builds its
matrices over the locus's whole allele table: `O(n²)` per model interpreted,
plus an `O(n³)` `linalg.solve` with PM. Nothing is cached across calls, so
a batch of alleged fathers rebuilds every matrix.
`mutation.MAX_MATRIX_ALLELES` (1000) caps the detectable alleles, and
`mutation.MAX_STATIONARY_ALLELES` (200) those under PM.

### Database search cost

`search.search` and `search.familialSearch` are both linear in the database
size on `jennifer`. `familialSearch` memoises `kinship.kinshipLRAt` per locus
and candidate genotype, passing a one-locus table, which is much faster than
calling `kinship.kinshipLR` per candidate. On `jennifer-tiny` both are
slower, and the cost grows faster than linearly: every allocation pays for
garbage collection over the live database. Both functions rank with
`lists.sort` on plain keys rather than `lists.sortBy`: unless the callback is
the bare name of a top-level function that copies nothing itself, a function
that passes one anywhere in its call tree deep-copies every compound parameter bound from a top-level
variable, which would copy the whole database per call.

## Reporting

A number from this deck depends on assumptions it cannot state for you. Report
with it:

- the reference population and the table's source
- θ
- the loci used, especially if a profile was narrowed
- the alternative hypothesis (unrelated, a brother, an unknown man)
- for a mixture LR, both hypotheses' contributors, the drop-out and drop-in
  probabilities
- for a probability of paternity, the prior
- for a lineage marker, the database and its size
- for a sampling-uncertainty bound, the method (size-bias or posterior), the
  prior, the quantile, the number of draws and the seed
- for a verbal equivalent, the scale and its band edges (`VerbalEquivalent`
  holds them)
