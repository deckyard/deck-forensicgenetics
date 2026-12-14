<!-- SPDX-License-Identifier: LGPL-3.0-only -->
<!-- SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev> -->

# Modules

| Module | Import | Covers |
| --- | --- | --- |
| `forensicgenetics.j` | `@deckyard/forensicgenetics/` | profiles, `FrequencyDb`, match probability, mixtures |
| `kinship.j` | `@deckyard/forensicgenetics/kinship.j` | relationship LRs, paternity |
| `pedigree.j` | `@deckyard/forensicgenetics/pedigree.j` | whole-pedigree likelihoods |
| `lineage.j` | `@deckyard/forensicgenetics/lineage.j` | mtDNA and Y-STR |
| `emp.j` | `@deckyard/forensicgenetics/emp.j` | EMPOP's EMP files of mtDNA haplotypes |
| `mixture.j` | `@deckyard/forensicgenetics/mixture.j` | mixture LR with drop-out and drop-in |
| `popstats.j` | `@deckyard/forensicgenetics/popstats.j` | forensic-efficiency table, HWE tests, F-statistics, LD tests |
| `panels.j` | `@deckyard/forensicgenetics/panels.j` | kit locus panels, locus-name normalisation |
| `search.j` | `@deckyard/forensicgenetics/search.j` | direct and familial database search |
| `xstr.j` | `@deckyard/forensicgenetics/xstr.j` | X-STR match probability, kinship, daughter paternity |
| `reporting.j` | `@deckyard/forensicgenetics/reporting.j` | sampling uncertainty of an RMP, verbal scale for an LR |
| `mutation.j` | `@deckyard/forensicgenetics/mutation.j` | Familias mutation models, silent alleles, AABB rates |

Every module except `lineage` and `emp` imports the core (`search`, `xstr` and
`mutation` also `kinship`); `lineage` imports nothing from the
deck, `emp` only `lineage`. The core reads no published frequency format: a reader deck such as
[`@skiffyard/strider`](https://github.com/skiffyard/deck-strider-frequency-converter)
(STRidER XML) converts one into a `FrequencyDb`.

```jennifer
import "@deckyard/forensicgenetics/" as forensicgenetics;

def db as forensicgenetics.FrequencyDb init forensicgenetics.withLocus(
    forensicgenetics.db("example"), "D3S1358", 1034,
    {"15": 0.2456, "16": 0.2314, "17": 0.2007, "18": 0.3223});
def suspect as forensicgenetics.Profile init forensicgenetics.profile("S1", [
    forensicgenetics.genotype("D3S1358", "15", "16")
]);
def lr as float init forensicgenetics.matchLikelihoodRatio($db, $suspect,
    forensicgenetics.THETA_GENERAL);
```

Every module throws `Error` with its own `kind`: `"forensicgenetics"`,
`"kinship"`, `"pedigree"`, `"lineage"`, `"emp"`, `"mixture"`, `"popstats"`, `"panels"`,
`"search"`, `"xstr"`, `"reporting"` or `"mutation"`. A reached size cap
(`MAX_COMBINATIONS`, `MAX_PEDIGREE_ALLELES`, `MAX_ALIGN_CELLS`, ...) is the
generic `Error{kind: "limit"}` instead, as in every library.

Start with [Installing the deck](../getting-started/installation.md) and the
[Quick start](../getting-started/quick-start.md). Every formula and its source is
in [Formulae and sources](../project/formulae.md); every export is in the
[Cheatsheet](cheatsheet.md). Read [Limitations](../project/limitations.md)
before relying on a number.
