# Lineage markers

```
point estimate   k / N
```

The reported estimate is the Clopper-Pearson exact-binomial one-sided upper
bound: the largest `p` for which at most `k` successes in `N` trials still has
probability at least `1 - c`; equivalently the `c` quantile of
`Beta(k+1, N-k)`. Computed as the upper end of the two-sided Clopper-Pearson
interval at level `2c - 1`:

```jennifer
stats.proportionCi("clopper-pearson", $k, $n, 2.0 * $c - 1.0).upper;
```

`1 - α^(1/N)` at `k = 0` (the "rule of three" at 95%), with `α = 1 - c`;
exactly 1 at `k = N`.

```
lineage LR = 1 / bound
```

*Clopper & Pearson (1934).*

## Alignment

Global Needleman-Wunsch with match `+1`, mismatch `-1`, gap `-2`. Ties in the
traceback prefer the diagonal, then a deletion, then an insertion, so an
equal-scoring run is reported as substitutions. The matrix is filled in a band
`|i - j| <= w`, `w` doubling from 16, and a band is accepted only when its
score `S` beats the best any path leaving it can reach (Fickett 1984; Ukkonen
1985). Such a path visits diagonal `±(w + 1)` and ends on `m - n`, so it has at
least `g = 2(w + 1) - |m - n|` gaps and at most `(m + n - g) / 2` diagonal
moves:

```
accept when  S > floor((m + n - g) / 2) * match + g * gap
```

A tie widens too, so the result equals the full-matrix traceback. Each
maximal gap run is then slid right as a block while the base after it equals
the base opposite its first column, which moves an indel to the 3' end of a
homopolymer or tandem-repeat run (`GACACT` -> `GACACACT` is `5.1A 5.2C`).

*Needleman & Wunsch (1970); Fickett (1984), Nucleic Acids Res. 12:175-179;
Ukkonen (1985), Inform. Control 64:100-118. EMPOP's phylogenetic alignment
rules are not applied; see [Limitations](limitations.md).*
