# Damage-aware deduplication

This page covers the first of two sources of false unique clusters in ancient
DNA deduplication: post-mortem deamination. PCR copying errors are covered in
[[PCR-Error-Correction]]. Both are handled by `fqdup derep`; see [[Home]] for
how they fit together.

In the standard pipeline, `derep` receives **fastp-merged reads** that have
already been deduplicated by `derep_pairs` against their `fqdup extend`-assembled
counterparts. The input sequences are therefore the original collapsed R1+R2
molecules, the sequences on which the damage signal is present and should
be modelled.

---

## Background

Ancient DNA carries characteristic substitution patterns at the ends of
sequenced fragments. Cytosine residues in single-stranded overhangs deaminate
to uracil over time, producing C→T substitutions at the 5′ terminus. The same
process on the complementary strand appears as G→A at the 3′ terminus. Both
signals decay exponentially from the ends toward the read interior.

When two reads come from the same original molecule but one carries a deaminated
C→T at position 1, exact-match deduplication treats them as different fragments.
The unique molecule count is inflated by however many molecules were sequenced
both with and without terminal damage, which in a heavily-amplified library
can be substantial.

---

## The model

`fqdup` uses the same exponential decay model as DART (Fernandez-Guerra et al.
2025) and mapDamage2 (Jónsson et al. 2013). The expected C→T frequency at
position `pos` from the 5′ end is:

```
P_CT(pos) = d_max_5 × exp(-lambda_5 × pos) + bg
```

and analogously for G→A from the 3′ end with `d_max_3` and `lambda_3`.
The parameters `d_max` (terminal rate), `lambda` (decay rate, typically 0.2–0.5),
and `bg` (background from the library's base composition) are either estimated
automatically or supplied manually.

Only the damage excess, `d_max × exp(-lambda × pos)`, drives masking. The
background `bg` is the same for both copies of a duplicate pair and does not
cause sequence differences between them.

---

## Automatic estimation (`--damage-auto`)

Pass 0 scans all reads before deduplication begins. For each read, `fqdup`
tallies the T/(T+C) frequency at each of the first 15 positions from the 5′ end,
and A/(A+G) from the 3′ end. The background rate is taken from the middle third
of the read (positions 30 to L−30), avoiding terminal damage and adapter
composition bias, consistent with DART's approach.

After scanning, a coverage-weighted ordinary least-squares fit in log-space
(positions 1–9; position 0 is excluded because it can carry first-cycle or
ligation artifacts) gives the exponential parameters. Lambda is clamped to
[0.05, 0.5]. The excess T/(T+C) at each position is divided by `(1 − bg)` —
the C fraction of the T+C pool — to convert from raw frequency excess into
estimated P(C→T) deamination rate, matching DART's convention and making
`d_max` directly comparable to metaDMG output. The estimated parameters are
logged:

```
Pass 0: damage estimation, 5582073 reads processed (5582073 total)
  5'-end: d_max=0.193 lambda=0.246 bg=0.487
  3'-end: d_max=0.040 lambda=0.069 bg=0.509
```

If both `d_max_5` and `d_max_3` are below 0.02, damage is treated as
negligible and no masking is applied — standard exact hashing is used.

### Multi-channel validation and damage_artifact

Pass 0 does not only fit an exponential curve. It also checks whether the
terminal C→T signal is consistent with genuine ancient-DNA damage or is
more likely a composition artifact. This is done by
[libdart-damage](https://github.com/genomewalker/libdart-damage)'s
`JointDamageModel`, which fits Channel A (nucleotide frequencies), its
5′ control channel, and Channel B (stop-codon conversion) jointly.

When `damage_artifact = true` — meaning Channel A shows a terminal
enrichment that the stop-codon signal explicitly contradicts — **no masking
is applied**, even if Channel A alone would have crossed the threshold.
In this case the terminal T excess is more plausibly explained by composition
than by genuine deamination, and masking on its basis would produce incorrect
results. The damage report will print `[ARTIFACT]` in this situation.

### Combined d_max and d_max_source

After estimating separate d_max values for the 5′ and 3′ ends, libdart-damage
combines them into `d_max_combined` using an asymmetry-aware strategy rather
than unconditional averaging. The chosen strategy is recorded as `d_max_source`:

| `d_max_source` | Meaning |
|----------------|---------|
| `average` | Both ends valid; low asymmetry; simple mean |
| `5prime_only` / `3prime_only` | One end clearly more reliable; other end absent or biased |
| `channel_b_structural` | 5′ structural estimate from stop-codon decay (Channel B) |
| `channel_b3_structural` | 3′ structural estimate from stop-codon decay (Channel B₃′) |
| `min_asymmetry` / `max_ss_asymmetry` | SS library with strongly asymmetric ends |
| `none` | No reliable estimate; d_max_combined = 0 |

This is especially relevant for SS libraries, where one end can be informative
while the other is absent or driven by a structurally different process.

### GC-stratified estimation

In addition to the global `d_max`, libdart-damage bins reads by interior GC
content and estimates damage separately within each bin. This exposes
compositional heterogeneity in mixed environmental samples (e.g. a mixture
of ancient and modern DNA). The reported fields include:

- `mixture_pi_ancient`: fraction of C-sites in high-damage components
- `mixture_d_ancient`: expected damage rate among ancient reads only
- `mixture_d_population`: population-average damage across all C-sites

These fields are informational and do not affect the masking thresholds used
by `fqdup derep` or `fqdup extend`, which continue to use `d_max_combined`.

---

## Masking

After fitting, `fqdup` records which positions actually exceeded the
`--mask-threshold` (default 0.05) in the observed frequencies, not just which
positions the fitted curve predicts. This empirical approach avoids over-masking
when OLS overestimates damage at lightly-affected positions. In practice, 1–3
terminal positions per end are masked.

At hash time, each masked position is replaced with a neutral byte (`\x01` at
C or T in the 5′ zone, `\x02` at G or A in the 3′ zone). Two reads from the
same molecule that differ only within the masked zone then produce identical
hashed sequences and collapse into the same cluster.

The mask uses the same position indices from both ends; position `i` from the
5′ end and position `i` from the 3′ end share the same mask flag. This symmetry
is required to preserve the canonical hash invariant:

```
canonical_hash(seq) == canonical_hash(revcomp(seq))
```

Without it, a forward-strand read and its reverse complement would hash
differently after masking, paradoxically increasing unique cluster counts
instead of reducing them.

The masked positions and expected mismatch count are reported after Pass 0:

```
--- Damage-Aware Deduplication ---
  5'-end d_max:  0.192754
  3'-end d_max:  0.040259
  5'-end lambda: 0.246287
  Mask threshold:0.050000
  Masked positions: 1 (1 bp each end)
  Expected mismatches (L=91): 1.44, 99th-pct tolerance: 5
```

---

## Manual parameters

If damage parameters are already known from a previous mapDamage2 or DART run,
skip Pass 0 and supply them directly:

```bash
fqdup derep \
  -i merged.deduped.fq.gz -o merged.final.fq.gz \
  --damage-dmax5 0.35 --damage-lambda5 0.40 \
  --damage-dmax3 0.20 --damage-lambda3 0.30 \
  --mask-threshold 0.05
```

Use `--damage-dmax` to set the same value for both ends (e.g. non-UDG libraries
with symmetric damage).

---

## Effect on cluster counts

Benchmarked on sample `a88af16f35`, 25.8 M fastp-merged read pairs, 91 bp
mean length, `d_max_5 ≈ 0.193`, `lambda_5 ≈ 0.25`:

| Step | Unique clusters | Change |
|------|----------------|--------|
| `derep_pairs` output (merged reads in) | 5,582,073 | - |
| `derep` standard (exact hash) | 3,531,821 | - |
| `derep --damage-auto` | 3,511,607 | −20,214 (−0.6%) |
| `derep --damage-auto --error-correct` | 3,510,151 | −21,670 (−0.6%) |

Damage-aware mode merged 20,214 clusters split by terminal deamination. Error
correction (with damage substitution protection) absorbed a further 1,456
PCR-error clusters; only A↔T and C↔G mismatches are eligible — C↔T and G↔A
are protected as potential damage signal.

---

## Library-type detection (DS vs SS vs UNKNOWN)

Ancient DNA libraries prepared with different protocols show distinct damage
patterns:

| Library type | Dominant channels | Typical observed pattern |
|---|---|---|
| Double-stranded (DS) | ct5 + ga3 | Symmetric 5′ C→T and 3′ G→A, both smooth decay |
| DS + end-repair artifact | ct5 + ga3 + ga0 | DS pattern plus isolated 3′ pos-0 G→A spike |
| SS complement-orientation | ga0-dominated | Strong 3′ pos-0 G→A spike; flat 5′ |
| SS original-orientation | ct5 + ct3 | C→T at both 5′ and 3′ ends; no G→A |
| SS mixed orientations | ct5 + ga0 | 5′ C→T decay plus 3′ pos-0 spike; weak residual ga3 |
| UNKNOWN | none | No channel beats the null model |

`fqdup extend` and `fqdup derep` both auto-detect library type through a
7-model BIC competition powered by
[libdart-damage](https://github.com/genomewalker/libdart-damage). The
models jointly evaluate four channels — 5′ C→T (ct5), 3′ G→A smooth decay
(ga3), 3′ G→A position-0 spike (ga0), and 3′ C→T for SS-original reads (ct3).
The winning model determines how the damage profile is fit and which masking
strategy is applied.

**UNKNOWN** is the correct output when no model beats the null (no-damage
baseline). It is returned for genuinely low-damage or modern libraries where
the library type cannot be inferred from sequence alone. It is not an error;
downstream deduplication proceeds with no damage masking.

The detected library type is printed in the log:

```
Library type: DS (d_max_5=0.193, d_max_3=0.040)
Library type: SS (complement-only; d_max_3=0.221, spike at pos 0)
Library type: UNKNOWN (no damage signal above null model)
```

Override with `--library-type ds|ss` if the auto-detection is incorrect (e.g.
mixed libraries or very low-coverage samples where the BIC test is
underpowered). The library type only affects which channels are used for the
damage model fit and masking; the downstream deduplication steps are identical.

---

## Damage estimation in `fqdup extend`

`fqdup extend` runs the same Pass 0 damage estimation before building its k-mer
graph. The estimated mask lengths determine which terminal positions are excluded
from k-mer indexing; damaged terminal k-mers would create spurious branches in
the de Bruijn graph because some reads carry C→T and others do not. Excluding
them from graph construction lets the walk traverse damaged positions via k-mers
contributed by overlapping longer reads, which carry the same terminal sequence
without damage.

The `--damage-sample` parameter (default 500,000 reads) controls the estimation
sample size for `fqdup extend`. For most libraries, 500k reads gives stable
estimates; for very low-complexity inputs the full file can be used with
`--damage-sample 0`.

---

## Choosing `--mask-threshold`

The default of 0.05 catches the bulk of deamination events without masking
so far into the read interior that unrelated molecules start colliding. For
heavily damaged libraries (cave sediments, permafrost), raising the threshold
to 0.08–0.10 reduces over-masking. Cross-check the logged masked position count
against a damage plot from DART or mapDamage2 to confirm the threshold
captures the actual damage zone.
