# fqdup damage

## Purpose

`fqdup damage` profiles ancient DNA deamination damage and computes the
per-position mask that would be applied by `fqdup extend` and `fqdup derep
--damage-auto`. It is a standalone diagnostic command: run it before the
full pipeline to inspect the damage profile, verify that library-type
auto-detection is correct, and decide whether `--damage-auto` is warranted.

---

## Usage

```bash
fqdup damage -i FILE [options]
```

### Options

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Input FASTQ (.gz or plain) | required |
| `-p N` | Worker threads | all cores |
| `--library-type auto\|ds\|ss` | Override library-type auto-detection | auto |
| `--mask-threshold FLOAT` | Mask positions where excess P(deam) > T | 0.05 |
| `--tsv FILE` | Write per-position frequency table as TSV | - |

---

## Algorithm

`fqdup damage` is a fully multi-threaded single-pass profiler. The producer
streams the FASTQ into batches of 8,192 sequences; N worker threads each
own their own `SampleDamageProfile` (no locking). After all reads are
processed, the per-thread profiles are merged and finalized in a single call.

The profiling and finalization logic is provided by DART's
[libdart-damage](https://github.com/genomewalker/libdart-damage). It
measures six biological channels:

| Channel | Signal | Role |
|---------|--------|------|
| A | C→T rate per position (T/(T+C) at 5′, A/(A+G) at 3′) | Primary deamination channel |
| B | Stop codon conversion (CAA/CAG/CGA → TAA/TAG/TGA) at 5′ | Composition-independent C→T validator |
| B₃′ | Stop codon conversion via G→A at 3′ (TGG → TAG/TGA) | Validates SS 3′ damage |
| C | G→T transversions (8-oxoG) via stop codon uniformity | Distinguishes oxidation from deamination |
| D | G→T / C→A direct transversion rates | Terminal/interior contrast for oxidative damage |
| E | Purine enrichment at 5′ termini (depurination) | Independent fragmentation signal |

Background rates are estimated from the middle third of reads (positions
30 to L−30), consistent with DART and mapDamage2.

### Multi-channel validation

A key challenge in reference-free damage estimation is that elevated
T/(T+C) at terminal positions can arise from real C→T deamination **or**
from terminal composition bias that has nothing to do with damage. A single
nucleotide-frequency channel cannot distinguish the two reliably.

libdart-damage resolves this by fitting Channels A, its 5′ control channel,
and Channel B **jointly** via `JointDamageModel`. The structure of the joint
model is:

- Genuine deamination elevates Channel A and Channel B but not the control channel.
- A compositional terminal bias elevates Channel A and the control in parallel, but has no reason to elevate Channel B (which is driven by specific codon conversions, not by raw base composition).

This is what makes `damage_validated` and `damage_artifact` programmatic:

- `damage_validated = true`: the primary nucleotide signal is supported by the stop-codon channel; downstream tools treat the signal as real ancient DNA damage.
- `damage_artifact = true`: Channel A shows terminal enrichment but the stop-codon channel is flat or inverted. The excess is more plausibly compositional, and `d_max_combined` is forced to zero so deduplication masks are not applied on a false positive.

### Library-type detection

A 7-model BIC competition determines whether the library is double-stranded
(DS) or single-stranded (SS) — see [[Damage-Aware-Deduplication]] for the
full classifier description.

An important output is the **UNKNOWN** library type. This is not an error:
it means no model beat the null (no-damage baseline), which happens in
genuinely low-damage or modern libraries where library type cannot be
inferred from sequence alone. It is reported explicitly rather than
defaulting to DS, so the user knows the call is uncertain.

### Mask computation

After finalization, positions where the observed excess deamination rate
exceeds `--mask-threshold` are flagged for masking. When `damage_artifact = true`,
no masking is applied even if Channel A showed elevated terminal frequencies.
The mask is reported in the human-readable output and, if `--tsv` is
specified, in the per-position table.

---

## Output

### Human-readable report

```
=== fqdup damage ===
Input:   merged.fq.gz
Threads: 16
Reads:   5,582,073 scanned
Length:  min=30  mean=91.2  max=150

Library: DS (auto-detected)
  BIC  bias=0.0  DS=125432.1  SS=42.0  SS_full=89.3
  fit  CT5_amp=0.1928  ΔBIC=125432.1  GA3_amp=0.0403  ΔBIC=1248.7  GA0_amp=0.0201  ΔBIC=22.3  CT3_amp=0.0012  ΔBIC=0.1
  5' terminal shift: +0.0193  (z=18.4)
  3' terminal shift: +0.0040  (z=3.9)

5'-end   d_max=0.1928  lambda=0.246  bg=0.4872
3'-end   d_max=0.0403  lambda=0.069  bg=0.5091
combined d_max=0.1928  (source=5prime_only) [validated]

Mask threshold: 0.05 → 1 position masked (pos 0)

pos  5'_CT   5'_GA   3'_GA
---  ------  ------  ------
  0  0.2194  0.4895  0.0521  *
  1  0.1571  0.4888  0.0458
  2  0.1048  0.4891  0.0432
  ...
```

Fields:

- **Library**: DS, SS, or UNKNOWN; auto-detected or forced. Composition-bias warnings are printed if the read-end base composition makes library-type detection unreliable.
- **BIC**: BIC scores for the null model (bias), DS, SS, and SS_full (unconstrained 4-channel model, diagnostic). Lower is better; `bias` is the zero-damage baseline.
- **fit**: Amplitude and ΔBIC for each of the four biological classifier channels (ct5, ga3, ga0, ct3).
- **terminal shift / z-score**: Observed minus background T/(T+C) or A/(A+G) at terminal positions; the z-score indicates significance.
- **d_max / lambda / bg**: Exponential decay parameters for each end.
- **combined d_max (source=…)**: Final asymmetry-aware `d_max_combined`. The `source` field records how it was derived: `average` (both ends valid, low asymmetry), `5prime_only`, `3prime_only`, `channel_b_structural`, `channel_b3_structural`, `min_asymmetry`, `max_ss_asymmetry`, or `none`.
- **\[validated\] / \[ARTIFACT\]**: Multi-channel validation result. `[validated]` means Channels A and B agree; `[ARTIFACT]` means Channel A was contradicted by the stop-codon channel. No flag means the validation was indeterminate (Channel B underpowered).
- **Mask threshold**: Which positions exceed the threshold and would be masked in `fqdup extend` / `fqdup derep --damage-auto`.
- **Per-position table**: Observed T/(T+C) and A/(A+G) frequencies at each of the first 15 positions; `*` marks masked positions.

### TSV output (`--tsv`)

```
pos	end5	freq5	end3	freq3	mask	cov5	cov3
0	5prime	0.219400	3prime	0.052100	1	5582073	5582073
1	5prime	0.157100	3prime	0.045800	0	5581842	5581842
...
```

`freq` values are −1 when coverage at that position is below 100 reads.

---

## Typical workflow

Run `fqdup damage` first to inspect the profile before committing to
`--damage-auto`:

```bash
fqdup damage -i merged.fq.gz --tsv damage_profile.tsv
```

Then use the output to decide:

1. **d_max_5 < 0.02 and d_max_3 < 0.02 or source=none**: no meaningful damage; skip `--damage-auto` in `fqdup derep` entirely.

2. **Library type detected as UNKNOWN**: the library has no detectable damage signal. The call is reliable; skip `--damage-auto`.

3. **\[ARTIFACT\] flag shown**: Channel A fired but the stop-codon channel contradicted it. `d_max_combined` is 0; skip `--damage-auto`.

4. **Library type looks wrong**: override with `--library-type ds|ss` in `fqdup damage` first to confirm, then pass the same flag to `fqdup extend` and `fqdup derep`.

5. **mask-threshold produces too many / too few masked positions**: adjust `--mask-threshold` and re-run until the masked zone matches the damage plot. Then pass the same threshold to `fqdup extend` and `fqdup derep`.

6. **Supply manual parameters**: use the printed d_max and lambda values directly:

```bash
fqdup derep \
  -i nonext.deduped.fq.gz -o nonext.final.fq.gz \
  --damage-dmax5 0.193 --damage-lambda5 0.246 \
  --damage-dmax3 0.040 --damage-lambda3 0.069 \
  --mask-threshold 0.05
```

This skips Pass 0 in `fqdup derep` and uses the pre-computed parameters.
