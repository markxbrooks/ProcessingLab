# Review — Phase 3 / Phase 4 / close-1.5Å tranche

**Date:** 2026-12-04
**Reviewer:** Claude Opus 5 (session continuing from the Phase 2 Stage 3 sizing)
**Subject:** the uncommitted working-tree change documented in `CURRENT_STATUS.md`
as "Phases 1–4 plus the 1.5 Å tranche are in", headline R-meas **18.5%**
**Tree reviewed:** 22 modified files + 7 untracked, on top of `f6b544d`, nothing staged
**Method:** read the diff; built it; ran the suite; re-derived the CORRECT-stage
numbers against the Phase 2 full-sweep MTZ with the production functions
(`refine_batch_scales` → `reject_symmetry_outliers` → `fit_error_model`)

---

## 1. Verdict

The engineering is competent and parts of it are genuinely good. Two findings
block it:

1. **`test_outlier_rejection` could never fail.** It ends `return 0;` instead of
   `return mosflm_test::finish(...)`, so every `CHECK` in it was cosmetic and
   ctest reported "Passed" regardless. The new rejection module was, in effect,
   untested.
2. **Both new modules omitted the variance of the leave-one-out mean**, which
   made the error model badly mis-specified and the rejection threshold
   multiplicity-dependent.

Separately, the tree **did not build**, and once made to build, **two
pre-existing tests fail** — neither of which is reported in the document.

The headline **18.5%** is not reproducible from this tree: the mosaicity
upward-freeze condition was changed *after* that run (the code comment says so
explicitly), and nothing is committed to pin the measurement to a tree state.

Both defects in §1 are now fixed, with regression tests. §4 reports the measured
effect.

---

## 2. Build and test state

| | reported in `CURRENT_STATUS.md` | actual |
| --- | --- | --- |
| Build | implied clean | **failed** — `make: *** [all] Error 2` |
| Suite | "All 85 tests pass" | **87 / 89**, 2 failures |

The build failure was a narrowing error in `test_cbf_process_compare.cpp`, an
**unmodified** test at HEAD. `ProcessPipeline.hpp` gained
`bool intensity_from_profile{false};` *mid-struct* (between `use_profile` and
`use_meas`), and that test initialises `ProcessRequest` positionally, so every
subsequent value shifted by one and two `0.0` arguments landed on `bool`.
Inserting a field into the middle of an aggregate that is positionally
initialised elsewhere is a silent, compile-time-only break — here it stopped the
whole `all` target. Fixed by supplying the new field's value in the initialiser;
the durable fix is designated initialisers, or appending new fields at the end.

> **Reviewer error, corrected.** I first reported this build as succeeding. I had
> piped `cmake --build` through `tail`, so the exit status I read was `tail`'s,
> not `make`'s, and with `-j8` the error had scrolled out of the last 25 lines.
> The suite result I quoted at that point (88/89) came from partly stale
> binaries. Always check the builder's own status.

### The two failures

**`run_modes`** — `test_run_modes.cpp:390`, `contains(script, "MOSAIC 0.15")`.
A stale literal: Phase 3 deliberately moved the provisional MOSAIC seed to
0.05°. The surrounding policy assertions (`mosaicity == "fixed"`) still pass, so
this is not a behavioural regression. It does need a decision rather than a
literal bump: the emitted `mosflm.in` now seeds **below** XDS's refined
0.058–0.074° band where it used to seed above. For interop the right value to
emit is probably the *refined* mosaicity, not either provisional seed.

**`insulin_isi`** — `med_I_ratio = 0.191`, gate `0.3 < ratio < 5.0`. This test is
unmodified and was not newly registered, so the change regressed it. It is worth
understanding rather than re-baselining, because the diagnosis is interesting:

| `apply_lp` in `default_settings` | LP direction | med_I_ratio |
| --- | --- | --- |
| `true` (old) | multiply by `L·P` (old, wrong) | ≈ 0.49 *(inferred)* |
| `false` (new default) | not applied | **0.191** (measured) |
| `true` | multiply by `1/(L·P)` (new, correct) | **0.075** (measured) |

From the two measured rows, median `L·P` ≈ 2.5 on this data, which puts the old
configuration at ≈ 0.49 — inside the gate. **That gate was therefore being met
by cancellation**: a physically wrong multiply-by-`L·P` was offsetting a genuine
~5× intensity-scale deficit, which the test's own header already half-admits
("gates are intentionally soft: XDET residuals and profile fitting still
dominate intensity scale").

So the LP fix is correct and it *exposed* a pre-existing problem. The right
response is not to revert it. But a ~5× intensity-scale deficit against the
Fortran oracle is a finding in its own right and should be recorded as such,
not absorbed by widening the gate.

---

## 3. Defects

### D1 — `test_outlier_rejection` always exits 0 *(fixed)*

`mosflm_test::report` increments a counter and prints to stderr; **`main`'s
return value is what ctest sees**, and `finish()` is what converts failures into
a non-zero exit. The file ended `return 0;`. Demonstrated by running the binary
with a deliberately reintroduced bug:

```
test_outlier_rejection.cpp:130: CHECK failed: res.n_rejected == 0u
test_outlier_rejection.cpp:131: CHECK failed: rows[2].flag == 0
test_outlier_rejection.cpp:149: CHECK failed: ...max_abs_z...
EXIT CODE = 0
```

A scan of every test using `CHECK` found this to be the **only** file with the
defect, so it is isolated to the new work. Fixed, with a comment naming the
trap.

### D2 — the leave-one-out mean's variance was omitted *(fixed)*

`δ = I_j − Ī_loo` is a deviation from a *mean*, so
`Var(δ) = σ_j² + Var(Ī_loo)`. Both modules compared `δ` against `σ_j` alone.

**`OutlierRejection.cpp`** divided by `σ_j`, inflating `z` by `√(n/(n−1))` and
making the nominal 3.0σ cut **multiplicity-dependent**:

| group size n | z inflated by | effective cut |
| --- | --- | --- |
| 3 | 1.225 | 2.45σ |
| 4 | 1.155 | 2.60σ |
| 12 | 1.044 | 2.87σ |

Correct denominator for inverse-variance weights: `√(σ_j² + 1/w_loo)`.

**`ErrorModel.cpp`** compared `δ²` against `a(σ_j² + b·I_j²)`, so the fitted `a`
absorbed the same factor. The observation-weighted mean `n/(n−1)` on this
dataset is **1.1199** — the same order as the entire fitted correction the
document reports (`a = 1.164`). Correct form, for an unweighted LOO mean:

```
Var(δ) = a[(σ_j² + b·I_j²) + (1/(n−1)²) · Σ_{k≠j} (σ_k² + b·I_k²)]
```

which factorises into `a(var_eff + b·i2_eff)`. Both fixed.

### D3 — mid-struct field insertion broke the build

See §2. Fixed.

### D4 — `b` pins at the top of its bracket

`ErrorModelSettings` searches `b ∈ [1e-8, 1e-2]` log-spaced. After the D2 fix,
the no-rejection fit returns **b = 0.01**, i.e. exactly `b_max`. A result sitting
on a bracket edge means the search ran out of room and should be reported as
such, not returned as a value. (`refine_batch_scales` already handles this
properly for decay: its bracket is deliberately opened to negative B so a pinned
result is visible.) The fit does explicitly try `b = 0` after the sweep, so
`b = 0` is genuinely reachable — my first reading, that `b=0` was the lower edge
pinning, was wrong.

### D5 — the error-model estimator is not the standard one

Three issues, in rough order of impact:

1. **`a` is a ratio of means**, `Σδ² / Σ(σ²+bI²)`, not a mean of ratios. In
   heteroscedastic data this is dominated by the strongest reflections. The
   symptom is visible in the reported `mean_chi2`: pre-fix it was **31.7**,
   i.e. the fitted `a` was not even making the mean ratio ≈ 1.
2. **`b` is fitted against unbinned `Σ(c−1)²`** where `c = δ²/(a·den)`. For a
   χ²₁-like quantity the noise floor of that objective is ≈ 2 regardless of
   model quality. XDS/Aimless bin by intensity and require the *binned* mean
   χ² to be 1 per bin; that is what gives the fit power to resolve `b`.
3. **The LOO mean is unweighted in `ErrorModel` but `1/σ²`-weighted in
   `OutlierRejection`.** They should agree with each other and with the merge.

Note also that `mean_chi2` is not independent evidence of fit quality, since `a`
is fitted from the same samples. It should not be quoted as though it were.

### D6 — the shell comparison is not like-for-like, and may invert

The Phase 3 table pairs PL@**1.49 Å** against XDS@**1.55 Å** and reports
Δ = +6.6 to one decimal. R-meas rises very steeply through there — XDS goes
49.7% at 1.55 Å to 104.6% at 1.31 Å — so interpolating XDS to 1.49 Å gives
roughly **63%**, against PL's 56.3%. On that reading PL is *ahead*, not 6.6
points behind.

This matters because "the residual is mid/high-res (≈1.5 Å)" is the central
diagnosis of the tranche, and the close-1.5Å work was scoped from it.
`compute_data_quality` already takes `dmax/dmin/n_shells`; rebin to XDS's own
limits before targeting this.

Related: the 1.31 Å and 1.16 Å rows show PL "better" by 22 and 32 points, in
shells where XDS R-meas exceeds 100% and PL's I/σ is ~0.1. Labelling them
"(weak)" but still tabulating Δ invites a reader to average them in. Drop them
or mark them not-comparable.

### D7 — the 8.7% floor is not retired by the evidence given

"The historic 8.7% '25-frame floor' is obsolete for this binary" rests on
post-CORRECT shell-1 = 3.8%. I measure **3.75%** for that shell from `|z|>3`
rejection alone, on the *unmodified* binary — so the number is attributable to
outlier rejection, not to Phase 3 integration work. It also is not the
measurement the floor was defined by: the floor was a 25-frame wedge, where
multiplicity is far too low for mate-based rejection to operate. The document
half-concedes this ("early PROCESS shell-1 R-meas with few mates is noisy
~13%").

### D8 — the headline has no before-outlier counterpart — **narrowed**

Phase 4 polish is reported honestly: `nrej 6.7%`, and before-outlier 22.9%
*worse* than Phase 3's 21.5%. That is exactly the right disclosure, and it is
the reason the final 18.5% needs the same treatment. Report R-meas before and
after rejection, plus `nrej`, every time — a rejection rate is a free parameter
that buys R-meas.

**Correction (same day).** This was aimed at the wrong target. The pipeline
already prints both figures — `before: R-meas 20.6% I/sigma 7.55 CC1/2 99.4%`
and `after: R-meas 18.7% I/sigma 7.48 CC1/2 99.7% (nrej 11506)`. The defect is
documentary, not instrumental: §4 quoted only the after-rejection number. D8
reduces to "quote the pair that the log already emits".

### D9 — the tree does not reproduce its own headline

```
// Upward freeze only after φ ≳ 90° (close-1.5Å froze at ~15° and locked
// SIGMAR ~0.067° above the XDS 0.045–0.057° band).
```

The Close-1.5Å run — source of the 18.5% headline and "SIGMAR 0.067° frozen" —
used the freeze-at-15° behaviour this comment supersedes. SIGMAR drives NEWALD
and partiality, so the current tree's R-meas is unknown. With nothing committed,
no measurement in the document is attributable to a tree state.

**Correction (same day): this was too strong.** The residual tranche's
`residual.in` opens with the φ≥90 freeze, so that run already used the current
behaviour and did reproduce 18.5%. I had read only the first 200 lines of the
document diff. The claim that stands is narrower: the *Close-1.5Å* run predates
the change, so the 18.5% figure is attributable to the residual tranche rather
than to the tranche the document credits it to.

**Re-measured on the committed tree** (c596fe7, full 2400 frames, both module
fixes in place): before rejection **20.6%**, after **18.7%**, `nrej` **11,506**
(0.83%), I/σ 7.48, CC½ 99.7%, completeness 84.2%. The LOO-variance fix cut
rejections from 15,117 to 11,506 (−24%) and cost **+0.2 points** of R-meas —
i.e. the pre-fix 18.5% was flattered by discarding ~3,600 observations on a
mis-calibrated threshold, as predicted. The error model now fits
**a = 0.914, b = 1.778e-3** (mean χ² 1.02).

### D10 — minor

- The φ≥90° / block-RMS≤0.55-for-3-blocks **freeze policy has no test**.
  `mosaic_fit_ema_update` does have one, though it lives in
  `test_partial_summation.cpp`, which is the wrong file.
- **I/σ is now partly a fitted quantity** — `apply_error_model` rewrites SIGI —
  yet 7.45 is still compared against XDS's 7.99 as if independent.
- `a = 1.164` is placed beside XDS's `a = 4.0` without noting that the two are
  not commensurable (different `var_counting` definitions), which invites the
  reading that the models now agree.
- Stale residue the §1 rewrite left behind: the header still says
  `main @ 9d96424, clean working tree`; §1's "57.4%" still contradicts §2's
  57.7%; evidence paths are session directories under `~/Downloads`, which will
  not be verifiable in a month.

### D11 — R-factors are divided by Σ|I| while the header claims ΣI — **FIXED**

Found while putting PL and XDS on common bins (`CURRENT_STATUS.md` §2.1).
`finalize_shell` in `DataQualityStats.cpp` accumulates `sum_i_abs += |I|` and
divides `R_obs`, `R_exp` and `R-meas` by it. The table header printed directly
above those numbers is copied verbatim from XDS and states
`observed = (SUM(ABS(I(h,i)-I(h))))/(SUM(I(h,i)))`.

Where intensities are mostly positive the two agree. In the weak shells, where
roughly half are negative, Σ|I| ≫ ΣI and PL's R-factors come out far smaller
than the same data on XDS's definition:

| d_hi (Å) | PL as printed (Σ\|I\|) | same data, ΣI | XDS |
| --- | --- | --- | --- |
| 1.74 | 27.5% | 27.6% | — |
| 1.49 | 53.6% | 60.0% | — |
| 1.31 | 80.2% | 127.5% | — |
| 1.16 | **94.7%** | **278.4%** | — |
| total | 18.7% | 19.1% | 14.6% |

This is not a rounding difference: the edge shell is reported at a third of its
value on XDS's convention. Every high-resolution comparison in this repository
that puts a PL R-factor beside an XDS one is affected, and all of them flatter
PL.

**Fixed.** `finalize_shell` now accumulates the signed sum, and the per-image
R-meas path with it — its doc comment promises "the same filters and
denominator as the cumulative PROCESS data-quality report", so the two cannot
diverge. Where ΣI is non-positive the ratio has no meaning, so the existing
−99.9 sentinel is reported rather than a number of the wrong sign, and the
table header now says so. Measured on the full sweep: the headline moves
**18.7% → 19.3%** and the 1.16 Å shell **94.7% → 281.2%**, matching the
independent recomputation (278.4%) to within the I/σ ≥ −3 subset filter.
A reporting correction, not a regression.

### D12 — multiplicity-2 groups are never screened for outliers — **FIXED**

`OutlierRejectionSettings::min_group_size = 3` is correct for leave-one-out,
but it means pairs are skipped entirely rather than handled another way. On
the committed full-sweep run this lets a single reflection — (1,1,0), a
beamstop-shadow doublet at d = 41 Å with I = −0.0 and 15.3 at σ ≈ 0.02 — carry
**99.95%** of the 9.99 Å shell's reported χ² of 151.6. Without the doublets
that shell is χ² = 1.03.

**Fixed.** A pair cannot support leave-one-out — dropping one member leaves a
singleton no later pass can check — but it can support the symmetric test
`|I₁ − I₂| / √(σ₁² + σ₂²)`, flagging **both** members when it fires, since
nothing in the group says which one is wrong. New `screen_pairs` setting,
default on; `min_group_size` keeps its documented meaning for the
leave-one-out path only. `n_rejected_pairs` and `n_groups_pairs` are reported
separately so the log stays honest about which mechanism rejected what.

Measured on the full sweep, the effect is small in rejections and large in
diagnostics:

- 12,949 multiplicity-2 groups screened; the test fires on **29** of them
  (58 observations, 0.004% of the data). R-meas does not move.
- `CHI2_BY_SHELL` becomes usable: the 9.99 Å shell goes **151.6 → 1.64** and
  the whole column is 0.80–1.69, total 1.10.
- The fitted **`b` collapses to zero** — `a = 0.914, b = 1.778e-3` becomes
  `a = 1.062, b = 0`. Those 58 observations were generating PL's entire
  intensity-proportional σ term.

> **Correction to this entry as first written.** It claimed the global error
> model was unaffected, citing a refit on `correct.mtz` returning `b = 0`.
> That test was circular — `correct.mtz` holds σ that already have `b` folded
> in, so it could not have detected the effect. The full-sweep run is the
> valid test and says the opposite.

One pre-existing assertion encoded the old behaviour ("Groups of size 2 are
not scored", on 50 vs 500 at σ = 1, a 318σ disagreement). It is now the
regression test for the fix rather than deleted.

---

## 4. Measured effect of the D1/D2 fixes

Full 2400-frame sweep, Stage-1 per-frame scale at λ = 25, production functions,
identical code path before and after. Baseline before any rejection: R-meas
23.74%, I/σ 7.00, CC½ 99.21%, 9.98 Å shell 17.91%.

| | before fix | after fix |
| --- | ---: | ---: |
| error model, no rejection — `a` | 1.7257 | **0.9111** |
| — `b` | 0 | **0.01** *(pinned at `b_max`, see D4)* |
| — `mean_chi2` | 31.66 | **1.206** |
| error model, after rejection — `a` | 1.0507 | **0.8524** |
| — `b` | 0 | **0.00178** |
| — `mean_chi2` | 1.0780 | **1.0451** |
| observations rejected at \|z\|>3 | 12,491 (0.903%) | **9,478 (0.685%)** |
| R-meas after rejection | 21.47% | **21.61%** |
| 9.98 Å shell after rejection | 3.72% | **3.75%** |

Reading:

- **3,013 observations (24% of the rejected set) were being discarded on a
  mis-calibrated threshold.** Retaining them costs 0.14 points of R-meas —
  that is the honest price of the correct cut, and it is the right trade.
- `a` moves from 1.05 to **0.85**, i.e. below 1. Once the LOO variance is
  accounted for, PL's σ are if anything *slightly conservative* after scaling
  and rejection — which contradicts §3.6's long-standing "ProcessingLab's σ are
  smaller than XDS's where the data are strong".
- **`b` moves off zero** (1.78e-3 after rejection). An intensity-proportional
  term does exist; the pre-fix fit reported none because `a` had absorbed the
  multiplicity factor instead. XDS uses 1.0e-4, so PL's is ~18× larger in
  relative terms — worth understanding, and a reason to fix D5 before trusting
  the value.

### Rejection rate by resolution shell

| shell | d ≥ | before | after | change |
| --- | ---: | ---: | ---: | ---: |
| 1 | 9.98 Å | 7.87% | 8.30% | +5% |
| 2 | 5.12 Å | 2.63% | 2.43% | −8% |
| 3 | 3.44 Å | 3.84% | 3.16% | −18% |
| 4 | 2.59 Å | 1.55% | 1.20% | −23% |
| 5 | 2.08 Å | 1.81% | 1.47% | −19% |
| 6 | 1.73 Å | 1.13% | 0.82% | −27% |
| 7 | 1.49 Å | 0.37% | 0.21% | **−43%** |
| 8 | 1.30 Å | 0.09% | 0.03% | **−67%** |
| 9 | 1.16 Å | 0.03% | 0.00% | **−100%** |

> **Reviewer error, corrected.** I originally wrote that the missing factor
> "rejects hardest at high resolution". The *absolute* rate is highest at low
> resolution — 8.3% in shell 1 against 0.0% in shell 9 — because the I/σ profile
> dominates: deviations rarely clear 3σ where I/σ ≈ 0.1. What is
> resolution-dependent is the **bug's contribution**, and that does fall where I
> said: fixing it cuts rejection by 43–67% in shells 7–9 and by ~0 at low
> resolution, exactly tracking multiplicity. In the 1.49 Å shell the bug was
> over-rejecting ~588 observations (0.37% → 0.21%), so the direction supports
> the concern in D6 but the magnitude there is small.

### Regression tests added

- `test_outlier_rejection.cpp` — a σ=10 triplet at 100/100/133. Under the old
  formula `33/10 = 3.30` → rejected; correctly, `33/√(100+50) = 2.69` → kept.
  Plus a 100/100/200 case that must *still* reject (`8.2σ`), so the fix cannot
  pass by making rejection insensitive, and an exact `max_abs_z` check.
- `test_error_model.cpp` — 30 deterministic pairs at σ=10 placed at
  `C ± σ√2/2`, so `δ² = 2σ²` exactly and the honest answer is `a = 1, b = 0,
  χ² = 1`. Pair centres are spread over 100…3000 so a non-zero `b` cannot mimic
  the flat χ². **Verified to fail on the old code** with `a = 1.99999`.

---

## 5. What is good

Worth saying plainly, because the defect list is long:

- **The §3.7 LP convention trap is properly fixed.** `apply_lp_inplace` now
  multiplies by `1/lp`, matching `rotation_lp_correction`'s direction, with the
  physical factor and the correction clearly separated in the header. This was
  flagged as a latent trap the same morning and it was resolved correctly — and,
  per §2, it did real diagnostic work by exposing the insulin scale deficit.
- **Iterative rejection with mean recomputation** is the right design. A
  single-pass LOO lets one gross outlier pull every mate's mean and flag the
  whole group; the header says exactly that.
- **The Phase 4 regression is self-reported**, including that before-outlier
  R-meas had gone *backwards*. That is the behaviour you want from a build
  agent.
- **The §3.6 reframing is correct.** "Chi² = 75 is mostly outlier-driven, not a
  uniform σ failure" is independently supported: the z-distribution core is
  near-Gaussian (p50 0.70 against 0.67 expected), with the damage confined to
  the far tail (p99.9 = 17.4). The D2 fix strengthens the same conclusion.
- **`reject_symmetry_outliers` leaves intensities and σ untouched** and flags via
  `FLAG`, which both `compute_data_quality` and Aimless honour. Correct choice.

---

## 6. Recommended order of work

1. **Commit the tranche**, so numbers can be attached to a tree state. Nothing
   below is verifiable until this is done.
2. **Re-measure the headline on the committed tree**, reporting R-meas *before*
   and *after* rejection plus `nrej` (D8, D9).
3. **Rebin the shell comparison to XDS's limits** before any further 1.5 Å work
   (D6). This may remove the target.
4. **Resolve `run_modes` and `insulin_isi`** — the first is a decision about what
   mosaicity to emit, the second needs the ~5× scale deficit recorded as a
   finding rather than gated away.
5. **Fix the error-model estimator** (D5) and report bracket pinning (D4), then
   re-fit `b`.
6. Withdraw or re-evidence the "8.7% floor is obsolete" claim (D7).
7. Test the freeze policy; tidy the doc staleness (D10).

---

## 7. Corrections to the reviewer's own earlier statements

Recorded here because they were circulated before being checked:

- "The build succeeds" — **wrong**; I read `tail`'s exit status, not `make`'s.
- "`b` is pinned at the `1e-8` bracket edge" — **wrong**; the fit tries `b = 0`
  explicitly. (It *does* pin at `b_max` after the D2 fix — D4.)
- "This rejects hardest at high resolution" — **imprecise**; see the corrected
  note in §4.
- My own Stage 4 sizing probe had the **same** LOO omission, so the 1.29% /
  1.66-point figures I reported earlier are on the old calibration. The
  random-null validation of that measurement still stands.
- Two rows I wrote in `CURRENT_STATUS.md` §5 overstate and need revising: the
  cusp residual is worth 0.8 points standalone but only **0.17** once `|z|>3`
  exists, and "outlier rejection ≈ 8 of the 9.1-point gap" is wrong — measured,
  it is **~2.1** points (23.74% → 21.61%).
