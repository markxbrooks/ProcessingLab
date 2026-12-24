# 3D profile fitting in Ewald-sphere reflection coordinates (2026-12-23)

A design and staging plan for giving PL the profile-fitting geometry XDS has
used since 1988: map every pixel of every reflection onto the surface of the
Ewald sphere in a coordinate system `{e1, e2, e3}` that is **specific to that
reflection**, and fit one profile shared by the whole data set in that frame.

Kabsch's claim, which is the entire premise:

> All diffraction spots possess a similar shape if expressed in a coordinate
> system that is specific for each reflection.

This document records why PL's current 2D-per-frame fitter is the last
structural difference from XDS and DIALS, what the transform is, how it would
be wired into the existing code, and — most importantly — the **one cheap
measurement that decides whether the premise holds on this detector before any
intensity changes**.

Read [`COMPARISON_PLAN.md`](COMPARISON_PLAN.md) first for the standing
decision rules, and [`PL_XDS_PAIRED_PLAN_20261206.md`](PL_XDS_PAIRED_PLAN_20261206.md)
for the paired-run evidence this plan starts from.

## 0. Standing rules this plan inherits

These are not negotiable within this plan; four stages of
[`COMPARISON_PLAN.md`](COMPARISON_PLAN.md) established them.

1. **Paired four-set Rfree is the only decision metric.** Bar is ~2 sigma.
2. **Outer-shell CC-half and `sum(IPR)/sum(I)` are retired as gates.** Each
   pointed the opposite way from paired refinement. Do not reintroduce either
   as a proxy, however convenient.
3. **The summation column is not to be touched.** `scale-cmb` takes summation
   at the strong end, where PL is already level with DIALS (R-meas ratio
   1.010). Every lever here affects `IPR`/`SIGIPR` only.
4. **Every lever ships behind a keyword, default OFF**, and the default path
   must stay byte-identical (verified by `md5` on a 12-frame run) with
   `ctest` at 90/90.

## 1. Why the profile column, and why the rotation direction

The deficit is localised. Reading R-meas by intensity decile against DIALS on
the same merged set:

| | PL summation vs DIALS | PL profile (`IPR`) vs DIALS |
|---|---|---|
| strongest decile | 1.010 | **2.23** |
| weakest decile | 1.099 | 1.123 |

The profile column is more than twice DIALS's R-meas on the reflections it is
supposed to be best at, while PL's *own* summation column on the *same*
reflections is at parity. The fault is therefore in the profile model, not in
geometry, background, scaling or the error model — all of which were measured
at parity with XDS in
[`PL_XDS_PAIRED_PLAN_20261206.md`](PL_XDS_PAIRED_PLAN_20261206.md) §1.

Two candidate explanations have already been **eliminated by measurement**:

- **Slot discretisation / tiling.** Collapsing the 5x5 detector tiling to a
  single global profile removes only about a fifth of the excess. No retiling
  scheme and no inter-tile interpolation reaches the rest.
- **Radial shape variation.** Items 10-14 of `COMPARISON_PLAN.md` §2.6 built a
  shape-invariant transform in the **radial** direction (`PROFILE WIDTHNORM`),
  which shipped and helped. The excess survives it.

What is left is the one structural difference from both XDS and DIALS: **PL
fits a 2D profile to each frame's slice of a reflection, against a shape
pooled over the whole sweep.** A reflection's slice shape depends on where in
its rocking curve that frame cuts, and on `zeta` — the obliquity of the
reciprocal-lattice vector to the rotation axis — neither of which the current
pooling accounts for. The rotation direction is untouched by everything built
so far. That is the hypothesis this plan tests.

## 2. The transform

Notation follows the XDS convention, with PL's lab frame (beam along `+z`,
`s0 = (0, 0, 1/lambda)`) and `m2` the spindle axis unit vector.

### 2.1 Per reflection, once

```
q0 = UB * (h, k, l)                 OrientationMatrix::miller_to_lab
phi                                 ewald_phi_solutions_about_axis_deg(q0, lambda, m2)
pstar = R(m2, phi) * q0             rotation_about_axis_deg
S     = s0 + pstar                  the diffracted beam at the maximum, |S| = 1/lambda

e1 = (S x s0).normalized()          perpendicular to both beams
e2 = (S x e1).normalized()          perpendicular to S and e1
e3 = (S + s0).normalized()          the rocking direction
zeta = m2.dot(e1)                   the obliquity factor
```

`e1` and `e2` span the plane tangent to the Ewald sphere at the terminus of
`S`; `e3` is the direction in which the crystal's rotation sweeps the
reciprocal-lattice point through that sphere.

### 2.2 Per voxel

For a pixel `(col, row)` on frame `k` at spindle angle `phi'`:

```
s_hat = detector_to_lab(col, row)   <- Stage A, the new primitive
S'    = s_hat / lambda
eps1  = e1.dot(S' - S) * (180/pi) / |S|
eps2  = e2.dot(S' - S) * (180/pi) / |S|
eps3  = zeta * (phi' - phi)
```

`eps1` and `eps2` are in degrees of scattering angle; `eps3` in degrees of
rotation. The `zeta` factor is what makes this work: it converts a rotation
in `phi` into the distance the lattice point actually travels through the
sphere, which is what the mosaic spread is a width *in*.

### 2.3 What it buys

Per Kabsch's Gaussian model, the fraction of intensity in `d(eps1) d(eps2)
d(eps3)` is separable with

- width `sigma_D` (beam divergence) in `eps1` and `eps2`,
- width `sigma_M` (mosaicity / reflecting range) in `eps3`,

**for every reflection, at every detector position, at every resolution.**
PL's own log already reports `sigma_D = 0.024 deg` and `sigma_M` drifting
0.063-0.078 deg over the sweep, both within a few percent of XDS's values —
so the parameters are right; only the frame they are expressed in is wrong.

Consequences if the premise holds here:

- **One global 3D profile.** No detector tiling, so no learner starvation and
  no tile-boundary discontinuity.
- **`PROFILE WIDTHNORM` becomes redundant** — radial width variation is
  exactly what dividing by `|S|` removes.
- **Module gaps stop being special.** A missing voxel is a missing voxel in
  `eps`-space; the mask-correct estimator already handles it. This subsumes
  `GAPFIT` (which gained a real but sub-threshold 1.3-1.6 sigma).
- **Partials and fulls unify**, because `eps3` spans the rocking curve rather
  than being cut up by frame boundaries.

## 3. Wiring into the existing code

### 3.1 The one piece of genuinely new geometry: `detector_to_lab`

`DetectorGeometry::lab_to_detector_mm` is forward-only. The sole existing
inverse — inline at [`SpotToRlp.cpp:50-62`](../processing-lab/src/indexing/SpotToRlp.cpp#L50-L62)
— is a **flat projection that ignores tilt and twist** and is hardcoded for
the spot-finder's omega frame, so it cannot be reused. PL's refined tilt/twist
on thaumatin is 9.3 / -8.6 mrad, worth about a pixel at the detector edge:
not negligible when the whole excess being chased is a shape effect.

This is **Stage A**, and it is closed-form in both MMTOPX branches rather than
iterative — see §5.

### 3.2 Where the loop goes

**Do not resurrect `Profile3dFitter`.** The existing
[`Profile3d.hpp`](../processing-lab/include/mosflm/diffraction/Profile3d.hpp)
path dedups by HKL and integrates serially: 199,966 predictions against the
standard path's 1,433,263. It learns in detector `(col, row, phi)` per tile,
which is precisely the wrong frame, and its ledger would have to be rebuilt
anyway.

Build `eps`-space accumulation **inside the existing 2D shoebox loop**, which
already visits every predicted slice with its frame cache, background plane
and mask. The shoebox already carries `phi_calc_deg`, `h/k/l`, `col0/row0`
and the per-voxel `valid` flags — everything the transform needs except
`detector_to_lab`.

### 3.3 Accumulation

Learners are selected as today (`learn_min_isigi`), and each valid voxel is
splatted trilinearly into a 3D histogram over `(eps1, eps2, eps3)`. Grid
extent follows XDS's integration domain, sized from `sigma_D` and `sigma_M`;
start at +/- 3 sigma on each axis with an odd voxel count so the maximum sits
on a cell centre.

### 3.4 The `zeta` floor

`zeta -> 0` for reflections near the rotation axis: the lattice point moves
parallel to the sphere and never cleanly exits, so `eps3` diverges. XDS caps
the domain. PL needs a floor on `|zeta|` with reflections below it falling
back to the current 2D path — **not** a cull. The "inverted cusp cull" is a
standing non-goal in `COMPARISON_PLAN.md`; this must not reopen it.

## 4. Staging — each stage separately measurable

| Stage | Change | Gate |
|---|---|---|
| **A** | `detector_to_lab` + round-trip test | Output bit-identical; round trip < 0.01 px |
| **B** | `eps`-space **diagnostic only** | `sigma` flat across 2theta |
| **C** | Fit and emit `IPR` from the 3D profile | Paired four-set Rfree |
| **D** | Retire `PROFILE WIDTHNORM` | Paired four-set Rfree |

### Stage B is the decisive cheap test

Learn the `eps`-space profile and **report it without using it**. Emit the
fitted `sigma` in each of `eps1`, `eps2`, `eps3`, binned by 2theta and by
detector region.

**If the transform is right, those sigmas are flat across 2theta.** That one
table either proves or kills the premise for a few hours' work, with zero risk
to intensities. It also predicts directly whether Stage D is available.

If the sigmas are *not* flat, the premise fails on this detector and the whole
plan should be abandoned rather than patched — do not start fitting per-2theta
widths in `eps`-space, which would just be the current tiling in new
coordinates.

### Stage C judgement

Paired four-set Rfree at 1.30 and 1.50 A, against `pl_gapoff` (the shipped
`pl_wn` configuration, 0.1880 / 0.1765) with the `native-sum` control
expected at exactly 0.0000. Not on decile R-meas, which is a reading aid here
and not a gate.

## 5. Stage A specification

```cpp
[[nodiscard]] bool detector_to_lab(double xf, double yf,
                                   Eigen::Vector3d& s_hat) const;
[[nodiscard]] bool detector_mm_to_lab(double x_mm, double y_mm,
                                      Eigen::Vector3d& s_hat) const;
void pixel_to_mm(double xf, double yf, double& x_mm, double& y_mm) const;
```

the exact inverse of `mm_to_pixel` composed with `lab_to_detector_mm`.

Inverting the forward chain. Write `A = y_mm - beam_y_mm`, `B = x_mm -
beam_x_mm`, undo the CCOM rotation,

```
A' =  A cos(om) + B sin(om) = dxtof * XG
B' = -A sin(om) + B cos(om) = dxtof * YG
```

and the coupling between `dxtof` and `(XG, YG)` closes in both branches:

- **`use_rotmat2`** (NEWT / NUTWIST), with `k = XG n1 + YG n2 + D n3` and
  `dxtof = D / k`:

  ```
  k  = D n3 / (1 - (A' n1 + B' n2) / D)
  XG = A' k / D,   YG = B' k / D
  ```

- **old MMTOPX** (the default), with `dxtof = XTOFRA + a XG + b YG`,
  `a = tilt_mrad * DTOR / (100 D)`, `b = twist_mrad * DTOR / (100 D)`:

  ```
  dxtof = (XTOFRA + sqrt(XTOFRA^2 + 4 (a A' + b B'))) / 2
  XG = A' / dxtof,   YG = B' / dxtof
  ```

  which collapses to `dxtof = XTOFRA` when tilt and twist vanish, so one
  formula covers the untilted case.

Then undo the XG/YG swap and normalise:

```
s_hat = Vector3d(YG, XG, D).normalized()
```

No iteration, no tolerance parameter. The round-trip test is what proves it:
sweep pixels across the panel under non-zero tilt, twist, CCOM, YSCALE and
XTOFRA in **both** branches, and require agreement to better than 0.01 px.

## 6. Risks, stated before committing

- **Cost.** XDS integrates in 223 s wall (887 s CPU, ~4.2 threads). PL's 2D
  integration already takes 2289 s, single-threaded. Shoeboxes spanning `nadd`
  frames with trilinear splatting will be *worse*. This may need the
  parallel-integration work (Lever 6 of the paired plan) to land **first**, or
  Stage C will be too slow to iterate on.
- **Pooling is an open question again, not an inherited default.** Flux
  weighting lost decisively in 2D (6.0 and 19.0 sigma against), and the rule
  drawn from it was "fit the profile to the population it will be applied to."
  That argument was specific to a **heterogeneous** learner set. In `eps`-space
  the learners genuinely share a shape, so it may not transfer. Measure both
  poolings; inherit neither.
- **`GAPFIT` overlap.** If Stage C lands, `GAPFIT` is subsumed and should be
  removed rather than left as a second mechanism for the same thing.
- **The premise may simply not hold on an Eiger 16M.** Kabsch's claim was
  made for the detectors of 1988. Stage B exists precisely so this costs hours
  rather than weeks.

## 7. What would make this plan wrong

- Stage B shows `sigma(eps1)`, `sigma(eps2)` or `sigma(eps3)` varying
  systematically with 2theta. Then the shape is not reflection-invariant on
  this detector and the premise is false.
- Stage C improves decile R-meas but not Rfree. That has now happened four
  times with four different proxies; it would make the 2.23x decile excess a
  *count* that does not reach the refined model, and the profile column would
  not be where the remaining deficit lives after all.
- The cost is prohibitive even after parallelisation, in which case the
  correct outcome is a documented negative result, not a slower integrator.

---

## 8. Stage A and Stage B results (2026-12-23)

### 8.1 Stage A, committed `db8c5a9`

`pixel_to_mm`, `detector_mm_to_lab`, `detector_to_lab`, closed-form in both
MMTOPX branches. Worst round trip **9.1e-13 px** over six configurations
against the 0.01 px gate; purely additive, `ctest` 91/91. The derivation in §5
was written after the fact: the coupling was expected to need a fixed-point
iteration and does not.

### 8.2 Stage B, built behind `EPSPROBE ON`, default OFF

`EpsLog` accumulates signed background-subtracted moments of `eps1`, `eps2`,
`eps3` per 2theta bin and per 3x3 detector tile, pooled over the whole sweep
and printed once between `EPS_PROBE` and `EPS_PROBE_END`. `correct.mtz` is
**byte-identical with the probe on and off** (`adffa6f2...`, 12 frames).

**The gate had to be changed, and that is the first result.** Hanging the
accumulation off the 2D profile log's `I >= 3 sigma` made `sigma(eps3)` fall
monotonically 0.070 -> 0.000 across 2theta. That gate tests the *slice*; away
from the rocking maximum a slice holds only part of the curve, so for all but
the brightest reflections only the peak slice clears it and the `eps3`
distribution is truncated to its own centre. The width was reporting how many
slices per reflection survived the cut. Since `I_slice = fraction * I_total`,
the reflection-level test is `I_slice >= 3 sigma * fraction`; it admits a
strong reflection's tail slices and raised the slice count tenfold.

#### Full sweep, 2400 frames, 3.59 M slices

| 2theta | sigma(eps1) | sigma(eps2) | sigma(eps3) | slices |
|---|---|---|---|---|
| 0-4 | 0.0111 | 0.0112 | **0.0616** | 4154 |
| 4-8 | 0.0115 | 0.0113 | **0.0624** | 42900 |
| 8-12 | 0.0143 | 0.0149 | **0.0634** | 110707 |
| 12-16 | 0.0175 | 0.0178 | **0.0644** | 215446 |
| 16-20 | 0.0210 | 0.0210 | **0.0668** | 333302 |
| 20-24 | 0.0243 | 0.0237 | 0.0702 | 425553 |
| 24-28 | 0.0259 | 0.0254 | 0.0745 | 515683 |
| 28-32 | 0.0267 | 0.0257 | 0.0845 | 576754 |
| 32-36 | 0.0264 | 0.0248 | 0.1075 | 566393 |
| 36-40 | 0.0254 | 0.0229 | 0.1404 | 485970 |
| 40-44 | 0.0258 | 0.0215 | 0.1688 | 243675 |
| 44-48 | 0.0237 | 0.0186 | 0.1827 | 71979 |

Quantisation-corrected; degrees. Binary also carries the concurrent stream's
prediction-reach change (`preds` 11.29 M -> 8.90 M, `integrated` 1,452,871).

#### Flatness, same 3x3 tiling as the existing `SIGMA_XY` table

| quantity | min | max | ratio |
|---|---|---|---|
| `SIGMA_XY` (px, detector space) | 1.14 | 2.10 | **1.84** |
| `sigma(eps1)` | 0.0160 | 0.0283 | **1.77** |
| `sigma(eps2)` | 0.0167 | 0.0257 | **1.54** |
| `SIGMA_PHI` (deg, detector space) | 0.055 | 0.186 | **3.38** |
| `sigma(eps3)` | 0.0613 | 0.1109 | **1.81** |

### 8.3 Verdict: the premise half-holds, and the half that fails is diagnostic

**The rotation direction is where the transform earns its keep.** `SIGMA_PHI`
spans 3.38x tile to tile; `eps3` spans 1.81x. Better, the *pattern* inverts:
`SIGMA_PHI` is worst along the middle row (0.141-0.186) where reflections run
closest to the rotation axis, and multiplying by `zeta` turns that row into
the flattest and lowest (0.061-0.064). That is the `sigma_M / zeta` model
behaving as Kabsch describes, measured rather than assumed.

**Across 2theta, `sigma(eps3)` is flat to 1.08x over the inner 20 degrees**, at
0.062-0.067 — PL's own refined `sigma_M` is 0.063-0.078. Over the same inner
range `eps1` and `eps2` spread 1.89x and 1.88x, so the flat one is exactly the
direction this plan was built to test.

**Beyond ~20 degrees `sigma(eps3)` ramps 3x**, to 0.183. `zeta` does not
explain it: if `sigma_phi = sigma_M / zeta` held, `eps3 = zeta * sigma_phi`
would stay flat. Something broadens the rocking width with radius that the
obliquity factor does not capture.

The onset at 2theta ~ 18 degrees is radius 200 * tan(18) = 65 mm = 866 px,
which is where the radius-dependent positional residual recorded in
[`PL_XDS_PAIRED_PLAN_20261206.md`](PL_XDS_PAIRED_PLAN_20261206.md) turns up:
0.32 px for r < 700, 0.98 px beyond r = 1900, against XDS's flat 0.45-0.51.
`eps1`, `eps2` and `eps3` all ramp with that onset, so this section first
concluded that the ramp was **not mosaicity but PL's own geometry** -- one
defect in three projections, the predictor's position and `phi_calc` coming
from the same model.

**Stage B.2 refuted that, and §8.5 replaces it.** The geometry term is real
and large, but it is not the whole ramp: the rocking width about each
reflection's *own observed* centroid ramps too. The paragraph is kept rather
than deleted because the reasoning was sound and the prediction was wrong,
which is the part worth remembering.

### 8.4 What this does to the plan

1. **Stage C is not the next step.** A 3D profile built now would learn PL's
   positional error as though it were spot shape, in the outer shells where
   the deficit actually lives. **Lever 4 of the paired plan (radius-dependent
   positional residual) moves ahead of Stage C.** Stage B.2 was meant to
   decide whether that reordering was required; §8.5 shows it is, though for
   only part of the reason given here.

   **Weakened by §8.5b in the rotation direction only.** The phi offset is
   flat at 0.18 frames, so there is no rotation-direction positional error for
   a 3D profile to absorb. The in-plane residual (0.32 -> 0.98 px) was
   measured independently of this probe and is untouched by it, so Lever 4
   still stands -- but the case for it no longer rests on `eps3`.
2. **The premise is confirmed where it was testable.** Flat `eps3` across the
   inner 20 degrees and the inverted `SIGMA_PHI` tile pattern are both
   positive results, and neither was available before this probe.
3. **`eps1`/`eps2` do not go flat** — 2.4x across 2theta, peaking near 30
   degrees. They are *flatter* than detector space tile-to-tile (1.77 and 1.54
   against 1.84), but a 2.4x ramp is not a reflection-invariant shape, so
   **Stage D (retiring `PROFILE WIDTHNORM`) is not available** on this
   evidence; the radial transform is still doing work `eps`-space does not.

   **Confirmed by §8.5c**, which was run precisely because the equivalent
   pooled `eps3` ramp turned out to be population mix. Stratified by I/sigma
   these ramps sharpen rather than dissolve -- 2.10x and 1.77x in the strong
   class over 0-20 degrees -- so the conclusion stands on stronger evidence
   than it had.
4. **§7's first failure condition is partly met**, and the plan says what to
   do about it: do not patch per-2theta widths into `eps`-space. Fix the
   geometry first, then re-measure.

## 8.5 Stage B.2: the eps3 ramp split, and the correction to §8.3

The second moment about the predicted phi decomposes exactly:

```
sigma_pred^2 = sigma_obs^2 + (phi_obs - phi_calc)^2
```

so accumulating `sum w`, `sum w*phi` and `sum w*phi^2` per reflection -- keyed
by packed `(h, k, l, phi_calc / 16 deg)` so separate Ewald crossings of one
hkl in a 360-degree sweep stay apart -- separates the rocking width from the
prediction error that Stage B could only see combined. No second pass: the
moments merge across frames alongside the existing `EpsLog`. The `tot` column
reproduces §8.2's `eps3` column to within 0.002 degrees in every bin, which is
the implementation's own check.

#### 12-frame shakedown

| 2theta | eps3 obs | eps3 off | eps3 tot | refs | 1-slice |
|---|---|---|---|---|---|
| 4-8 | 0.0666 | 0.0338 | 0.0746 | 52 | 14 |
| 8-12 | 0.0644 | 0.0381 | 0.0748 | 131 | 32 |
| 12-16 | 0.0675 | 0.0349 | 0.0760 | 260 | 42 |
| 16-20 | 0.0635 | 0.0346 | 0.0723 | 417 | 86 |
| 20-24 | 0.0671 | 0.0345 | 0.0755 | 539 | 148 |
| 24-28 | 0.0693 | 0.0386 | 0.0794 | 624 | 280 |
| 28-32 | 0.0775 | 0.0500 | 0.0923 | 665 | 411 |
| 32-36 | 0.0907 | 0.0732 | 0.1165 | 647 | 614 |
| 36-40 | 0.1072 | 0.0928 | 0.1418 | 501 | 665 |
| 40-44 | 0.1301 | 0.1208 | 0.1775 | 200 | 436 |
| 44-48 | 0.1459 | 0.1134 | 0.1848 | 72 | 154 |

#### Full sweep, 2400 frames, 823,486 reflections with a centroid

| 2theta | eps3 obs | eps3 off | eps3 tot | obs n=2 | obs n>2 | refs | 1-slice |
|---|---|---|---|---|---|---|---|
| 0-4 | 0.0581 | 0.0221 | 0.0622 | 0.0457 | 0.0583 | 879 | 72 |
| 4-8 | 0.0587 | 0.0243 | 0.0635 | 0.0389 | 0.0592 | 9204 | 584 |
| 8-12 | 0.0596 | 0.0252 | 0.0647 | 0.0404 | 0.0601 | 23575 | 1312 |
| 12-16 | 0.0601 | 0.0256 | 0.0653 | 0.0395 | 0.0606 | 46184 | 2124 |
| 16-20 | 0.0630 | 0.0268 | 0.0684 | 0.0447 | 0.0638 | 75534 | 5652 |
| 20-24 | 0.0668 | 0.0303 | 0.0734 | 0.0521 | 0.0683 | 100307 | 13252 |
| 24-28 | 0.0710 | 0.0349 | 0.0791 | 0.0593 | 0.0729 | 124736 | 24515 |
| 28-32 | 0.0785 | 0.0443 | 0.0901 | 0.0727 | 0.0801 | 139388 | 47897 |
| 32-36 | 0.0927 | 0.0609 | 0.1109 | 0.0941 | 0.0921 | 131949 | 81507 |
| 36-40 | 0.1139 | 0.0827 | 0.1408 | 0.1158 | 0.1121 | 107677 | 104790 |
| 40-44 | 0.1345 | 0.1005 | 0.1679 | 0.1310 | 0.1400 | 51129 | 70187 |
| 44-48 | 0.1446 | 0.1098 | 0.1816 | 0.1389 | 0.1579 | 12924 | 26053 |

**§8.3's prediction fails.** It said the ramp would sit entirely in the offset
term with `obs` flat. Both ramp: `obs` **2.49x** (0.0581 -> 0.1446) and `off`
**4.97x** (0.0221 -> 0.1098).

**Both of those pooled ramps turned out to be artefacts.** §8.5b, below, is
the controlling result: once each reflection's own I/sigma is held fixed,
neither ramps. Read the pooled table above as a record of the measurement, not
as a result.

**The selection-bias worry is cleared, quantitatively.** A centroid needs two
slices and a broader reflection is likelier to reach two, so the `n >= 2`
subset could have been selected toward the broad tail wherever singles
dominate (singles reach 67% of reflections at 36-40 degrees). The `obs n=2` /
`obs n>2` columns measure that directly, and width *does* track slice count --
but only at low 2theta, where `n>2` runs 28-53% above `n=2`. **Across the
outer four bins, where the ramp lives, the two subsets agree to a mean of
6.5%**, with the sign reversing twice. A 6.5% bias cannot produce a 2.49x
ramp. The low-2theta gap is most likely the boxcar subtraction over-correcting
a two-point variance, which matters where the frame width dominates the
rocking width and stops mattering once the reflection is broad.

So the pooled ramps are not an artefact of *which* reflections carry a
centroid. They are an artefact of *how noisy* those reflections are, which is
a different thing and needs the stratification below to see.

#### §8.5b The I/sigma-stratified split: there is almost no ramp

`obs` and `off` are both derived from the same intensity-weighted centroid,
and **noise inflates a second moment**: `sigma^2_measured = sigma^2_true +
sigma^2_noise`. Outer-shell reflections are weak, so some of both ramps is
centroid noise rather than physics or geometry. The test is one more
aggregation key on the existing `Rock` map: the reflection's own
`I/sigma = w / sqrt(sum sigma_i^2)`, in three classes (lo < 8, mid 8-25,
hi >= 25). Full sweep, 2400 frames.

| 2theta | obs lo | obs mid | obs hi | off lo | off mid | off hi | n lo | n mid | n hi |
|---|---|---|---|---|---|---|---|---|---|
| 0-4 | 0.0890 | 0.0587 | 0.0578 | 0.0513 | 0.0225 | 0.0218 | 148 | 361 | 370 |
| 4-8 | 0.0771 | 0.0614 | 0.0565 | 0.0451 | 0.0237 | 0.0237 | 2396 | 4913 | 1895 |
| 8-12 | 0.0759 | 0.0620 | 0.0552 | 0.0419 | 0.0238 | 0.0251 | 6020 | 14890 | 2665 |
| 12-16 | 0.0782 | 0.0624 | 0.0566 | 0.0423 | 0.0242 | 0.0257 | 10614 | 29025 | 6545 |
| 16-20 | 0.0779 | 0.0629 | 0.0542 | 0.0397 | 0.0246 | 0.0270 | 31744 | 41578 | 2212 |
| 20-24 | 0.0778 | 0.0615 | 0.0479 | 0.0388 | 0.0252 | 0.0266 | 69708 | 30312 | 287 |
| 24-28 | 0.0793 | 0.0601 | 0.0391 | 0.0414 | 0.0252 | 0.0259 | 104574 | 20120 | 42 |
| 28-32 | 0.0827 | 0.0557 | 0.0363 | 0.0476 | 0.0248 | 0.0188 | 133987 | 5395 | 6 |
| 32-36 | 0.0935 | 0.0543 | - | 0.0615 | 0.0290 | - | 131519 | 430 | 0 |
| 36-40 | 0.1140 | 0.0311 | - | 0.0825 | 0.0290 | - | 107670 | 6 | 1 |
| 40-44 | 0.1345 | - | - | 0.1005 | - | - | 51129 | 0 | 0 |
| 44-48 | 0.1446 | - | - | 0.1098 | - | - | 12924 | 0 | 0 |

The `hi` cell at 36-40 holds one reflection and is noise; the `mid` cells
beyond 32-36 hold 430 and 6. Read the classes only where they are populated.

| | pooled | lo | mid | hi |
|---|---|---|---|---|
| `obs` ramp | **2.49x** | 1.91x (0-48) | **1.16x** (0-36) | 1.59x (0-32) |
| `off` ramp | **4.97x** | 2.83x (0-48) | **1.29x** (0-36) | 1.44x (0-32) |

**Hold I/sigma fixed and the ramp is gone.** In the `mid` class -- the
best-populated class spanning the widest 2theta range, 116,000 reflections
across nine bins -- `obs` is flat to **1.16x** and `off` to **1.29x**. The
pooled 2.49x and 4.97x are **population mix**: the inner bins are dominated by
strong reflections with small widths and small offsets, the outer bins by weak
ones with large widths and large offsets, so the pooled columns track a
changing mix rather than changing physics or geometry.

The `hi` class says the same thing more sharply: `obs` does not ramp *upward*
at all there, it **falls**, 0.0578 -> 0.0363 across 0-32 degrees.

#### What this retracts

1. **§8.5's 60/40 partition of the ramp between rocking width and prediction
   error is withdrawn.** There is no ramp to partition once I/sigma is held
   fixed.
2. **"Four fifths of a frame at the detector edge" is withdrawn, and it was
   wrong by about a factor of four.** The `mid` class puts the prediction
   offset at a flat 0.0248 degrees, which at `zeta ~ 0.9` is `dphi ~ 0.0275`
   -- **0.18 frames**, not 0.81. The figure came from the `lo` class leaking
   into the pooled outer bins.
3. **§8.3's geometry hypothesis is wrong twice over.** Not only is the ramp
   not all geometry, there is barely a ramp, and the rotation-direction
   prediction offset is flat across the detector.

The lo-class residual ramp (`obs` 0.079 -> 0.145 beyond 28 degrees) is
consistent with pure noise: with a true width near the `hi`-class 0.055, the
implied noise term at 44-48 degrees is 0.134 degrees, which is what a centroid
from I/sigma ~ 1 slices should contribute. Within-class composition also
shifts -- `lo` at 44-48 is far weaker than `lo` at 8-12 -- so even that
residual is not evidence of physics.

#### What this means for the premise

**Kabsch's premise holds considerably better than §8.2 and §8.5 claimed.**
`sigma(eps3)` is flat to 1.16x across 0-36 degrees at fixed I/sigma, not flat
only across the inner 20. That is the single strongest result this plan has
produced, and it was hidden by a mix effect.

**It also put §8.2's `eps1`/`eps2` conclusion in doubt**, since those 2.4x and
2.3x ramps are pooled numbers from the same population measured the same way.
§8.5c settles that, and the answer is the opposite one.

#### §8.5c `eps1` / `eps2` stratified: the ramp is real

The `eps1`/`eps2` moments are within-slice *spatial* moments, so unlike
`eps3` they are accumulated per voxel and the reflection's I/sigma is not
known until the sweep ends. Rather than bin them on a slice-level proxy --
which runs about `sqrt(n)` above the pooled value and would not be comparable
with §8.5b -- they are carried on the `Rock` map and classified at write time
with the identical `w / sqrt(sig2)`. Full sweep, 2400 frames.

| 2theta | e1 lo | e1 mid | e1 hi | e2 lo | e2 mid | e2 hi | n lo | n mid | n hi |
|---|---|---|---|---|---|---|---|---|---|
| 0-4 | 0.0207 | 0.0120 | 0.0115 | 0.0259 | 0.0128 | 0.0113 | 217 | 363 | 371 |
| 4-8 | 0.0201 | 0.0131 | 0.0118 | 0.0197 | 0.0133 | 0.0115 | 2953 | 4940 | 1895 |
| 8-12 | 0.0205 | 0.0152 | 0.0150 | 0.0212 | 0.0163 | 0.0149 | 7257 | 14965 | 2665 |
| 12-16 | 0.0230 | 0.0178 | 0.0183 | 0.0235 | 0.0190 | 0.0176 | 12604 | 29158 | 6546 |
| 16-20 | 0.0245 | 0.0213 | 0.0242 | 0.0260 | 0.0221 | 0.0200 | 37218 | 41756 | 2212 |
| 20-24 | 0.0267 | 0.0257 | 0.0359 | 0.0280 | 0.0247 | 0.0217 | 82821 | 30450 | 288 |
| 24-28 | 0.0288 | 0.0291 | 0.0453 | 0.0294 | 0.0265 | 0.0218 | 128965 | 20244 | 42 |
| 28-32 | 0.0314 | 0.0331 | 0.0475 | 0.0302 | 0.0270 | 0.0237 | 181839 | 5440 | 6 |
| 32-36 | 0.0347 | 0.0382 | - | 0.0310 | 0.0274 | - | 213019 | 436 | 1 |
| 36-40 | 0.0373 | 0.0341 | - | 0.0312 | 0.0218 | - | 212459 | 6 | 2 |
| 40-44 | 0.0388 | - | - | 0.0301 | - | - | 121316 | 0 | 0 |
| 44-48 | 0.0379 | - | - | 0.0274 | - | - | 38977 | 0 | 0 |

Beyond 20-24 degrees the `hi` class holds 288, 42, 6, 1 reflections; read it
only to 16-20, where it holds 2212.

| ramp, 0-20 degrees | lo | mid | hi |
|---|---|---|---|
| `eps1` | 1.18x | 1.77x | **2.10x** |
| `eps2` | 1.00x | 1.73x | **1.77x** |
| `eps3` (§8.5b, 0-36) | 1.91x | **1.16x** | 1.59x |

**Stratification removes the `eps3` ramp and sharpens the `eps1`/`eps2`
ramps.** They do not merely survive: they are *steepest in the strong class*,
2.10x and 1.77x where the weak class reads 1.18x and 1.00x. The weak class is
flattest because its noise floor -- 0.020 at low 2theta against the strong
class's 0.0114 -- swamps the real variation, which is the same noise effect
§8.5b found, acting here to *hide* a ramp rather than manufacture one.

**So §8.2 was right about `eps1`/`eps2` and §8.4 item 3 stands**, on stronger
evidence than it had: the in-plane widths are genuinely not
reflection-invariant on this detector, and **Stage D (retiring
`PROFILE WIDTHNORM`) is not available.** The radial transform is doing work
that `eps`-space does not subsume.

**The contrast is worth more than either result alone.** Same estimator, same
population, same classes, same run: it dissolves one ramp and sharpens two
others. That is evidence the probe discriminates rather than imposing
flatness or imposing slope -- which neither §8.5b nor §8.2 could establish on
its own.

One asymmetry worth recording for whoever builds Stage C: in the strong class
`eps1` (tangential) ramps 2.10x against `eps2` (radial) at 1.77x, and `eps1`
overtakes `eps2` beyond 16-20 degrees having started below it. A single
isotropic in-plane width will not fit both.

#### A limit the data imposes, not the diagnostic

The strong classes run out exactly where the question is. By 24-28 degrees
there are no `hi` reflections at all, and by 36-40 none above `mid` either:
at 1.3 A on this crystal **the outer shells are the weak population**. So
beyond ~28 degrees the ramp cannot be separated from noise by stratification,
however the classes are drawn -- no choice of boundaries creates strong
reflections that do not exist.

What stratification can settle is the inner-to-mid range where all three
classes coexist, and whether the within-class ramps are flat there. If they
are, the pooled ramps of §8.2 and §8.5 are largely mix effects, and `eps3` is
**flatter** than either section currently claims -- which would be a result in
the transform's favour, not against it.

A second confound stays untested: the gate inherits `ibad == 0` from the
profile log, so a tail slice that picks up a quality flag drops out --
truncating the rocking curve in the same direction as the original gate bug
of §8.2.

**Settled:** `sigma(eps3)` flat to **1.16x across 0-36 degrees** at fixed
I/sigma; the inverted `SIGMA_PHI` tile pattern; 3.38x -> 1.81x tile spread;
and a rotation-direction prediction offset that is **flat at 0.0248 degrees
(0.18 frames)**, not ramping.
**Withdrawn (§8.5b):** the 60/40 partition, the ~0.8-frame offset, and §8.3's
geometry hypothesis -- the pooled ramps were population mix, not physics.
**Confirmed (§8.5c):** §8.2's `eps1`/`eps2` ramps and the §8.4 item 3
conclusion that rests on them -- stratified, they sharpen to 2.10x and 1.77x
in the strong class, so Stage D stays unavailable.
**Unreachable on this data:** any statement about 2theta beyond ~36 degrees at
fixed I/sigma, because no strong reflections exist there to hold fixed.

## 9. Stage C: rejected, and the premise it rested on was never tested

Built as `PROFILE EPS3 ON [nslabs] [width_deg]`, default OFF: the learned
profile is split into slabs along `eps3 = zeta * (phi_mid - phi_calc)`, so a
slice is fitted with the shape belonging to its own point on the rocking
curve instead of a shape pooled over the whole sweep. Slot *selection* is
unchanged -- the slab is a refinement inside the slot already chosen -- so a
thin slab or an out-of-range slice falls back to exactly the pre-Stage-C
profile.

**Not the design in §2.3.** That promised one global 3D profile with no
tiling, which §8.5c rules out: `eps1`/`eps2` ramp 2.10x and 1.77x even at
fixed I/sigma, and §7 forbids fitting per-2theta widths in `eps`-space. Only
the rotation direction was treated this way.

### 9.1 Paired four-set Rfree

Both sweeps from one binary, 2400 frames, `preds` and `integrated` identical
(8,899,156 / 1,452,871) -- so the two sets differ in exactly one column on
exactly the same reflections.

| | off | on | delta | sigma | worse |
|---|---|---|---|---|---|
| 1.30 A | 0.1879 | 0.1883 | +0.0004 | **5.0** | 4/4 |
| 1.50 A | 0.1765 | 0.1769 | +0.0004 | **4.4** | 4/4 |
| native-sum control | 0.1929 | 0.1929 | 0.0000 | 0.0 | 0/4 |

Worse in every free set at both cutoffs. The control is identical to four
decimal places in all four sets, and Aimless reports the summation Rmeas
bit-identical (0.1718 / 0.0481 / 2.0579 on and off), so containment holds:
Stage C touched the profile column and nothing else.

### 9.2 Where it hurt, and why that is informative

| Rmeas, profile intensities | off | on | |
|---|---|---|---|
| all | 0.2097 | 0.2153 | +2.7% |
| inner 58.0-7.07 A | 0.1665 | **0.1782** | **+7.0%** |
| outer 1.32-1.30 A | 1.7268 | 1.7441 | +1.0% |

**The damage is largest at the inner shells**, where learners are most
plentiful. That settles the ambiguity flagged before the run: this is not a
null result caused by the fallback swallowing the slabs in starved shells.
The slabs were reached, and they made the fit worse where the statistics to
support them are best.

### 9.3 The real mistake

**§8.5b's flat `sigma(eps3)` was never evidence for Stage C, and this plan
treated it as the headline that motivated it.**

The probe measured the *width* in `eps3`, pooled over the rocking curve.
Stage C models something different: the 2D *shape varying along* that curve.
A flat width says the rocking extent is reflection-invariant -- it says
nothing whatever about whether the in-plane footprint changes between the
leading edge of the curve and its centre. **The probe never tested the
premise Stage C was built on**, and the Stage B.2 commit message asserting
that `eps3` flatness motivated Stage C overstated what had been measured.

Two mechanisms were proposed here, and **§9.5 refutes the first and makes
the second unnecessary**. They are kept for the record:

1. **There is no shape variation along the curve to capture**, so slabbing
   only fragments a coherent learner population and adds variance. Against
   this: the damage should then scale with noise and be worst where learners
   are *fewest*, which is the outer shells, and it is not.
2. **`zeta` is ill-conditioned at low 2theta.** As `S -> s0` the cross
   product `S x s0` vanishes, so `e1` -- and with it `zeta = |m2 . e1|` -- is
   numerically poorly determined exactly where the inner shells live. `eps3`
   would then misassign slices to slabs more or less arbitrarily there,
   splitting one good population into five bad ones. This matches the
   signature, and the predictor's own `min_zeta = 0.05` guard exists because
   of the same instability.

**The discriminating test** is `sigma(eps1)` and `sigma(eps2)` as a function
of the `eps3` slab, one more aggregation key on the §8.5c machinery. It was
run; see §9.5.

### 9.4 Status

`PROFILE EPS3` ships default OFF, with `EPS3 ON 1` verified byte-identical to
OFF and a unit test covering the reduction, the fallback, and the summation
column's invariance. It is kept rather than reverted because the measurement
cost most of the work and the keyword is what lets the §9.3 test re-use it.

Standing after Stages A-C: the `eps3` **coordinate** is well founded
(§8.5b), the `eps3` **slab profile** is not (§9.1), the in-plane directions
are not reflection-invariant at all (§8.5c), and Stage D stays unavailable.
The remaining case for Lever 4 rests on the in-plane 0.32 -> 0.98 px
residual, measured independently of this probe.

## 9.5 The discriminating test: there *is* shape variation, and it is in `eps1` only

`sigma(eps1)` and `sigma(eps2)` accumulated against which `eps3` slab the
slice falls in, classed by the **slice's own** I/sigma -- a tail slice holds
only `fraction` of its reflection and is weaker by construction, so outer
slabs are systematically noisier, and classing by the parent reflection would
leave exactly the noise-inflates-a-second-moment confound that already cost
two retractions in §8.5. Full sweep, 2400 frames; slab width 0.05 degrees,
matching `PROFILE EPS3`'s default.

| slice I/sigma 8-25 | -2 | -1 | +0 | +1 | +2 |
|---|---|---|---|---|---|
| `sigma(eps1)` | 0.0197 | 0.0171 | **0.0157** | 0.0171 | 0.0204 |
| `sigma(eps2)` | 0.0175 | 0.0178 | 0.0181 | 0.0183 | 0.0192 |
| mean 2theta | 13.52 | 14.95 | 15.37 | 14.85 | 13.40 |
| slices | 15166 | 43222 | 55642 | 41914 | 15821 |

| wing / centre | lo (<8) | mid (8-25) | hi (>=25) |
|---|---|---|---|
| `eps1` | **1.44** | **1.28** | **1.16** |
| `eps2` | 1.06 | 1.01 | 0.90 |

### What it says

1. **`eps1` genuinely varies along the rocking curve.** Narrowest at the
   curve centre, broader in both wings, by 16-44% depending on class. The
   two wings agree to 2-3% in the lo and mid classes, so it is a symmetric
   function of position on the curve, which is what a real effect should look
   like and what an indexing or origin error would not.
2. **`eps2` does not** -- wing/centre 1.06, 1.01, 0.90, with no consistent
   sign. The variation is tangential, not radial.
3. **The 2theta composition works *against* the finding.** The centre slabs
   carry the *highest* mean 2theta (15.37 against 13.5 in the wings) and
   §8.5c shows `eps1` growing with 2theta, so composition alone would make
   the centre slab the broadest. It is the narrowest. The true effect is
   larger than the table shows.
4. **The 12-frame asymmetry was noise.** The shakedown read the mid class as
   a monotone rise (0.0186, 0.0185, 0.0174, 0.0213, 0.0233), which suggested
   the slabs were centred half a slab off the true curve centre -- plausible,
   since §8.5b measured the prediction offset at 0.025 degrees, exactly half a
   slab width. The sweep is a clean symmetric V, so **that hypothesis is
   withdrawn**: the slab origin is not misplaced.

### So §9.3 mechanism 1 is refuted and mechanism 2 is not needed

Stage C had real signal to model. The reason it still lost at 5.0 sigma is a
**signal-against-variance trade, and the table predicts its sign**:

- the signal is **modest and confined to one axis** -- `eps1` only, 1.16-1.44
  wing/centre -- while slabbing dilutes the learners behind the *whole* 2D
  profile fivefold, so most of the cost buys nothing;
- the signal is **smallest where PL did the most damage**. The `hi` class,
  which sits at mean 2theta 7-11 degrees, has the smallest variation (1.16),
  and §9.2 found the profile R-meas degradation worst at the inner shells
  (+7.0% against +1.0% outer). Least to gain, same cost to pay.

That is a complete account of the §9.2 signature without invoking `zeta`
conditioning at all. `zeta` may still be ill-conditioned near the beam -- the
predictor's `min_zeta` guard exists for it -- but it is not needed to explain
Stage C's loss and this test gives no evidence for it either way.

### What would be worth trying instead

**Model the broadening parametrically rather than by splitting learners.**
The measured effect is one monotone function -- tangential width growing with
`|eps3|`, by about 30% at +-2 slabs -- which is one or two parameters, against
a fivefold learner dilution for the same information. That keeps the whole
learner population behind one shape and stretches it along `eps1` by
`f(|eps3|)`, exactly as `PROFILE WIDTHNORM` stretches radially by a measured
`sigma` curve.

It is a well-posed follow-up, and it is **not** a recommendation. §9.2's
effect is 2.7% on profile R-meas overall; the parametric version would
recover at most the part of that attributable to shape mismatch along the
curve, against a lever (`GAPFIT`) that bought 1.3-1.6 sigma and was still
judged below the bar. Before building it, the honest comparison is against
Lever 4 of the paired plan, whose in-plane 0.32 -> 0.98 px residual is a
larger and independently measured defect.
