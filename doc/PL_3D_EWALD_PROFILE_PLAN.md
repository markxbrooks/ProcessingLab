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
