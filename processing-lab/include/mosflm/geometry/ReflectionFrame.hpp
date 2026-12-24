#pragma once

#include "mosflm/geometry/DetectorGeometry.hpp"

#include <Eigen/Dense>

namespace mosflm {

/**
 * Kabsch's standard reflection coordinate system at the diffraction maximum.
 *
 * ``e1`` is perpendicular to both the incident and diffracted beams, ``e2``
 * completes the plane tangent to the Ewald sphere there, and ``e3`` is the
 * direction the crystal's rotation sweeps the reciprocal-lattice point
 * through that sphere. ``zeta = |m2 . e1|`` is the obliquity factor that
 * turns a rotation in phi into the distance the point actually travels:
 * ``eps3 = zeta * (phi' - phi_calc)``.
 *
 * Measured behaviour on thaumatin (``doc/PL_3D_EWALD_PROFILE_PLAN.md`` §8):
 * the width in ``eps3`` is flat across 2theta and across the detector once
 * the reflection's own I/sigma is held fixed, where the width in phi spans
 * 3.38x tile to tile. The widths in ``eps1``/``eps2`` are *not* flat, so this
 * frame is worth using for the rotation direction and not for the other two.
 */
struct ReflectionFrame {
    Eigen::Vector3d e1{Eigen::Vector3d::Zero()};
    Eigen::Vector3d e2{Eigen::Vector3d::Zero()};
    Eigen::Vector3d e3{Eigen::Vector3d::Zero()};
    /// Diffracted beam at the maximum; ``|s| = 1/lambda``.
    Eigen::Vector3d s{Eigen::Vector3d::Zero()};
    double zeta{0.0};
    bool ok{false};
};

/**
 * Build the frame from a predicted position on the detector.
 *
 * ``x_mm``/``y_mm`` must be in the same beam-relative frame
 * ``DetectorGeometry::lab_to_detector_mm`` produced them in, so that
 * ``detector_mm_to_lab`` inverts them exactly whatever ``det.beam_*`` holds.
 * ``axis`` is the unit spindle. Returns ``ok == false`` for a degenerate
 * geometry or a ray along the beam, where the frame is undefined.
 */
[[nodiscard]] ReflectionFrame reflection_frame(
    const DetectorGeometry& det,
    const Eigen::Vector3d& axis,
    double x_mm,
    double y_mm
);

}  // namespace mosflm
