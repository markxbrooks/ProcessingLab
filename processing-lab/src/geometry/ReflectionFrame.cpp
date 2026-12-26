#include "mosflm/geometry/ReflectionFrame.hpp"

namespace mosflm {

ReflectionFrame reflection_frame(
    const DetectorGeometry& det,
    const Eigen::Vector3d& axis,
    double x_mm,
    double y_mm
) {
    ReflectionFrame f;
    const double lambda = det.wavelength_A;
    Eigen::Vector3d s_hat = Eigen::Vector3d::Zero();
    if (lambda <= 0.0 || !det.detector_mm_to_lab(x_mm, y_mm, s_hat)) {
        return f;
    }
    const Eigen::Vector3d s0(0.0, 0.0, 1.0 / lambda);
    f.s = s_hat / lambda;
    const Eigen::Vector3d c1 = f.s.cross(s0);
    const double c1n = c1.norm();
    if (c1n < 1e-12) {
        return f;  // along the beam: the frame is undefined
    }
    f.e1 = c1 / c1n;
    const Eigen::Vector3d c2 = f.s.cross(f.e1);
    const double c2n = c2.norm();
    if (c2n < 1e-12) {
        return f;
    }
    f.e2 = c2 / c2n;
    const Eigen::Vector3d c3 = f.s + s0;
    const double c3n = c3.norm();
    if (c3n < 1e-12) {
        return f;
    }
    f.e3 = c3 / c3n;
    // Unit e1: without the normalisation zeta carries an extra sin(2theta)
    // and low-resolution widths come out ~10x too wide (ReflectionPredictor).
    f.zeta = std::fabs(axis.dot(f.e1));
    f.ok = true;
    return f;
}

}  // namespace mosflm
