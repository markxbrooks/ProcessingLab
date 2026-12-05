#include "mosflm/geometry/LabFrame.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>
#include <vector>

namespace mosflm {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRad = kPi / 180.0;

}  // namespace

Eigen::Matrix3d rotation_about_axis_deg(
    const Eigen::Vector3d& axis,
    double phi_deg
) {
    Eigen::Vector3d n = axis;
    const double nrm = n.norm();
    if (nrm > 1e-15) {
        n /= nrm;
    } else {
        n = Eigen::Vector3d(1.0, 0.0, 0.0);
    }
    return Eigen::AngleAxisd(phi_deg * kRad, n).toRotationMatrix();
}

std::vector<double> ewald_phi_solutions_about_axis_deg(
    const Eigen::Vector3d& q0,
    double wavelength_A,
    const Eigen::Vector3d& axis
) {
    std::vector<double> out;
    if (!(wavelength_A > 0.0)) {
        return out;
    }
    Eigen::Vector3d n = axis;
    const double nrm = n.norm();
    if (nrm > 1e-15) {
        n /= nrm;
    } else {
        n = Eigen::Vector3d(1.0, 0.0, 0.0);
    }
    const double q2 = q0.squaredNorm();
    double A = 0.0;
    double B = 0.0;
    double rhs = 0.0;
    // Fast path: rotation about +X matches the historical solver.
    if (std::fabs(n.y()) < 1e-15 && std::fabs(n.z()) < 1e-15 && n.x() > 0.0) {
        A = q0.z();
        B = q0.y();
        rhs = -0.5 * wavelength_A * q2;
    } else {
        const Eigen::Vector3d s0(0.0, 0.0, 1.0 / wavelength_A);
        const double nds = s0.dot(n);
        const double ndq = n.dot(q0);
        A = s0.dot(q0) - nds * ndq;
        B = s0.dot(n.cross(q0));
        rhs = -0.5 * q2 - nds * ndq;
    }
    const double amp = std::hypot(A, B);
    if (amp < 1e-15) {
        return out;
    }
    if (std::fabs(rhs) > amp + 1e-12) {
        return out;
    }
    const double alpha = std::atan2(B, A);
    const double delta = std::acos(std::clamp(rhs / amp, -1.0, 1.0));
    const double phi1 = (alpha + delta) / kRad;
    const double phi2 = (alpha - delta) / kRad;
    out.push_back(phi1);
    if (std::fabs(delta) > 1e-9) {
        out.push_back(phi2);
    }
    for (double& p : out) {
        while (p > 180.0) {
            p -= 360.0;
        }
        while (p <= -180.0) {
            p += 360.0;
        }
    }
    return out;
}

Eigen::Matrix3d mosflm_lab_to_cpp() {
    Eigen::Matrix3d R;
    // Columns: images of MOSFLM e_x, e_y, e_z in the C++ lab frame.
    // +X (beam / photon travel) → +Z, +Y → −Y, +Z (spindle) → +X.
    R << 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0;
    return R;
}

Eigen::Matrix3d mosflm_amat_to_cpp_ub(
    const Eigen::Matrix3d& A_mosflm,
    double wavelength_A
) {
    if (wavelength_A <= 0.0) {
        return mosflm_lab_to_cpp() * A_mosflm;
    }
    return mosflm_lab_to_cpp() * (A_mosflm / wavelength_A);
}

Eigen::Matrix3d cpp_ub_to_mosflm_amat(
    const Eigen::Matrix3d& ub_cpp,
    double wavelength_A
) {
    const Eigen::Matrix3d Rinv = mosflm_lab_to_cpp().inverse();
    if (wavelength_A <= 0.0) {
        return Rinv * ub_cpp;
    }
    return Rinv * ub_cpp * wavelength_A;
}

Eigen::Matrix3d dps_xyz_to_cpp_lab(bool invertx) {
    Eigen::Matrix3d Q;
    if (invertx) {
        Q << 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    } else {
        Q << 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    }
    return Q;
}

double ccom_from_spt_omega(double omega_deg, bool invertx) {
    double c = invertx ? -omega_deg : (omega_deg + 180.0);
    while (c < 0.0) {
        c += 360.0;
    }
    while (c >= 360.0) {
        c -= 360.0;
    }
    return (std::fabs(c) < 1e-12) ? 0.0 : c;  // no "-0" in logs
}

Eigen::Matrix3d xyz_reciprocal_to_mosflm_amat(
    const Eigen::Matrix3d& om_t_xyz,
    double wavelength_A,
    bool invertx
) {
    return cpp_ub_to_mosflm_amat(
        dps_xyz_to_cpp_lab(invertx) * om_t_xyz, wavelength_A
    );
}

Eigen::Matrix3d mosflm_amat_to_xyz_reciprocal(
    const Eigen::Matrix3d& A_mosflm,
    double wavelength_A,
    bool invertx
) {
    return dps_xyz_to_cpp_lab(invertx).inverse() *
           mosflm_amat_to_cpp_ub(A_mosflm, wavelength_A);
}

void cpp_mm_to_mosflm_xdet(
    double x_mm,
    double y_mm,
    double beam_x_mm,
    double beam_y_mm,
    double pixel_size_x_mm,
    double pixel_size_y_mm,
    double& xdet_px,
    double& ydet_px
) {
    // XG ↔ +y_mm, YG ↔ +x_mm (see LabFrame.hpp).
    xdet_px = beam_x_mm / pixel_size_x_mm + y_mm / pixel_size_x_mm;
    ydet_px = beam_y_mm / pixel_size_y_mm + x_mm / pixel_size_y_mm;
}

void cpp_mm_to_mosflm_xdet_yscale(
    double x_mm,
    double y_mm,
    double beam_x_mm,
    double beam_y_mm,
    double pixel_size_x_mm,
    double pixel_size_y_mm,
    double yscale,
    double& xdet_px,
    double& ydet_px
) {
    const double py =
        (std::fabs(yscale) > 1e-15) ? (pixel_size_y_mm / yscale)
                                    : pixel_size_y_mm;
    cpp_mm_to_mosflm_xdet(
        x_mm, y_mm, beam_x_mm, beam_y_mm, pixel_size_x_mm, py, xdet_px, ydet_px
    );
}

}  // namespace mosflm
