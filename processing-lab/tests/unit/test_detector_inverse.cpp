/**
 * Round trip DetectorGeometry::lab_to_detector_mm <-> detector_to_lab.
 *
 * Stage A of doc/PL_3D_EWALD_PROFILE_PLAN.md: mapping detector pixels onto the
 * Ewald sphere needs the exact inverse of the forward projection, including
 * tilt, twist, CCOM, YSCALE and XTOFRA, in both MMTOPX branches.
 */
#include "mosflm/geometry/DetectorGeometry.hpp"
#include "test_util.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

mosflm::DetectorGeometry base_geometry() {
    mosflm::DetectorGeometry g;
    g.distance_mm = 199.961;
    g.beam_x_mm = 161.21;
    g.beam_y_mm = 168.10;
    g.pixel_size_x_mm = 0.075;
    g.pixel_size_y_mm = 0.075;
    g.nfast = 4148;
    g.nslow = 4362;
    g.wavelength_A = 0.9795;
    return g;
}

/// Forward from pixels, then back, then forward again; compare in pixels.
void round_trip(const mosflm::DetectorGeometry& g, const std::string& tag) {
    // Sample the whole panel, corners included, in both axes.
    const std::vector<double> fracs = {0.02, 0.17, 0.33, 0.5, 0.71, 0.88, 0.99};
    double worst = 0.0;
    int tested = 0;
    for (double fx : fracs) {
        for (double fy : fracs) {
            const double xf = fx * static_cast<double>(g.nfast);
            const double yf = fy * static_cast<double>(g.nslow);
            double x_mm = 0.0;
            double y_mm = 0.0;
            g.pixel_to_mm(xf, yf, x_mm, y_mm);

            Eigen::Vector3d s_hat = Eigen::Vector3d::Zero();
            const bool back = g.detector_to_lab(xf, yf, s_hat);
            CHECK_MSG(back, tag + " detector_to_lab failed");
            if (!back) {
                continue;
            }
            CHECK_CLOSE(s_hat.norm(), 1.0, 1e-12);
            CHECK_MSG(s_hat.z() > 0.0, tag + " ray must travel downstream");

            double fx_mm = 0.0;
            double fy_mm = 0.0;
            const bool fwd = g.lab_to_detector_mm(s_hat, fx_mm, fy_mm);
            CHECK_MSG(fwd, tag + " lab_to_detector_mm failed");
            if (!fwd) {
                continue;
            }
            double xf2 = 0.0;
            double yf2 = 0.0;
            g.mm_to_pixel(fx_mm, fy_mm, xf2, yf2);

            const double dx = std::fabs(xf2 - xf);
            const double dy = std::fabs(yf2 - yf);
            worst = std::max(worst, std::max(dx, dy));
            ++tested;
            CHECK_CLOSE(xf2, xf, 1.0e-3);
            CHECK_CLOSE(yf2, yf, 1.0e-3);
        }
    }
    CHECK_MSG(
        tested == static_cast<int>(fracs.size() * fracs.size()),
        tag + " not every sample round-tripped"
    );
    CHECK_MSG(worst < 0.01, tag + " worst round trip " + mosflm_test::fmt(worst) + " px");
    std::cout << "  " << tag << ": worst " << worst << " px over " << tested
              << " points\n";
}

}  // namespace

int main() {
    // 1. Ideal detector: the inverse must be exact, not merely close.
    round_trip(base_geometry(), "ideal");

    // 2. Old MMTOPX branch with PL's refined thaumatin tilt/twist. This is the
    //    default branch, and the one the quadratic root solves.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.tilt_mrad = 9.3;
        g.twist_mrad = -8.6;
        g.xtofra = 1.00042;
        round_trip(g, "mmtopx tilt/twist");
    }

    // 3. Old MMTOPX with CCOM and YSCALE on top, so the rotation and the
    //    anisotropic pitch are both inverted.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.tilt_mrad = 9.3;
        g.twist_mrad = -8.6;
        g.xtofra = 1.00042;
        g.ccom_deg = 0.37;
        g.yscale = 0.9987;
        round_trip(g, "mmtopx + ccom + yscale");
    }

    // 4. Exaggerated tilt/twist: the quadratic's discriminant and root choice
    //    must still pick the forward branch far from the beam centre.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.tilt_mrad = 120.0;
        g.twist_mrad = -95.0;
        g.ccom_deg = -2.5;
        round_trip(g, "mmtopx exaggerated");
    }

    // 5. ROTMAT2 / NEWT branch: the ray-plane scale, closed on k.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.use_rotmat2 = true;
        g.tilt_mrad = 9.3;
        g.twist_mrad = -8.6;
        round_trip(g, "rotmat2 tilt/twist");
    }

    // 6. ROTMAT2 with CCOM, YSCALE and a large tilt.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.use_rotmat2 = true;
        g.tilt_mrad = 85.0;
        g.twist_mrad = 60.0;
        g.ccom_deg = 1.9;
        g.yscale = 1.0031;
        round_trip(g, "rotmat2 + ccom + yscale");
    }

    // 7. The inverse must agree with elementary geometry on an ideal,
    //    untilted detector: two_theta from the recovered ray equals the
    //    two_theta the forward helper reports for the same point.
    {
        const mosflm::DetectorGeometry g = base_geometry();
        const double xf = 0.8 * static_cast<double>(g.nfast);
        const double yf = 0.3 * static_cast<double>(g.nslow);
        double x_mm = 0.0;
        double y_mm = 0.0;
        g.pixel_to_mm(xf, yf, x_mm, y_mm);
        Eigen::Vector3d s_hat = Eigen::Vector3d::Zero();
        CHECK(g.detector_to_lab(xf, yf, s_hat));
        const double tt_ray =
            std::acos(std::min(1.0, s_hat.z())) * 180.0 / 3.14159265358979323846;
        CHECK_CLOSE(tt_ray, g.two_theta_deg(x_mm, y_mm), 1.0e-9);
    }

    // 8. pixel_to_mm is the exact inverse of mm_to_pixel under YSCALE.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.yscale = 0.9987;
        double x_mm = 0.0;
        double y_mm = 0.0;
        g.pixel_to_mm(1234.5, 2345.75, x_mm, y_mm);
        double xf = 0.0;
        double yf = 0.0;
        g.mm_to_pixel(x_mm, y_mm, xf, yf);
        CHECK_CLOSE(xf, 1234.5, 1.0e-9);
        CHECK_CLOSE(yf, 2345.75, 1.0e-9);
    }

    // 9. Degenerate geometry is rejected rather than returning a garbage ray.
    {
        mosflm::DetectorGeometry g = base_geometry();
        g.distance_mm = 0.0;
        Eigen::Vector3d s_hat = Eigen::Vector3d::Zero();
        CHECK(!g.detector_to_lab(100.0, 100.0, s_hat));
    }

    return mosflm_test::finish("detector_inverse");
}
