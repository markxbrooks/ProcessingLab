/**
 * ProcessingLab ORGX/ORGY = beam_mm / pixel_mm, matching XDS.INP when BEAM
 * is shared. The historical ~21×24 px “offset” was confusion with the
 * PROCESS detector margin (24 px), not a beam-centre bug — cell/prediction
 * RMS stays ~0.45–0.55 px with this mapping.
 */

#include "mosflm/geometry/LabFrame.hpp"
#include "test_util.hpp"

#include <cmath>

int main() {
    // Thaumatin CONTROL BEAM / PIXEL vs XDS.INP ORGX/ORGY (same numbers).
    constexpr double beam_x_mm = 166.1111671;
    constexpr double beam_y_mm = 172.9574473;
    constexpr double pixel_mm = 0.075;
    constexpr double xds_orgx = 2214.8155609999999;
    constexpr double xds_orgy = 2306.0992980000001;

    const double pl_orgx = beam_x_mm / pixel_mm;
    const double pl_orgy = beam_y_mm / pixel_mm;
    CHECK_CLOSE(pl_orgx, xds_orgx, 1e-6);
    CHECK_CLOSE(pl_orgy, xds_orgy, 1e-6);

    // At the direct beam, cpp_mm→XDET lands on ORGX/ORGY.
    double xdet = 0.0;
    double ydet = 0.0;
    mosflm::cpp_mm_to_mosflm_xdet(
        0.0, 0.0, beam_x_mm, beam_y_mm, pixel_mm, pixel_mm, xdet, ydet
    );
    CHECK_CLOSE(xdet, pl_orgx, 1e-9);
    CHECK_CLOSE(ydet, pl_orgy, 1e-9);

    // PROCESS REEK margin is 24 px — unrelated to ORGX (document the delta).
    constexpr double kProcessDetectorMarginPx = 24.0;
    CHECK(std::fabs(pl_orgx - (xds_orgx - kProcessDetectorMarginPx)) > 1.0);

    return mosflm_test::finish("orgx_beam_mapping");
}
