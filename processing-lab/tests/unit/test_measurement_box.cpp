/**
 * MEAS-style measurement box: peak/bg rim, tilted plane, overlap flag.
 */

#include <algorithm>
#include "mosflm/diffraction/MeasurementBox.hpp"
#include "mosflm/diffraction/ReflectionPredictor.hpp"
#include "test_util.hpp"

#include <cmath>
#include <iostream>
#include <cstdint>
#include <utility>
#include <vector>

using mosflm::DetectorGeometry;
using mosflm::diffraction::IntegrationRequest;
using mosflm::diffraction::IntegrationSettings;
using mosflm::diffraction::MeasIntegrator;
using mosflm::diffraction::MeasurementBoxSettings;
using mosflm::diffraction::PredictedReflection;
using mosflm::diffraction::fit_background_plane;
using mosflm::diffraction::poisson_upper_limit;
using mosflm::image::DiffractionImage;

int main() {
    DiffractionImage image;
    image.metadata.width = 64;
    image.metadata.height = 64;
    image.metadata.pixel_size_x_mm = 0.1;
    image.metadata.pixel_size_y_mm = 0.1;
    image.pixels.assign(64u * 64u, 100);

    // Two peaks 4 px apart (will overlap with sep=0.5 mm → 5 px).
    auto plant = [&](int col, int row, std::int32_t v) {
        for (int dr = -1; dr <= 1; ++dr) {
            for (int dc = -1; dc <= 1; ++dc) {
                const int c = col + dc;
                const int r = row + dr;
                image.pixels[static_cast<std::size_t>(r) * 64u +
                             static_cast<std::size_t>(c)] = v;
            }
        }
    };
    plant(20, 20, 500);
    plant(24, 20, 500);

    DetectorGeometry det;
    det.nfast = 64;
    det.nslow = 64;
    det.pixel_size_x_mm = 0.1;
    det.pixel_size_y_mm = 0.1;
    det.distance_mm = 100.0;
    det.wavelength_A = 1.0;

    std::vector<PredictedReflection> preds(2);
    preds[0].h = 1;
    preds[0].k = 0;
    preds[0].l = 0;
    preds[0].x_mm = (20 - 32) * 0.1;
    preds[0].y_mm = (20 - 32) * 0.1;
    preds[1].h = 0;
    preds[1].k = 1;
    preds[1].l = 0;
    preds[1].x_mm = (24 - 32) * 0.1;
    preds[1].y_mm = (20 - 32) * 0.1;

    IntegrationSettings iset;
    iset.box_half_px = 2;
    iset.bg_frame_px = 2;
    MeasurementBoxSettings box;
    box.separation_x_mm = 0.5;  // 5 px
    box.separation_y_mm = 0.5;
    box.peak_half_px = 1;
    box.bg_rim_px = 2;
    box.bg_reject_nsigma = 3.0;
    box.mark_overlaps = true;
    box.integrate_overlaps = true;
    box.use_bg_plane = true;

    const IntegrationRequest ireq{image, det, preds, iset};
    const auto obs = MeasIntegrator{}.integrate(ireq, box);
    CHECK_EQ(static_cast<int>(obs.size()), 2);
    CHECK(obs[0].overlapped);
    CHECK(obs[1].overlapped);
    CHECK(obs[0].ok);
    CHECK(obs[1].ok);
    CHECK(obs[0].intensity > 0.0);
    CHECK(obs[0].sigma > 0.0);
    CHECK(obs[0].npix_bg > 0);

    // Isolated peak should not be overlapped.
    preds.resize(1);
    plant(40, 40, 800);
    preds[0].x_mm = (40 - 32) * 0.1;
    preds[0].y_mm = (40 - 32) * 0.1;
    const IntegrationRequest ireq2{image, det, preds, iset};
    const auto solo = MeasIntegrator{}.integrate(ireq2, box);
    CHECK_EQ(static_cast<int>(solo.size()), 1);
    CHECK(!solo[0].overlapped);
    CHECK(solo[0].ok);
    CHECK(solo[0].intensity > 100.0);

    // Tilted background: OD = 50 + 2*dc + 3*dr outside a clear centre.
    DiffractionImage tilt_img;
    tilt_img.metadata.width = 32;
    tilt_img.metadata.height = 32;
    tilt_img.pixels.assign(32u * 32u, 0);
    for (int r = 0; r < 32; ++r) {
        for (int c = 0; c < 32; ++c) {
            const int dc = c - 16;
            const int dr = r - 16;
            tilt_img.pixels[static_cast<std::size_t>(r) * 32u +
                            static_cast<std::size_t>(c)] =
                static_cast<std::int32_t>(50 + 2 * dc + 3 * dr);
        }
    }
    // Bright peak so rim-only fit still sees the plane.
    for (int dr = -1; dr <= 1; ++dr) {
        for (int dc = -1; dc <= 1; ++dc) {
            tilt_img.pixels[static_cast<std::size_t>(16 + dr) * 32u +
                            static_cast<std::size_t>(16 + dc)] = 500;
        }
    }
    const std::vector<int> empty;
    const auto plane =
        fit_background_plane(tilt_img, 16, 16, 1, 4, empty, empty, 0.0);
    CHECK(plane.ok);
    CHECK_CLOSE(plane.a, 2.0, 1e-6);
    CHECK_CLOSE(plane.b, 3.0, 1e-6);
    CHECK_CLOSE(plane.c, 50.0, 1e-6);
    CHECK_CLOSE(plane.rms, 0.0, 1e-6);  // MOSFLM RMSBG: exact plane

    // Poisson upper limit: λ = 0.1 keeps 0–2 counts, rejects ≥ 3.
    CHECK_CLOSE(poisson_upper_limit(0.1, 3.0), 2.0, 1e-12);
    CHECK_CLOSE(poisson_upper_limit(400.0, 3.0), 460.0, 1e-9);
    CHECK(poisson_upper_limit(20.0, 3.0) >= 20.0 + 3.0 * std::sqrt(20.0) - 1.0);

    // Sparse photon-counting rim (≈10% of pixels hold 1 count): the clipped
    // plane must keep the 1-count pixels, not collapse to c = 0.
    DiffractionImage sparse;
    sparse.metadata.width = 32;
    sparse.metadata.height = 32;
    sparse.pixels.assign(32u * 32u, 0);
    for (std::size_t i = 0; i < sparse.pixels.size(); i += 10) {
        sparse.pixels[i] = 1;
    }
    const auto sp_plane =
        fit_background_plane(sparse, 16, 16, 1, 6, empty, empty, 3.0);
    CHECK(sp_plane.ok);
    CHECK_MSG(
        sp_plane.c > 0.05 && sp_plane.c < 0.15,
        "sparse plane c " + mosflm_test::fmt(sp_plane.c)
    );
    CHECK_EQ(sp_plane.n_rejected, 0);
    // 0/1 counts with p ≈ c: RMSBG ≈ √(c(1 − c)), so BGRATIO = RMSBG/√c ≈ 1.
    CHECK_MSG(
        std::fabs(sp_plane.rms / std::sqrt(sp_plane.c * (1.0 - sp_plane.c)) - 1.0) < 0.2,
        "sparse plane rms " + mosflm_test::fmt(sp_plane.rms)
    );

    // Spot extent from the image: a lattice of σ = 2 px Gaussian spots
    // 12 px apart (neighbours inside the averaging window) on flat
    // background. At 20% of the
    // peak the region reaches ±3 px (exp(−9/8) = 0.32, exp(−16/8) = 0.14);
    // neighbours must not join it. Too few strong spots → no estimate.
    {
        DiffractionImage img;
        img.metadata.width = 200;
        img.metadata.height = 200;
        img.pixels.assign(200 * 200, 0);
        std::vector<std::pair<double, double>> centres;
        for (int gy = 20; gy < 180; gy += 12) {
            for (int gx = 20; gx < 180; gx += 12) {
                centres.emplace_back(gx + 0.3, gy - 0.2);
            }
        }
        for (int r = 0; r < 200; ++r) {
            for (int c = 0; c < 200; ++c) {
                double v = 50.0;
                for (const auto& [x, y] : centres) {
                    const double d2 = (c - x) * (c - x) + (r - y) * (r - y);
                    if (d2 < 100.0) {
                        v += 2000.0 * std::exp(-d2 / 8.0);
                    }
                }
                img.pixels[static_cast<std::size_t>(r) * 200 + c] =
                    static_cast<std::int32_t>(std::lround(v));
            }
        }
        const auto ext = mosflm::diffraction::estimate_spot_extent(img, centres, 12);
        CHECK(ext.has_value());
        if (ext) {
            CHECK_EQ(ext->half_x, 3);
            CHECK_EQ(ext->half_y, 3);
            CHECK(ext->n_spots >= 100u);
            // σ = 2 px, measured over the ≥20% core (truncation gives 1.54):
            // box ±(⌈2σ̄⌉ + 1) = ±4–5. Neighbours 12 px away are masked out
            // (Voronoi) so they cannot widen the average.
            CHECK(ext->sigma_x > 1.4 && ext->sigma_x < 1.7);
            CHECK(ext->half_box >= 4 && ext->half_box <= 5);
        }
        const std::vector<std::pair<double, double>> few(centres.begin(), centres.begin() + 5);
        CHECK(!mosflm::diffraction::estimate_spot_extent(img, few, 12).has_value());
    }

    // Aperture correction: spots with tails along the rotation direction
    // that lengthen with distance from the axis (76c1b). The enclosed
    // fraction of a ±4 px box falls with that distance; bins without spots
    // take the nearest measured bin.
    {
        using mosflm::diffraction::RotationAxisLine;
        using mosflm::diffraction::SpotExtentEstimator;
        mosflm::image::DiffractionImage img;
        img.metadata.width = 600;
        img.metadata.height = 420;
        img.pixels.assign(600u * 420u, 2);
        const RotationAxisLine axis{300.0, 200.0, true};  // axis along the fast direction, row 200
        std::vector<std::pair<double, double>> centres;
        for (const int dist : {10, 60, 125, 180}) {  // bins 0, 1, 3, 4 of 6 (36.7 px each)
            const double tail = 1.0 + dist / 30.0;  // tail decay length (px) along the rows
            for (int k = 0; k < 24; ++k) {
                const int col = 30 + 22 * k;
                const int row = 200 + (k % 2 == 0 ? dist : -dist);
                centres.emplace_back(col, row);
                for (int dr = -12; dr <= 12; ++dr) {
                    for (int dc = -12; dc <= 12; ++dc) {
                        const double core = 3000.0 * std::exp(-0.5 * (dc * dc + dr * dr));
                        const double t = dc == 0 ? 150.0 * std::exp(-std::abs(dr) / tail) : 0.0;
                        img.pixels[static_cast<std::size_t>(row + dr) * 600u + static_cast<std::size_t>(col + dc)] +=
                            static_cast<std::int32_t>(core + t);
                    }
                }
            }
        }
        SpotExtentEstimator est;
        est.set_axis(axis, 600, 420);
        est.add(img, centres);
        const auto ap = est.aperture(4);
        CHECK(ap.has_value());
        if (ap) {
            CHECK_EQ(static_cast<int>(ap->fraction.size()), 6);
            CHECK_EQ(ap->n_bins_y, 1);
            CHECK(ap->fraction[0] > ap->fraction[1] && ap->fraction[1] > ap->fraction[3] &&
                  ap->fraction[3] > ap->fraction[4]);
            CHECK(ap->fraction[0] < 1.0 && ap->fraction[4] > 0.3);
            // Empty bins take the nearest measured one (not the overall mean).
            CHECK_CLOSE(ap->fraction[2], ap->fraction[1], 1e-12);
            CHECK_CLOSE(ap->fraction[5], ap->fraction[4], 1e-12);
            // Interpolated between bin centres, constant beyond the outer ones.
            CHECK_CLOSE(ap->at(300.0, 200.0), ap->fraction[0], 1e-12);
            const double mid = ap->at(300.0, 200.0 + 1.0 * ap->max_distance / 6.0);
            CHECK(mid <= ap->fraction[0] && mid >= ap->fraction[1]);
            CHECK_CLOSE(axis.distance(10.0, 150.0), 50.0, 1e-12);
        }
        // DIVBOX: unsampled tiles are filled along the divergence gradient
        // |r|^2/D instead of copying the nearest measured tile flat. Spots are
        // confined to the centre tile so the other eight go unsampled. A
        // 20 mm distance is used because a 600x420 px panel at a realistic
        // 200 mm subtends too little 2theta for the gradient to move a
        // rounded pixel count -- the test is of the scaling, not a geometry.
        {
            mosflm::image::DiffractionImage im2;
            im2.metadata.width = 600;
            im2.metadata.height = 420;
            im2.pixels.assign(600u * 420u, 2);
            std::vector<std::pair<double, double>> mid;
            for (int ky = 0; ky < 5; ++ky) {
                for (int kx = 0; kx < 5; ++kx) {
                    const int col = 264 + 18 * kx;
                    const int row = 174 + 18 * ky;
                    mid.emplace_back(col, row);
                    for (int dr = -8; dr <= 8; ++dr) {
                        for (int dc = -8; dc <= 8; ++dc) {
                            const double v = 4000.0 * std::exp(
                                -0.5 * (dc * dc + dr * dr) / (1.4 * 1.4)
                            );
                            im2.pixels[static_cast<std::size_t>(row + dr) *
                                           600u +
                                       static_cast<std::size_t>(col + dc)] +=
                                static_cast<std::int32_t>(v);
                        }
                    }
                }
            }
            const double bcol = 300.0;
            const double brow = 210.0;

            const auto build = [&](double dist_mm) {
                SpotExtentEstimator e;
                e.set_grid(3, 3, 600, 420);
                e.set_beam_radial(bcol, brow, 8, 250.0);
                if (dist_mm > 0.0) {
                    e.set_divergence_gradient(dist_mm, 0.075);
                }
                e.add(im2, mid);
                return e.half_box_map();
            };

            const auto flat = build(0.0);
            const auto grad = build(20.0);
            CHECK(flat.has_value());
            CHECK(grad.has_value());
            if (flat && grad) {
                CHECK_EQ(static_cast<int>(flat->half_box.size()), 9);
                CHECK_EQ(static_cast<int>(grad->half_box.size()), 9);
                // The measured centre tile is untouched by either fill.
                CHECK_EQ(flat->half_box[4], grad->half_box[4]);
                // Flat fill copies it to every unsampled tile.
                for (std::size_t i = 0; i < 9; ++i) {
                    CHECK_EQ(flat->half_box[i], flat->half_box[4]);
                }
                // The gradient grows the corners and matches |r|^2/D exactly.
                const auto g_of = [&](int ix, int iy) {
                    const double col = (ix + 0.5) * 600.0 / 3.0;
                    const double row = (iy + 0.5) * 420.0 / 3.0;
                    const double r_mm =
                        std::hypot(col - bcol, row - brow) * 0.075;
                    const double ra = std::hypot(20.0, r_mm);
                    return ra * ra / 20.0;
                };
                const double g_ref = g_of(1, 1);
                for (int iy = 0; iy < 3; ++iy) {
                    for (int ix = 0; ix < 3; ++ix) {
                        if (ix == 1 && iy == 1) {
                            continue;
                        }
                        const double want = static_cast<double>(grad->half_box[4]) *
                                            g_of(ix, iy) / g_ref;
                        const int expect = std::clamp(
                            static_cast<int>(std::lround(want)), 2, 14
                        );
                        CHECK_EQ(
                            grad->half_box[static_cast<std::size_t>(iy * 3 + ix)],
                            expect
                        );
                    }
                }
                CHECK(grad->half_box[0] > flat->half_box[0]);
            }
        }

        // 2D detector grid: fractions vary over the surface, not only radially.
        SpotExtentEstimator est2;
        est2.set_axis(axis, 600, 420);
        est2.set_grid(3, 3, 600, 420);
        est2.add(img, centres);
        const auto ap2 = est2.aperture(4);
        CHECK(ap2.has_value());
        if (ap2) {
            CHECK_EQ(ap2->n_bins_x, 3);
            CHECK_EQ(ap2->n_bins_y, 3);
            CHECK_EQ(static_cast<int>(ap2->fraction.size()), 9);
            const double c = ap2->at(300.0, 200.0);
            const double corner = ap2->at(30.0, 30.0);
            CHECK(c > 0.3 && corner > 0.3);
        }
    }

    return mosflm_test::finish("measurement_box");
}
