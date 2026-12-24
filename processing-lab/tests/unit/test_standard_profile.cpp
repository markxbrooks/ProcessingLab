/**
 * Standard-profile (Rossmann) fit: global + multi-region NMASKS tiling.
 */

#include "mosflm/diffraction/ProfileShoebox.hpp"
#include "mosflm/diffraction/StandardProfile.hpp"
#include "test_util.hpp"

#include <cmath>
#include <filesystem>
#include <memory>
#include <cstdint>
#include <set>
#include <vector>

using mosflm::DetectorGeometry;
using mosflm::diffraction::IntegrationRequest;
using mosflm::diffraction::IntegrationSettings;
using mosflm::diffraction::PredictedReflection;
using mosflm::diffraction::StandardProfileFitter;
using mosflm::diffraction::StandardProfileSettings;
using mosflm::diffraction::ProfileSource;
using mosflm::image::DiffractionImage;

namespace {

void plant_gaussian(
    DiffractionImage& image,
    int c0,
    int r0,
    double sig,
    double amp,
    int radius = 6
) {
    const int w = image.metadata.width;
    const double inv = 1.0 / (2.0 * sig * sig);
    for (int dr = -radius; dr <= radius; ++dr) {
        for (int dc = -radius; dc <= radius; ++dc) {
            const int c = c0 + dc;
            const int r = r0 + dr;
            if (c < 0 || r < 0 || c >= w || r >= image.metadata.height) {
                continue;
            }
            const double weight =
                std::exp(-static_cast<double>(dc * dc + dr * dr) * inv);
            const std::size_t idx =
                static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                static_cast<std::size_t>(c);
            image.pixels[idx] = static_cast<std::int32_t>(
                static_cast<double>(image.pixels[idx]) + amp * weight
            );
        }
    }
}

void plant_elliptical(
    DiffractionImage& image,
    int c0,
    int r0,
    double sig_x,
    double sig_y,
    double amp,
    int radius
) {
    const int w = image.metadata.width;
    for (int dr = -radius; dr <= radius; ++dr) {
        for (int dc = -radius; dc <= radius; ++dc) {
            const int c = c0 + dc;
            const int r = r0 + dr;
            if (c < 0 || r < 0 || c >= w || r >= image.metadata.height) {
                continue;
            }
            const double weight = std::exp(
                -static_cast<double>(dc * dc) / (2.0 * sig_x * sig_x) -
                static_cast<double>(dr * dr) / (2.0 * sig_y * sig_y)
            );
            const std::size_t idx =
                static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                static_cast<std::size_t>(c);
            image.pixels[idx] = static_cast<std::int32_t>(
                static_cast<double>(image.pixels[idx]) + amp * weight
            );
        }
    }
}

}  // namespace

int main() {
    DiffractionImage image;
    image.metadata.width = 64;
    image.metadata.height = 64;
    image.metadata.pixel_size_x_mm = 0.1;
    image.metadata.pixel_size_y_mm = 0.1;
    image.pixels.assign(64u * 64u, 50);

    plant_gaussian(image, 32, 32, 1.5, 400.0);

    DetectorGeometry det;
    det.nfast = 64;
    det.nslow = 64;
    det.pixel_size_x_mm = 0.1;
    det.pixel_size_y_mm = 0.1;
    det.distance_mm = 100.0;
    det.wavelength_A = 1.0;

    std::vector<PredictedReflection> preds;
    auto add = [&](int h, int col, int row) {
        PredictedReflection p;
        p.h = h;
        p.k = 0;
        p.l = 0;
        p.x_mm = (col - 32) * 0.1;
        p.y_mm = (row - 32) * 0.1;
        preds.push_back(p);
    };
    for (int i = 0; i < 10; ++i) {
        add(i + 1, 32, 32);
    }
    add(100, 10, 10);
    add(101, 50, 50);

    IntegrationSettings iset;
    iset.apply_lp = false;
    StandardProfileSettings ps;
    ps.box.separation_x_mm = 1.0;
    ps.box.separation_y_mm = 1.0;
    ps.box.peak_half_px = 3;
    ps.box.bg_rim_px = 2;
    ps.box.mark_overlaps = false;
    ps.learn_min_isigi = 3.0;
    ps.min_learners = 5;
    ps.prefer_profile = true;
    ps.n_bins_x = 1;
    ps.n_bins_y = 1;

    const IntegrationRequest ireq{image, det, preds, iset};
    const auto obs = StandardProfileFitter{}.fit(ireq, ps);
    CHECK(obs.size() >= 10);
    CHECK(obs[0].ok);
    CHECK(obs[0].profile_ok);
    CHECK(obs[0].profile_intensity > 100.0);
    CHECK(obs[0].sigma > 0.0);
    CHECK(obs[0].pkratio < 2.0);
    CHECK(obs[0].profile_gof > 0.0);
    CHECK(obs[0].profile_gof < 5.0);
    CHECK_EQ(obs[0].profile_region, 0);
    // Single-tile fit with enough learners → Local (or Seed if starved).
    CHECK(obs[0].profile_ok);
    CHECK(obs[0].profile_nlearn >= 0);
    CHECK(obs[0].profile_pr3 > 0.0);
    CHECK(obs[0].profile_p_valid > 0.0);
    CHECK(obs[0].profile_pr4_valid > 0.0);
    CHECK(
        obs[0].profile_source == ProfileSource::Local ||
        obs[0].profile_source == ProfileSource::Global ||
        obs[0].profile_source == ProfileSource::Seed
    );

    // Multi-region: two differently shaped peaks in opposite corners.
    DiffractionImage image2;
    image2.metadata = image.metadata;
    image2.pixels.assign(64u * 64u, 50);
    plant_gaussian(image2, 12, 12, 1.2, 500.0);  // sharp
    plant_gaussian(image2, 52, 52, 2.8, 500.0);  // broad

    std::vector<PredictedReflection> preds2;
    auto add2 = [&](int h, int col, int row) {
        PredictedReflection p;
        p.h = h;
        p.k = 0;
        p.l = 0;
        p.x_mm = (col - 32) * 0.1;
        p.y_mm = (row - 32) * 0.1;
        preds2.push_back(p);
    };
    for (int i = 0; i < 10; ++i) {
        add2(i + 1, 12, 12);
    }
    for (int i = 0; i < 10; ++i) {
        add2(i + 101, 52, 52);
    }

    StandardProfileSettings ps2 = ps;
    ps2.n_bins_x = 2;
    ps2.n_bins_y = 2;
    ps2.min_learners = 5;
    const IntegrationRequest ireq2{image2, det, preds2, iset};
    const auto obs2 = StandardProfileFitter{}.fit(ireq2, ps2);
    CHECK_EQ(obs2.size(), 20u);

    std::set<int> regions;
    int n_ok = 0;
    for (const auto& o : obs2) {
        regions.insert(o.profile_region);
        if (o.profile_ok) {
            ++n_ok;
        }
    }
    CHECK(n_ok >= 16);
    // Sharp (first 10) and broad (next 10) land in different 2×2 tiles.
    CHECK(regions.size() >= 2u);
    CHECK(obs2[0].profile_region != obs2[10].profile_region);
    // Instrumentation: every successful fit records a source and volume.
    int n_sourced = 0;
    for (const auto& o : obs2) {
        if (!o.profile_ok) {
            continue;
        }
        CHECK(o.profile_nlearn >= 0);
        CHECK(o.profile_pr3 > 0.0);
        CHECK(o.profile_p_valid > 0.0);
        ++n_sourced;
    }
    CHECK(n_sourced >= 16);

    // Width normalisation: one slot, two spot widths.
    //
    // A slot's learned shape is only valid at the width it was learned at,
    // and beyond ~1.8 Å on thaumatin no slot has enough learners, so those
    // spots are fitted with a shape measured elsewhere. Here one global
    // slot is deliberately starved of sharp learners -- 12 broad spots to
    // one sharp -- so the sharp spot is fitted with a profile ~2.4× too
    // wide. ``I_prf / I_sum`` is then ``2σ_p²/(σ_q² + σ_p²)``, well above
    // 1; with ``width_norm`` the shape is learned in units of each spot's
    // own σ and rescaled back, so neither width is privileged.
    DiffractionImage image3;
    image3.metadata = image.metadata;
    image3.pixels.assign(64u * 64u, 50);
    plant_gaussian(image3, 12, 12, 1.0, 900.0, 8);   // sharp, one learner
    plant_gaussian(image3, 52, 52, 2.4, 900.0, 8);   // broad, twelve

    std::vector<PredictedReflection> preds3;
    auto add3 = [&](int h, int col, int row) {
        PredictedReflection p;
        p.h = h;
        p.k = 0;
        p.l = 0;
        p.x_mm = (col - 32) * 0.1;
        p.y_mm = (row - 32) * 0.1;
        preds3.push_back(p);
    };
    add3(1, 12, 12);
    for (int i = 0; i < 12; ++i) {
        add3(i + 101, 52, 52);
    }

    StandardProfileSettings ps3 = ps;
    ps3.box.peak_half_px = 5;
    ps3.n_bins_x = 1;
    ps3.n_bins_y = 1;
    ps3.min_learners = 3;  // min_fine = 3·S²/4 = 12 at oversample 4
    // σ against beam-centre radius. The beam sits at (32, 32), the sharp
    // spot 28 px out and the broad one 28 px the other way, so the curve has
    // to bracket both: bins of 8 px out of 48, sharp in bin 3, broad in... the
    // same ring. Put the beam in the corner instead, at (4, 4): the sharp
    // spot is then 11 px out and the broad one 68 px.
    mosflm::diffraction::RadialSigmaMap rsm;
    rsm.beam_col = 4.0;
    rsm.beam_row = 4.0;
    rsm.r_max = 96.0;
    rsm.sigma = {1.0, 1.0, 1.7, 2.4, 2.4, 2.4};  // 16 px bins
    rsm.sigma_overall = 1.5;
    ps3.radial_sigma = rsm;

    const IntegrationRequest ireq3{image3, det, preds3, iset};
    ps3.width_norm = false;
    const auto off = StandardProfileFitter{}.fit(ireq3, ps3);
    ps3.width_norm = true;
    const auto on = StandardProfileFitter{}.fit(ireq3, ps3);
    CHECK_EQ(off.size(), 13u);
    CHECK_EQ(on.size(), 13u);
    CHECK(off[0].profile_ok);
    CHECK(on[0].profile_ok);
    CHECK(off[0].summation_intensity > 0.0);
    const double r_off = off[0].profile_intensity / off[0].summation_intensity;
    const double r_on = on[0].profile_intensity / on[0].summation_intensity;
    // The too-broad profile reads the sharp spot 70% high (the algebra says
    // 2·2.4²/(1² + 2.4²) = 1.70; measured 1.698); normalised, within 10%.
    CHECK(r_off > 1.5);
    CHECK(std::fabs(r_on - 1.0) < 0.10);
    CHECK(std::fabs(r_on - 1.0) < std::fabs(r_off - 1.0));
    // Nor is the width the slot was mostly learned at made worse: the one
    // sharp learner in twelve still sharpens the blended shape enough to
    // read the broad spots ~11% low (0.888), against ~6% normalised. What
    // is left is the box: ±5 px holds only 2.1σ of a 2.4 px spot, so the
    // outer normalised cells are populated by the sharp learner alone.
    const double b_off = off[12].profile_intensity / off[12].summation_intensity;
    const double b_on = on[12].profile_intensity / on[12].summation_intensity;
    CHECK(std::fabs(b_on - 1.0) < 0.10);
    CHECK(std::fabs(b_on - 1.0) < std::fabs(b_off - 1.0));

    // Radial frame: one slot, two azimuths, radial elongation.
    //
    // The beam sits at (32, 32). One spot is directly above it and
    // elongated along rows, the other directly left and elongated along
    // columns -- the same shape in each spot's own radial frame, and
    // perpendicular shapes in the lab frame.
    //
    // The populations have to be *lopsided* for this to test anything.
    // With equal numbers the azimuthal average is unbiased for both, and
    // exactly so: `p = (q1 + q2)/2` gives `p·q1 = p·q2 = p·p` by symmetry,
    // so `(p·q_i)/(p·p) = 1` for each spot, not just on average. That is
    // the general identity -- a profile learned from a population is
    // self-unbiased on that population -- and it is why averaging over
    // azimuth is *not* the source of the residual `IPR > I` level
    // (COMPARISON_PLAN §2.6 item 15). So learn twelve spots at one azimuth
    // and fit one at the other, which is the case that does bite: the
    // shared profile is then the wrong shape for the odd spot in the lab
    // frame and the right one in its radial frame.
    DiffractionImage image4;
    image4.metadata = image.metadata;
    image4.pixels.assign(64u * 64u, 50);
    plant_elliptical(image4, 32, 12, 0.9, 1.9, 700.0, 8);  // radial = rows
    plant_elliptical(image4, 12, 32, 1.9, 0.9, 700.0, 8);  // radial = columns
    // Same shape in each spot's own radial frame: (tangential, radial) =
    // (0.9, 1.9) for both.

    std::vector<PredictedReflection> preds4;
    auto add4 = [&](int h, int col, int row) {
        PredictedReflection p;
        p.h = h;
        p.k = 0;
        p.l = 0;
        p.x_mm = (col - 32) * 0.1;
        p.y_mm = (row - 32) * 0.1;
        preds4.push_back(p);
    };
    for (int i = 0; i < 12; ++i) {
        add4(i + 1, 32, 12);
    }
    add4(101, 12, 32);

    StandardProfileSettings ps4 = ps;
    ps4.box.peak_half_px = 5;
    ps4.n_bins_x = 1;
    ps4.n_bins_y = 1;
    ps4.min_learners = 3;  // min_fine = 12 at oversample 4; 14 learners
    const IntegrationRequest ireq4{image4, det, preds4, iset};
    ps4.radial_frame = false;
    const auto lab = StandardProfileFitter{}.fit(ireq4, ps4);
    ps4.radial_frame = true;
    const auto rad = StandardProfileFitter{}.fit(ireq4, ps4);
    CHECK_EQ(lab.size(), 13u);
    CHECK_EQ(rad.size(), 13u);
    CHECK(lab[12].profile_ok);
    CHECK(rad[12].profile_ok);
    CHECK(lab[12].summation_intensity > 0.0);
    // The odd spot out: a profile learned perpendicular to it reads it low
    // -- (q_a·q_b)/(q_a·q_a) = 0.0360/0.0465 = 0.77 for these two shapes.
    const double odd_lab =
        lab[12].profile_intensity / lab[12].summation_intensity;
    const double odd_rad =
        rad[12].profile_intensity / rad[12].summation_intensity;
    CHECK(odd_lab < 0.90);
    CHECK(std::fabs(odd_rad - 1.0) < std::fabs(odd_lab - 1.0));
    // And the twelve that own the slot are not made worse by the rotation.
    const double own_lab = lab[0].profile_intensity / lab[0].summation_intensity;
    const double own_rad = rad[0].profile_intensity / rad[0].summation_intensity;
    CHECK(std::fabs(own_lab - 1.0) < 0.10);
    CHECK(std::fabs(own_rad - 1.0) < 0.10);

    // DEFPIX-untrusted pixels must be excluded from the fit even though
    // their raw value is a perfectly ordinary non-negative count. The fit
    // used to test only ``raw < 0``, which is the hardware mask; MeasIntegrator
    // counts both kinds in ``n_masked``. Invisible while a masked peak pixel
    // omits the whole box upstream, and a live bug as soon as that is relaxed.
    DiffractionImage image5;
    image5.metadata = image.metadata;
    image5.pixels.assign(64u * 64u, 50);
    for (int i = 0; i < 12; ++i) {
        plant_gaussian(image5, 32, 32, 1.5, 600.0);
    }
    // A bright stripe of plausible counts across one side of the peak box,
    // marked untrusted by DEFPIX. Honouring the mask ignores it; the old
    // code adds it to the fit and reads the spot high.
    for (int dr = -3; dr <= 3; ++dr) {
        image5.pixels[static_cast<std::size_t>((32 + dr) * 64 + 35)] = 4000;
    }
    std::vector<PredictedReflection> preds5;
    for (int i = 0; i < 12; ++i) {
        PredictedReflection p;
        p.h = i + 1;
        p.x_mm = 0.0;
        p.y_mm = 0.0;
        preds5.push_back(p);
    }
    StandardProfileSettings ps5;
    ps5.box.separation_x_mm = 1.0;
    ps5.box.separation_y_mm = 1.0;
    ps5.box.peak_half_px = 3;
    ps5.box.bg_rim_px = 2;
    ps5.box.mark_overlaps = false;
    ps5.learn_min_isigi = 3.0;
    ps5.min_learners = 5;
    ps5.prefer_profile = true;
    ps5.n_bins_x = 1;
    ps5.n_bins_y = 1;
    const IntegrationRequest ireq5{image5, det, preds5, iset};
    const auto unmasked = StandardProfileFitter{}.fit(ireq5, ps5);

    auto defpix = std::make_shared<std::vector<std::uint8_t>>(64u * 64u, 1);
    for (int dr = -3; dr <= 3; ++dr) {
        (*defpix)[static_cast<std::size_t>((32 + dr) * 64 + 35)] = 0;
    }
    ps5.box.defpix_mask = defpix;
    ps5.box.trusted_width = 64;
    // Without this the box is omitted before the fit runs (n_masked > 0),
    // so the fit's valid-pixel test is unobservable. 7 of 49 peak pixels
    // are masked here, so 0.5 admits it.
    ps5.box.min_valid_peak_frac = 0.5;
    const auto masked = StandardProfileFitter{}.fit(ireq5, ps5);

    CHECK_EQ(unmasked.size(), 12u);
    CHECK_EQ(masked.size(), 12u);
    CHECK(unmasked[0].profile_ok);
    CHECK(masked[0].profile_ok);
    // The mask has to change the answer: if it did not, the fit is not
    // consulting it and this test would pass vacuously.
    CHECK(masked[0].profile_intensity != unmasked[0].profile_intensity);
    // And it has to change it the right way -- the stripe is spurious flux,
    // so ignoring it reads lower.
    CHECK(masked[0].profile_intensity < unmasked[0].profile_intensity);

    // PROFILE SHOEBOX capture: collector receives peak D/mask/P from a fit.
    {
        DiffractionImage img_box;
        img_box.metadata = image.metadata;
        img_box.pixels.assign(64u * 64u, 40);
        for (int i = 0; i < 16; ++i) {
            plant_gaussian(img_box, 32, 32, 1.4, 500.0);
        }
        std::vector<PredictedReflection> preds_box;
        for (int i = 0; i < 16; ++i) {
            PredictedReflection p;
            p.h = 1;
            p.k = i;
            p.l = 0;
            p.x_mm = 0.0;
            p.y_mm = 0.0;
            p.fraction = 0.8;
            p.phi_calc_deg = 12.0;
            preds_box.push_back(p);
        }
        mosflm::diffraction::ProfileShoeboxCollector::Config cfg;
        cfg.target_total = 8;
        cfg.quota_low = 8;
        cfg.quota_mid = 0;
        cfg.quota_high = 0;
        cfg.quota_other = 8;  // synthetic d unknown → Other
        cfg.have_cell = false;
        mosflm::diffraction::ProfileShoeboxCollector collector(cfg);
        StandardProfileSettings ps_box;
        ps_box.box.separation_x_mm = 1.0;
        ps_box.box.separation_y_mm = 1.0;
        ps_box.box.peak_half_px = 3;
        ps_box.box.bg_rim_px = 2;
        ps_box.box.mark_overlaps = false;
        ps_box.learn_min_isigi = 3.0;
        ps_box.min_learners = 5;
        ps_box.prefer_profile = false;
        ps_box.n_bins_x = 1;
        ps_box.n_bins_y = 1;
        ps_box.shoebox_collector = &collector;
        ps_box.shoebox_batch = 42;
        const IntegrationRequest ireq_box{img_box, det, preds_box, iset};
        const auto fitted = StandardProfileFitter{}.fit(ireq_box, ps_box);
        CHECK(!fitted.empty());
        CHECK(fitted[0].profile_ok);
        CHECK(collector.size() > 0);
        CHECK(collector.records()[0].batch == 42);
        CHECK(collector.records()[0].side == 7);
        CHECK_EQ(
            collector.records()[0].D.size(),
            static_cast<std::size_t>(7 * 7)
        );
        CHECK_EQ(
            collector.records()[0].P.size(), collector.records()[0].D.size()
        );
        const auto tmp =
            std::filesystem::temp_directory_path() / "pl_shoebox_test";
        std::filesystem::remove_all(tmp);
        collector.write(tmp);
        const auto round = mosflm::diffraction::read_profile_shoeboxes(tmp);
        CHECK_EQ(round.size(), collector.size());
        CHECK_EQ(round[0].side, collector.records()[0].side);
        CHECK(
            std::fabs(round[0].k_fit - collector.records()[0].k_fit) < 1e-4
        );
        std::filesystem::remove_all(tmp);
    }

    // ---------------------------------------------------------------
    // Stage C: eps3 slabs (doc/PL_3D_EWALD_PROFILE_PLAN.md).
    //
    // A slice's shape depends on where in the rocking curve its frame cuts
    // the reflection. Plant learners whose width differs by rocking
    // position, then check that slabbing the profile along eps3 fits a
    // wing slice with the wing shape instead of a pooled average.
    {
        DiffractionImage im;
        im.metadata.width = 128;
        im.metadata.height = 128;
        im.metadata.pixel_size_x_mm = 0.1;
        im.metadata.pixel_size_y_mm = 0.1;
        im.pixels.assign(128u * 128u, 50);

        DetectorGeometry d4;
        d4.nfast = 128;
        d4.nslow = 128;
        d4.pixel_size_x_mm = 0.1;
        d4.pixel_size_y_mm = 0.1;
        d4.distance_mm = 100.0;
        d4.wavelength_A = 1.0;

        // One frame, so every reflection on it shares phi_mid; each
        // reflection's own phi_calc then decides its slab.
        IntegrationSettings is4;
        is4.apply_lp = false;

        StandardProfileSettings p4;
        p4.box.separation_x_mm = 1.0;
        p4.box.separation_y_mm = 1.0;
        p4.box.peak_half_px = 3;
        p4.box.bg_rim_px = 2;
        p4.box.mark_overlaps = false;
        p4.learn_min_isigi = 3.0;
        p4.min_learners = 4;
        p4.prefer_profile = true;
        p4.n_bins_x = 1;
        p4.n_bins_y = 1;
        p4.oversample = 1;  // keeps min_fine at min_learners
        p4.scan_phi_start_deg = 0.0;
        p4.scan_phi_end_deg = 0.1;
        // Spindle along +x with the spot near the beam gives zeta ~ 1, so
        // eps3 ~ phi_mid - phi_calc and the slab follows phi_calc directly.
        p4.spindle_ay = 0.0;
        p4.spindle_az = 0.0;
        p4.eps3_slab_deg = 0.10;

        std::vector<PredictedReflection> p4r;
        // Narrow learners at the curve centre (eps3 ~ 0), broad learners one
        // slab out (eps3 ~ -0.1), planted on a grid so they do not overlap.
        int col = 12;
        auto add4 = [&](double sig, double phi_calc) {
            PredictedReflection p;
            p.h = col;
            p.k = 0;
            p.l = 0;
            const int row = 20 + 14 * ((col - 12) / 100);
            plant_gaussian(im, col, row, sig, 500.0);
            p.x_mm = (col - 64) * 0.1;
            p.y_mm = (row - 64) * 0.1;
            p.phi_calc_deg = phi_calc;
            p4r.push_back(p);
            col += 12;
            return static_cast<int>(p4r.size()) - 1;
        };
        for (int i = 0; i < 5; ++i) {
            add4(1.1, 0.05);  // eps3 = 0.00 -> centre slab
        }
        std::vector<int> wing;
        for (int i = 0; i < 5; ++i) {
            wing.push_back(add4(2.2, 0.15));  // eps3 = -0.10 -> next slab
        }

        const IntegrationRequest r4{im, d4, p4r, is4};

        StandardProfileSettings p_off = p4;
        p_off.eps3_slabs = 1;
        const auto off4 = StandardProfileFitter{}.fit(r4, p_off);

        StandardProfileSettings p_on = p4;
        p_on.eps3_slabs = 3;
        const auto on4 = StandardProfileFitter{}.fit(r4, p_on);

        CHECK_EQ(off4.size(), on4.size());
        CHECK_EQ(off4.size(), p4r.size());

        // 1. One slab must reduce exactly to the unslabbed profile.
        StandardProfileSettings p_one = p4;
        p_one.eps3_slabs = 1;
        const auto one4 = StandardProfileFitter{}.fit(r4, p_one);
        for (std::size_t i = 0; i < off4.size(); ++i) {
            CHECK_CLOSE(one4[i].profile_intensity, off4[i].profile_intensity,
                        1e-12);
        }

        // 2. Slabbing must actually change the wing slices. Pooled over both
        //    widths the shape is intermediate, so the broad wing spots are
        //    fitted with a too-narrow profile without slabs.
        bool any_changed = false;
        for (const int i : wing) {
            const auto ui = static_cast<std::size_t>(i);
            if (off4[ui].profile_ok && on4[ui].profile_ok &&
                std::fabs(on4[ui].profile_intensity -
                          off4[ui].profile_intensity) > 1e-9) {
                any_changed = true;
            }
        }
        CHECK_MSG(any_changed, "eps3 slabs did not change any wing slice");

        // 3. The summation column must be untouched: Stage C is profile-only.
        for (std::size_t i = 0; i < off4.size(); ++i) {
            CHECK_CLOSE(on4[i].summation_intensity,
                        off4[i].summation_intensity, 1e-12);
            CHECK_CLOSE(on4[i].summation_sigma, off4[i].summation_sigma,
                        1e-12);
        }

        // 4. A slice whose eps3 falls outside the slab range must fall back
        //    to the collapsed profile rather than onto an edge slab.
        //
        //    Shrinking the slab width alone does not do it: the centre group
        //    has eps3 = 0 and so lands in the middle slab however narrow it
        //    is. The frame has to be moved away from both phi_calc values,
        //    which nothing but eps3 depends on.
        StandardProfileSettings p_narrow = p4;
        p_narrow.eps3_slabs = 3;
        p_narrow.eps3_slab_deg = 0.01;
        p_narrow.scan_phi_start_deg = 10.0;
        p_narrow.scan_phi_end_deg = 10.1;  // eps3 ~ 10 and 9.9: far outside
        const auto out4 = StandardProfileFitter{}.fit(r4, p_narrow);
        for (std::size_t i = 0; i < off4.size(); ++i) {
            CHECK_CLOSE(out4[i].profile_intensity, off4[i].profile_intensity,
                        1e-12);
        }
    }

    return mosflm_test::finish("standard_profile");
}
