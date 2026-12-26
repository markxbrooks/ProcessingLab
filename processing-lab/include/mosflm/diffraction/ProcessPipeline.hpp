#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"
#include "mosflm/diffraction/MeasurementBox.hpp"
#include "mosflm/diffraction/ReflectionPredictor.hpp"
#include "mosflm/diffraction/StandardProfile.hpp"
#include "mosflm/diffraction/SummationIntegrator.hpp"
#include "mosflm/geometry/OrientationMatrix.hpp"
#include "mosflm/image/DiffractionImage.hpp"
#include "mosflm/refinement/PostRefinement.hpp"

#include <cstdint>
#include <filesystem>
#include <iosfwd>
#include <unordered_map>
#include <vector>

namespace mosflm::diffraction {

/// Inputs for a pure-C++ known-indexed PROCESS (predict → MEAS → MTZ).
///
/// ``image`` is referenced (not copied) and must outlive :meth:`ProcessPipeline::run`.
struct ProcessRequest {
    crystal::CrystalMetadata crystal;
    OrientationMatrix orientation;
    /// Predictor detector (beam-relative; typically ``beam_* = 0``).
    DetectorGeometry detector;
    ScanRange scan;
    PredictionSettings prediction{};
    IntegrationSettings integration{};
    /// MEAS-style measurement box / overlap / background (D2).
    MeasurementBoxSettings measurement{};
    /// Standard-profile (INTEG3/4) options (D3).
    StandardProfileSettings profile{};
    /// If true (default), use :class:`StandardProfileFitter` (MEAS + Rossmann).
    /// If false and ``use_meas``, use :class:`MeasIntegrator` only.
    bool use_profile{true};
    /// If true, store profile-fitted I/σ as the primary intensity (IPR as I).
    /// Default false: MOSFLM convention keeps summation as I (profile in IPR).
    bool intensity_from_profile{false};
    /// If true and not ``use_profile``, use :class:`MeasIntegrator`.
    bool use_meas{true};
    /// Stage 2 post-refinement (D4). Off by default until oracle gates pass
    /// for the calling workflow; see CTest ``insulin_postref``.
    bool enable_postrefinement{false};
    refinement::PostRefinementSettings postrefinement{};
    /// Minimum ``FRACTIONCALC`` to write an MTZ row (DIALS export keeps
    /// partiality ≳ 0.5). Set ≤ 0 to disable the gate.
    double min_fractioncalc{0.5};
    /// Scale ``I``/``σ`` by ``1/FRACTIONCALC`` for partials (full-equivalent).
    bool scale_by_partiality{true};
    /// AIR absorption coefficient (mm⁻¹); 0 disables. Path ≈ detector distance
    /// × sec(θ) through air beyond the crystal–detector baseline.
    double air_absorption_mm_inv{0.0};
    const image::DiffractionImage& image;
};

/// In-memory spot table + integrated observations from one PROCESS call.
/// Average 3D profile of strong reflections, logged like XDS INTEGRATE.LP.
///
/// Background-subtracted counts of strong slices (summation I/σ ≥ 3, FLAG 0)
/// summed on a (φ, row, column) grid around the predicted pixel, per
/// detector region (``kGrid`` × ``kGrid``). φ sections are whole images from
/// the calculated φ, −``kNphi``/2 … +``kNphi``/2.
struct ProfileLog {
    static constexpr int kNphi = 9;
    static constexpr int kGrid = 3;
    int half{0};          ///< Peak half-width (pixels); side = 2·half + 1.
    int width{0};         ///< Image size, for region centres.
    int height{0};
    double osc_deg{0.0};  ///< Image width (φ section size).
    std::vector<double> sum;  ///< [region][φ][row][column]
    std::vector<int> n;       ///< Slices added per region.

    /// Add another log (same ``half``) into this one.
    void add(const ProfileLog& other);
    [[nodiscard]] bool empty() const;
};

/// Print ``log`` like XDS INTEGRATE.LP: spot and rocking σ per detector
/// position, then the average profile scaled to 100.
///
/// The profile is one φ section per block, between ``PROFILE_MAP`` and
/// ``PROFILE_MAP_END``. Each section is ``# phi=<image offset>`` followed by
/// ``side`` lines of ``side`` space-separated integers. A log scanner can
/// split those lines and stack the sections into an array.
void write_profile_log(std::ostream& os, const ProfileLog& log);

/// Peak half-widths from the profile-log ``SIGMA_XY`` table: same formula as
/// :class:`SpotExtentEstimator` (``⌈2σ⌉ + 1``), on the log's ``kGrid`` tiles.
/// Empty / under-populated logs return nullopt. Not applied automatically
/// (profile σ is noisy enough to grow boxes past the INIT band).
[[nodiscard]] std::optional<HalfBoxMap> half_box_map_from_profile_log(
    const ProfileLog& log, int min_slices_per_tile = 20
);

/// Stage B diagnostic of ``doc/PL_3D_EWALD_PROFILE_PLAN.md``: the spot's
/// width in XDS's standard reflection coordinates, measured but not used.
///
/// Every voxel of a strong slice is mapped onto the Ewald sphere in that
/// reflection's own frame ``{e1, e2, e3}`` and its intensity-weighted
/// moments accumulated. Kabsch's premise is that the widths there are
/// ``sigma_D`` in ``eps1``/``eps2`` and ``sigma_M`` in ``eps3`` for *every*
/// reflection, so **the test is whether the widths are flat across 2theta**.
/// If they are not, the shape is not reflection-invariant on this detector
/// and Stages C and D should not be built.
///
/// Slots are ``kTth`` bins of ``kTthStep`` degrees in 2theta, then the
/// ``kGrid`` x ``kGrid`` detector tiles; every voxel lands in one of each.
///
/// Weights are *signed* background-subtracted counts. Clipping them at zero
/// would turn background noise into a pedestal and inflate every width; the
/// fitted plane makes the noise average to zero instead, so the moments are
/// unbiased, at the cost of needing a positivity guard when reporting.
struct EpsLog {
    static constexpr int kTth = 12;
    static constexpr double kTthStep = 4.0;
    static constexpr int kGrid = 3;
    static constexpr int kSlots = kTth + kGrid * kGrid;

    /// Per slot, over ``eps1``, ``eps2``, ``eps3`` (degrees).
    std::vector<double> w;      ///< [slot] sum of weights
    std::vector<double> s1;     ///< [slot][axis] sum w*eps
    std::vector<double> s2;     ///< [slot][axis] sum w*eps^2
    /// [slot][axis] sum w * (quantisation step)^2 / 12 -- the pixel boxcar
    /// for eps1/eps2 and the frame boxcar for eps3. Subtracting it from the
    /// raw variance is exact for a boxcar, and it is *not* constant across
    /// 2theta (an oblique pixel subtends less angle), so a flatness test on
    /// the raw widths alone could see a slope that is pure quantisation.
    std::vector<double> q2;
    std::vector<long long> nvox;   ///< [slot] voxels accumulated
    std::vector<int> nslice;       ///< [slot] slices accumulated
    long long n_zeta_skipped{0};   ///< slices below the |zeta| floor
    double zeta_floor{0.0};

    /// Stage B.2: per-reflection rocking moments, pooled across frames.
    ///
    /// The second moment about the *predicted* phi splits exactly:
    ///
    ///   sigma_pred^2 = sigma_obs^2 + (phi_obs - phi_calc)^2
    ///
    /// so accumulating ``sum w``, ``sum w*phi`` and ``sum w*phi^2`` per
    /// reflection separates the rocking width from the prediction error that
    /// Stage B could only see combined. A geometry defect shows up entirely
    /// in the offset term and leaves ``sigma_obs`` flat; real mosaicity
    /// growth broadens ``sigma_obs`` itself.
    struct Rock {
        double w{0.0};        ///< sum of slice weights
        double wphi{0.0};     ///< sum w*phi
        double wphi2{0.0};    ///< sum w*phi^2
        /// Sum of per-slice summation variances, so the reflection's own
        /// I/sigma is ``w / sqrt(sig2)``. Noise inflates a second moment
        /// (``sigma^2_measured = sigma^2_true + sigma^2_noise``), so
        /// stratifying by this is the test for how much of the outer-shell
        /// ramp is centroid noise rather than physics or geometry.
        double sig2{0.0};
        /// eps1 / eps2 moments for this reflection, so they can be classified
        /// by the *same* ``w / sqrt(sig2)`` as eps3 at write time rather than
        /// by a slice-level proxy. ``w`` above is their weight sum too: the
        /// voxel weights that build these are the same ones it accumulates.
        double e1s{0.0};
        double e1ss{0.0};
        double e1q{0.0};
        double e2s{0.0};
        double e2ss{0.0};
        double e2q{0.0};
        double zeta{0.0};
        double phi_calc{0.0};
        double osc{0.0};
        int tslot{0};
        int n{0};             ///< slices (a centroid needs at least two)
    };
    /// Keyed by packed (h, k, l, quantised phi_calc) so separate Ewald
    /// crossings of the same hkl in a 360-degree sweep stay separate.
    std::unordered_map<std::uint64_t, Rock> rock;

    /// §9.3: does the in-plane *shape* vary along the rocking curve?
    ///
    /// Stage C slabbed the profile along ``eps3`` on the assumption that it
    /// does, and §8.5b never tested that -- it measured the pooled *width*
    /// in ``eps3``, which is a different thing. This accumulates the
    /// ``eps1``/``eps2`` moments keyed by which ``eps3`` slab the slice falls
    /// in, so the widths can be compared along the curve.
    ///
    /// Classed by the **slice's own** I/sigma, not the reflection's: a tail
    /// slice holds only ``fraction`` of the reflection and is weaker by
    /// construction, so outer slabs are systematically noisier and noise
    /// inflates a second moment. Classing by the parent reflection would
    /// leave that confound in place; classing by the slice removes it.
    static constexpr int kSlab = 5;
    static constexpr double kSlabDeg = 0.05;  ///< matches PROFILE EPS3's default
    static constexpr int kShapeCls = 3;
    /// ``[(tth * kSlab + slab) * kShapeCls + cls]``, each with w and the two
    /// axes' first, second and quantisation moments.
    std::vector<double> shape_w;
    std::vector<double> shape_s;   ///< [slot][axis]
    std::vector<double> shape_ss;  ///< [slot][axis]
    std::vector<double> shape_q;   ///< [slot][axis]
    std::vector<long long> shape_n;
    std::vector<double> shape_tth;  ///< sum w*2theta, to check composition

    void add(const EpsLog& other);
    [[nodiscard]] bool empty() const;
    [[nodiscard]] static int axes() { return 3; }
};

/// Print ``log`` as two tables (2theta, then detector tile) of the raw and
/// quantisation-corrected widths in ``eps1``, ``eps2``, ``eps3``, between
/// ``EPS_PROBE`` and ``EPS_PROBE_END``.
void write_eps_log(std::ostream& os, const EpsLog& log);

struct ProcessResult {
    std::vector<PredictedReflection> predictions;
    std::vector<IntegratedReflection> integrated;
    std::vector<MeasObservation> meas_observations;
    std::vector<ProfileObservation> profile_observations;
    /// This frame's standard-profile learners (for pooling across frames).
    ProfileAccumulator profile_learned;
    /// Simple H/K/L/I/SIGI view (always filled from ``mosflm_reflections``).
    std::vector<crystal::SimpleReflection> mtz_reflections;
    /// Full MOSFLM PROCESS rows (FLAG / XDET / FRACTIONCALC / …).
    std::vector<crystal::MosflmReflection> mosflm_reflections;
    std::size_t n_overlapped{0};
    std::size_t n_profile_ok{0};
    std::size_t n_omitted{0};  ///< IGFLAG 0 / −64 / −128 style skips
    /// Split of :member:`n_omitted` (and post-sum drops) for Stage 3.
    std::size_t n_omit_not_ok{0};
    std::size_t n_omit_few_bg{0};
    std::size_t n_omit_minfrac{0};
    std::size_t n_omit_overlap_sum{0};  ///< all slices FLAG-512 → dropped at sum
    std::size_t n_omit_sweep_edge{0};   ///< centred outside φ, FRACTIONCALC&lt;0.5
    std::size_t n_overlap_flagged{0};   ///< slices written with FLAG bit 512
    /// Compact omit ledger for matching reference (XDS) misses by XY+frame.
    /// reason: 1=!ok, 2=few_bg, 3=minfrac, 4=overlap_sum, 5=sweep_edge
    struct OmitEvent {
        float xdet{0.f};
        float ydet{0.f};
        int batch{0};
        std::uint8_t reason{0};
    };
    std::vector<OmitEvent> omit_events;
    refinement::PostRefinementResult postrefinement{};
    /// Geometry this call integrated with (positional refinement input).
    ScanRange scan{};
    DetectorGeometry detector{};
    double image_beam_x_mm{0.0};
    double image_beam_y_mm{0.0};
    /// Per-image φ range for MTZ batch headers (filled by the frame loop).
    std::vector<crystal::BatchScan> batch_scans;
    /// Strong-reflection 3D profile from this image (rocking mode).
    ProfileLog profile_log{};
    EpsLog eps_log{};
};

/// Own the known-indexed pipeline without Fortran GENERATE / REEK / PROCESS.
class ProcessPipeline {
public:
    [[nodiscard]] ProcessResult run(const ProcessRequest& request) const;

    /// Write ``result.mosflm_reflections`` (18-col MOSFLM) via :class:`MtzAdapter`.
    ///
    /// ``wavelength_A`` is stored in MTZ dataset/batch headers (POINTLESS needs
    /// batch records for unmerged input).
    static void write_mtz(
        const std::filesystem::path& path,
        const crystal::CrystalMetadata& crystal,
        const ProcessResult& result,
        double wavelength_A = 0.0,
        bool reindex_to_asu = false
    );

    /// Geometry / orientation from
    /// ``testdata/images/known_indexed/geometry.txt`` (insulin I23).
    /// Detector comes from ``image.metadata`` (SMV header); prediction uses
    /// beam-centred mm (``beam_* = 0``). Integration uses MOSFLM detector axes
    /// with the image beam centre.
    [[nodiscard]] static ProcessRequest known_indexed_insulin(
        const image::DiffractionImage& image
    );
};

}  // namespace mosflm::diffraction
