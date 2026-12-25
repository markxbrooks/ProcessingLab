#pragma once

#include "mosflm/diffraction/Defpix.hpp"
#include "mosflm/diffraction/ProcessPipeline.hpp"
#include "mosflm/diffraction/Strategy.hpp"
#include "mosflm/diffraction/SystematicAbsences.hpp"
#include "mosflm/geometry/UnitCell.hpp"
#include "mosflm/image/DiffractionImage.hpp"
#include "mosflm/io/RunStep.hpp"
#include "mosflm/util/OpenMP.hpp"

#include <Eigen/Dense>

#include <filesystem>
#include <functional>
#include <iosfwd>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace mosflm::control {

/// AUTOINDEX settings accumulated from CONTROL (Phase E / E1).
struct AutoIndexControlSettings {
    std::filesystem::path spot_file;
    float min_isigi{20.0f};
    float hkldev{0.3f};
    int nvect{30};
    int nvref{30};
    int prefer_character{0};
    std::string prefer_system;
    int image_number{1};
    /// XDS IDXREF knobs (Δ-vector path).
    float sepmin{6.0f};
    float cluster_radius{2.0f};
    bool use_diff_vector{true};
    /// Native DIALS-style 3D-FFT path (CONTROL ``FFT`` / ``NOFFT``).
    bool use_fft3d{true};
    /// Cambridge DPS path (off with ``FFTONLY``).
    bool use_dps{true};
    /// Geometry LS after INDEXFIT (Kabsch §2.8-lite). Off with ``NOIDXREF``.
    bool use_idxref_refine{true};
    float min_indexed_frac{0.70f};
};

/// FINDSPOTS settings (DiffractionLab-style peak finder → ``.spt``).
struct FindSpotsControlSettings {
    std::filesystem::path spot_file{"spots.spt"};
    int image_number{1};
    /// Optional multi-image COLSPOT (``RANGE first last`` / ``MULTIFRAME``).
    int range_first{0};
    int range_last{0};
    bool multiframe{false};
    /// Merge a reflection's per-frame spots within this distance (mm) into
    /// one 3D spot (``MERGE_XY``); ``< 0`` (default) is 2.5 pixels, ``0``
    /// keeps every per-frame spot at its frame's centre φ.
    double merge_xy_mm{-1.0};
    double merge_phi_tol_deg{0.5};
    int min_frames{1};
    double phi_start_deg{0.0};
    double phi_end_deg{0.0};
    bool has_phi{false};
    float threshold_sigma{5.0f};
    int min_distance{8};
    /// Cap for indexing COLSPOT (large cells need ≫500 single-frame spots).
    int max_spots{1500};
    int border{20};
};

/// Keyword state accumulated by MOSFLM CONTROL (Phase D / E).
/// One AUTOINDEX lattice solution (a row of the penalty table).
struct AutoindexSolution {
    int rank{0};            ///< 1 = lowest penalty
    int character{0};       ///< Lattice character 1–44 (``AUTOINDEX CHARACTER n``)
    std::string lattice;    ///< Bravais lattice, e.g. ``"tP"``
    double penalty{0.0};    ///< Raw DPS goof (lower is better)
    UnitCell cell{};        ///< Conventional cell for that lattice
    std::optional<double> metric_deviation_pct;
    std::vector<std::string> space_groups;  ///< Possible space groups
};

struct ControlState {
    bool has_distance{false};
    bool has_wavelength{false};
    bool has_beam{false};
    bool has_pixel{false};
    bool has_cell{false};
    bool has_symmetry{false};
    bool has_matrix{false};
    bool has_mosaic{false};
    bool has_divergence{false};
    bool has_separation{false};

    double distance_mm{160.0};
    double wavelength_A{0.9790};
    double beam_x_mm{94.0};
    double beam_y_mm{94.7};
    double pixel_x_mm{0.0816};
    double pixel_y_mm{0.0816};
    /// Provisional seed until AUTOSIGMA / :func:`estimate_rocking_width`
    /// replaces it from observed rocking widths. Kept well below a typical
    /// fine-φ oscillation (0.15°) so the osc width is not mistaken for σ_M.
    double mosaic_deg{0.05};
    /// Beam divergence full-angles (degrees); MOSFLM ``DIVERGENCE`` / DIVH,DIVV.
    /// Default 0 unless ``DIVERGENCE`` is set (matches known-indexed insulin).
    double divh_deg{0.0};
    double divv_deg{0.0};
    double separation_x_mm{0.57};
    double separation_y_mm{0.57};
    /// High-resolution cutoff (Å). 0, or not ``dmin_explicit``, means PROCESS
    /// uses the farthest inset detector corner.
    double dmin_A{0.0};
    bool dmin_explicit{false};
    double dmax_A{200.0};
    /// Set by ``DMAX`` / two-value ``RESOLUTION``. Without it AUTOINDEX
    /// estimates the largest cell edge from the spots (DIALS max_cell).
    bool dmax_explicit{false};
    /// Predictor φ sample step (degrees); 0.025 matches known_indexed_insulin.
    double phi_step_deg{0.025};
    /// Detector fiducials (neutral by default; insulin oracle via CONTROL
    /// ``YSCALE`` / ``TILT`` / ``TWIST`` / ``ROTMAT2``).
    double yscale{1.0};
    double tilt_mrad{0.0};
    double twist_mrad{0.0};
    /// Goniometer axis ``n = normalize(1, ay, az)`` in the predictor frame.
    double spindle_ay{0.0};
    double spindle_az{0.0};
    bool use_rotmat2{false};
    /// If true, widen Ewald acceptance with mosaic (indexing-style). PROCESS
    /// default is false (REEK); set ``WIDEN_EWALD ON`` for insulin oracle.
    bool widen_ewald_with_mosaic{false};
    double mosaic_ewald_scale{0.55};
    /// Minimum FRACTIONCALC to keep on MTZ write (CONTROL ``MINFRAC``).
    /// Default 0.5 matches DIALS-style export; ≤ 0 disables.
    double min_fractioncalc{0.5};
    /// XDS ``FRACTION_OF_POLARIZATION`` for PROCESS LP (CONTROL
    /// ``POLARIZATION``). Default 0.98 (synchrotron); 0 = unpolarized.
    double polarization_fraction{0.98};
    /// XDS ``AIR=`` stand-in (mm⁻¹). Default small synchrotron air path.
    double air_absorption_mm_inv{0.0001};
    /// Scale partials by ``1/FRACTIONCALC`` (CONTROL ``PARTIALSCALE``).
    bool scale_by_partiality{true};
    /// Refine a per-frame scale over symmetry mates in CORRECT and apply it
    /// before the MTZ and the quality table (CONTROL ``SCALE ON``). Off by
    /// default: the written MTZ is unmerged with batch headers, i.e. shaped
    /// for Aimless to scale, so scaling here would double-scale that path.
    bool scale_batches{false};
    /// Roughness penalty on adjacent-frame scales (CONTROL ``SCALE ON λ``).
    double scale_smoothness{1.0};
    /// Alternating-iteration limit (CONTROL ``SCALE ON λ N``).
    int scale_max_iterations{300};
    /// Also refine a relative B against accumulated dose (CONTROL
    /// ``SCALE ON DECAY``). Off by default.
    bool scale_decay{false};
    /// Flag leave-one-out symmetry-mate outliers in CORRECT (CONTROL
    /// ``OUTLIER ON|OFF [z]``). On by default, but CORRECT only applies it
    /// when :member:`scale_batches` is also on — unscaled |z| falsely culls
    /// low-resolution observations. Sets FLAG bit 4 (Aimless rejects it);
    /// intensities unchanged. Quality tables skip any non-zero FLAG.
    bool reject_outliers{true};
    /// ``|I − Ī_loo| / σ`` cut for :member:`reject_outliers` (default 3).
    double outlier_z_cut{3.0};
    /// Auto-estimate MOSAIC / DIVERGENCE from strong-spot widths.
    bool auto_sigma_msd{true};
    /// Rocking-curve prediction + partials summation in PROCESS (``ROCKING``).
    bool rocking_model{true};
    /// CONTROL PREDTABLE: share one frame-invariant Ewald-root table across
    /// a refinement chunk instead of re-enumerating h/k/l per frame.
    bool prediction_table{false};
    /// True once CONTROL ``MOSAIC`` was given (AUTOSIGMA then keeps it).
    bool mosaic_from_user{false};
    /// Running EMA of :func:`fit_rocking_width` results (damp mid-sweep noise).
    double mosaic_fit_ema_deg{0.0};
    bool mosaic_fit_ema_set{false};
    /// Last accepted block positional xy RMS (px); used to freeze upward
    /// MOSAIC once geometry is already tight.
    double last_block_xy_rms_px{0.0};
    /// Consecutive block refines with xy RMS ≤ 0.55 px.
    int good_xy_blocks{0};
    /// φ covered so far in PROCESS (deg); used to freeze upward MOSAIC.
    double process_phi_covered_deg{0.0};
    /// Last PROCESS frame number / NEWALD (for mosaic_trace.csv).
    int mosaic_trace_frame{0};
    std::size_t mosaic_trace_newald{0};
    /// AUTOSIGMA mosaic updates written to ``mosaic_trace.csv`` at PROCESS end.
    struct MosaicTraceRow {
        double phi_deg{0.0};
        int frame{0};
        double fit_deg{0.0};
        double ema_deg{0.0};
        double applied_deg{0.0};
        int frozen{0};
        std::size_t n_ref{0};
        std::size_t newald{0};
    };
    std::vector<MosaicTraceRow> mosaic_trace;
    /// Lever B: scan-varying σ_M for prediction (EMA vs φ). Step function:
    /// frame at φ uses the latest entry with ``phi_mid ≤ φ``.
    struct MosaicScheduleEntry {
        double phi_mid_deg{0.0};
        double mosaic_deg{0.0};
    };
    std::vector<MosaicScheduleEntry> mosaic_schedule;
    /// Auto-write GXPARM.XDS after PROCESS (default ON). Override path with
    /// ``XPARMOUT``; disable with ``XPARMOUT OFF``.
    bool auto_gxparm{true};
    /// Periodic post-refinement interval in frames (0 = only when
    /// ``POSTREFINE`` without PERIOD; CONTROL ``POSTREFINE PERIOD n``).
    int postrefine_period{25};
    /// Parameters positional refinement may change (CONTROL ``REFINE``).
    /// ``--xparm`` keeps the XDS-refined detector: ORIENTATION CELL only.
    bool refine_orientation{true};
    bool refine_cell{true};
    bool refine_distance{true};
    bool refine_beam{true};
    bool refine_tilt_twist{true};
    bool refine_spindle_axis{true};
    /// Largest residual (px) at which a block or sweep refinement may be
    /// applied to the live geometry. Block fits reach 0.45-0.55 px on good
    /// data and the peak box is +/-3 px, so a fit accepted above this still
    /// misses the spots and mis-integrates frames until the next update.
    double refine_accept_rms_px{1.5};
    /// Apply RefineScope::Sweep updates while frames are still streaming.
    /// Off by default: the sweep pool spans the whole rotation range and a
    /// single static orientation cannot fit it, so the fit lands far above
    /// the block residual and the next block is integrated with predictions
    /// several px off. The wide-phi cell is refined once the sweep is
    /// complete instead (CONTROL ``REFINE SWEEPLIVE`` to restore).
    bool refine_sweep_live{false};
    /// OpenMP worker count for MULTIFRAME FINDSPOTS / PROCESS (CONTROL
    /// ``NPROC``). Default from ``PROCESSINGLAB_NPROC`` or hardware.
    int nproc{mosflm::util::default_nproc()};

    UnitCell cell{78.19, 78.19, 78.19, 90.0, 90.0, 90.0};
    int symmetry_number{1};
    /// Apply MOSFLM-style CELLFIX before PROCESS/MTZ (default ON).
    bool cellfix_enabled{true};
    /// CELLFIX softness in (0,1]; 1 = hard metric projection.
    double cellfix_softness{1.0};
    /// MOSFLM Orientation Matrix [A] (lab X,Y,Z rows), before C++ frame map.
    Eigen::Matrix3d amat{Eigen::Matrix3d::Identity()};

    std::filesystem::path directory{"."};
    /// Where relative output paths go (spot list, XPARM.XDS, GXPARM.XDS);
    /// empty = ``directory``, as MOSFLM does. ``ProcessingLab run`` sets it
    /// so nothing is written next to the images.
    std::filesystem::path output_directory;
    std::string image_template;  ///< e.g. ``insulin_1_###.img``
    std::filesystem::path image_path;  ///< ``IMAGE`` keyword if set
    /// Output MTZ path (``HKLOUT`` keyword or CLI override).
    std::filesystem::path hklout{"process.mtz"};
    /// CORRECT output and the complete integrated rows retained for that step.
    std::filesystem::path correct_mtz{"correct.mtz"};
    std::filesystem::path correct_log{"correct.log"};
    std::vector<crystal::MosflmReflection> last_integrated_reflections;
    std::vector<crystal::BatchScan> last_integrated_scans;
    /// Optional GXPARM.XDS write path (``XPARMOUT``).
    std::filesystem::path xparm_out;
    bool has_xparm_out{false};

    bool process_pending{false};
    int process_first{1};
    int process_last{1};
    double process_start_phi_deg{0.0};
    double process_angle_deg{1.0};
    /// True when ``PROCESS … START`` / ``ANGLE`` overrode image φ metadata.
    bool has_process_phi{false};
    /// Added to every frame's φ start/end (CONTROL ``PHI_OFFSET``).
    double phi_offset_deg{0.0};
    /// If >= 0, overrides MEAS/profile peak half-width (CONTROL ``PEAKHALF``).
    int peak_half_px{-1};
    /// GAPFIT: smallest unmasked fraction of the peak box for a module-gap
    /// clipped slice to be kept and measured by the profile column alone.
    /// 1.0 (default) is the historical MOSFLM-strict cull.
    double min_valid_peak_frac{1.0};
    /// STAGETIME: report where PROCESS wall time goes, per stage, summed
    /// over threads. Reporting only -- it never changes a measurement.
    bool stage_timing{false};

    /// DIVBOX: fill unsampled tiles of the regional half-box map along the
    /// beam-divergence gradient instead of copying the nearest measured tile
    /// flat. Default off; the flat copy is the historical behaviour.
    bool divbox_gradient{false};
    /// EPSPROBE: measure the spot width in XDS's standard reflection
    /// coordinates and print it per 2theta bin and detector tile. Diagnostic
    /// only; Stage B of ``doc/PL_3D_EWALD_PROFILE_PLAN.md``.
    bool eps_probe{false};
    /// PROFILE EPS3: number of rocking-coordinate slabs the learned profile
    /// is split into; 1 (default) is the pre-Stage-C single pooled shape.
    int profile_eps3_slabs{1};
    double profile_eps3_slab_deg{0.05};
    /// Peak half-width (px) measured from the strong spots at the start of
    /// PROCESS (MOSFLM/XDS-style); used when PEAKHALF is not set. 0 = none.
    int spot_peak_half_px{0};
    /// Per-detector-tile peak half-box from the measurement-box probe.
    std::optional<diffraction::HalfBoxMap> half_box_map;
    /// Spot σ against distance from the beam centre, measured once with the
    /// half-box map; the curve ``PROFILE WIDTHNORM`` rescales profiles along.
    std::optional<diffraction::RadialSigmaMap> radial_sigma;
    /// Last INIT-lite gain used in measurement-box variance.
    double detector_gain{1.0};
    /// Fraction of the spot flux that box encloses, by distance from the
    /// rotation axis, measured with it (aperture correction; ``APERTURE OFF``).
    std::optional<diffraction::ApertureMap> aperture;
    bool aperture_correction{true};

    /// DEFPIX, run once per PROCESS GO: untrusted regions, excluded
    /// resolution, shaded / defective / hot pixels (CONTROL ``DEFPIX``,
    /// ``UNTRUSTED``, ``EXCLUDE``).
    diffraction::DefpixSettings defpix{};
    /// Control image DEFPIX writes (``DEFPIX FILE``); empty = none.
    std::filesystem::path defpix_file{"defpix.cbf"};

    /// Standard-profile detector tiling (MOSFLM NMASKS / XLINES×YLINES).
    int nmasks_x{5};
    int nmasks_y{5};

    /// Fit and apply the error model on the profile column too
    /// (``ERRORMODEL PROFILE ON``). Off by default: on thaumatin it fixes
    /// χ²(IPR) and still costs Rfree, because Aimless refines its own
    /// ``SdFac·√(σ² + SdB·I + (SdAdd·I)²)`` on top of ours wherever it
    /// scales, and a resolution-dependent σ rescale distorts the weights of
    /// that scale fit (COMPARISON_PLAN Stage 4 items 3 and 4).
    bool error_model_profile{false};
    /// Opt-in Stage 2 post-refinement on PROCESS.
    bool enable_postrefinement{false};
    /// Store profile-fitted I as primary intensity (CONTROL ``INTENSITY
    /// PROFILE``). Default false = summation I, profile in IPR.
    bool intensity_from_profile{false};
    /// Shoebox depth in φ (odd). ``PROFILE 3D`` uses this as nφ; default 5
    /// when PROFILE 3D is set and NADD was left at 1. 2D PROCESS ignores it.
    int nadd{1};
    /// If true, PROCESS extracts (x,y,φ) shoeboxes and fits a 3D Rossmann
    /// profile (CONTROL ``PROFILE 3D``). Default remains 2D + ROCKING.
    bool profile_3d{false};
    /// Learn and fit standard profiles in units of each spot's local
    /// measured σ, so one shape serves every detector radius and a slot is
    /// rescaled to the target spot's width instead of imposing its own
    /// (COMPARISON_PLAN §2.6 items 10-14). On by default: on thaumatin it
    /// takes paired Rfree from 0.1891 to 0.1880 at 1.30 Å and 0.1778 to
    /// 0.1764 at 1.50 Å, better in all four free sets at both cutoffs, with
    /// a summation-only merge unchanged to four decimals as the control.
    /// ``PROFILE WIDTHNORM OFF`` restores the per-tile-only behaviour.
    bool profile_width_norm{true};
    /// ``PROFILE WIDTHNORM ON <γ>``: exponent on the width ratio.
    double profile_width_gamma{1.0};
    /// ``PROFILE RADIALFRAME ON``: rotate every offset into the spot's own
    /// radial frame before learning and fitting, so one shape can hold
    /// radial elongation instead of a tile averaging it over azimuth
    /// (COMPARISON_PLAN §2.6 item 15).
    bool profile_radial_frame{false};
    /// ``PROFILE FLUXWEIGHT ON``: pool learners as Σ(od − bg) / Σvolume.
    bool profile_flux_weight{false};
    /// ``PROFILE LEARNMIN <isigi>``: minimum summation I/σ for a spot to
    /// contribute to the learned profile. PROCESS default 3.0 (Eiger).
    double profile_learn_min_isigi{3.0};
    /// ``PROFILE HOLDOUT ON``: odd PROCESS blocks train (learn+fit); even
    /// blocks evaluate only — fit from the frozen prior, do not pool that
    /// block's learners. Default OFF.
    bool profile_holdout{false};
    /// ``PROFILE SHOEBOX ON [N]``: stratified peak boxes for residual maps.
    /// With HOLDOUT ON: eval blocks only. With HOLDOUT OFF: all frames
    /// (screen mode). Default OFF.
    bool profile_shoebox{false};
    int profile_shoebox_target{3000};
    int profile_shoebox_margin{2};

    bool findspots_pending{false};
    FindSpotsControlSettings findspots{};
    /// Number of spots written by the last FINDSPOTS GO.
    std::size_t findspots_n_spots{0};

    bool autoindex_pending{false};
    AutoIndexControlSettings autoindex{};
    /// Filled by AUTOINDEX runner for DiffractionLab / machine-readable dump.
    std::string autoindex_system;
    int autoindex_character{0};
    std::size_t autoindex_n_spots{0};
    /// Fraction of I/σ-filtered spots indexed by the chosen AMAT (0–1).
    double autoindex_indexed_frac{0.0};
    /// Spots indexed by the chosen AMAT (the numerator of the fraction).
    std::size_t autoindex_n_indexed{0};
    /// RMS fractional HKL residual for indexed spots.
    double autoindex_rmsd_hkl{0.0};
    /// Every lattice solution AUTOINDEX considered, best first.
    std::vector<AutoindexSolution> autoindex_solutions;
    /// Rank of the last solution before the largest penalty jump (LASTGOOD).
    int autoindex_lastgood_rank{0};
    /// INVERTX flag of the ``.spt`` AUTOINDEX indexed (header field 6).
    /// Selects the detector CCOM PROCESS must use so predictions land in the
    /// frame the AMAT was derived in (``ccom_from_spt_omega``). Default true
    /// = MOSFLM/ADSC convention, which is also what a user-supplied MATRIX
    /// assumes.
    bool spt_invertx{true};

    /// Multi-lattice: additional orientation matrices (first is ``amat``).
    std::vector<Eigen::Matrix3d> extra_lattices;

    bool strategy_pending{false};
    bool strategy_done{false};
    /// Pending post-integration symmetry correction/diagnostics (CONTROL CORRECT).
    bool correct_pending{false};
    bool correct_done{false};
    bool correct_applied{false};
    /// STRATEGY: target completeness, anomalous, ROTATE, φ step.
    diffraction::StrategySettings strategy{};
    /// ``STRATEGY FRAMES first last``: choose within these collected frames
    /// (unset: plan on a full turn).
    std::optional<std::pair<int, int>> strategy_frames;
    /// ``STRATEGY RESOLUTION d`` (Å); 0: as PROCESS (DMIN or the detector edge).
    double strategy_dmin_A{0.0};
    /// Best completeness found by the last STRATEGY (fraction).
    double strategy_completeness_est{0.0};

    bool done_run{false};
    bool exit_requested{false};
};

/// ``name`` resolved for writing: as is if absolute, else under
/// ``output_directory`` (or ``directory`` when that is empty).
[[nodiscard]] inline std::filesystem::path output_path(
    const ControlState& state, const std::filesystem::path& name
) {
    if (name.is_absolute()) {
        return name;
    }
    return (state.output_directory.empty() ? state.directory : state.output_directory) / name;
}

/// What DEFPIX found for one PROCESS.
struct DefpixSummary {
    std::vector<int> frames;  ///< Frames sampled for the background.
    std::size_t trusted{0};
    std::size_t detector_masked{0};
    std::size_t untrusted_region{0};
    std::size_t excluded_resolution{0};
    std::size_t shaded{0};
    std::size_t defective{0};
    std::size_t hot{0};
    std::size_t halo{0};          ///< Pixels inside the beam halo.
    double halo_radius_px{0.0};   ///< 0: no halo found.
    /// Integration's low-resolution limit just outside the halo (Å); 0 if
    /// none, or if DMAX / RESOLUTION set it.
    double halo_dmax_A{0.0};
    int shadow_block_px{0};  ///< 0: shadows / defects not looked for.
    /// Defective / hot pixels were not looked for: the frames span too
    /// little rotation to tell a pixel from a spot.
    bool defects_skipped{false};
    std::filesystem::path image;  ///< Control image written, or empty.
};

/// Outcome of one ``GO`` / ``RUN``.
/// What one AUTOINDEX GO produced, captured as it finished. CELLFIX and
/// post-refinement later change :class:`ControlState`'s cell and matrix;
/// this keeps the indexing solution itself.
struct AutoindexReport {
    /// Cell of the chosen solution, before any CELLFIX symmetrisation.
    UnitCell cell{};
    /// MOSFLM A-matrix: rows are lab X, Y, Z; columns are λ·a*, λ·b*, λ·c*
    /// (dimensionless), so ``A / λ`` maps hkl to reciprocal space in Å⁻¹.
    Eigen::Matrix3d amat{Eigen::Matrix3d::Identity()};
    /// Wavelength ``amat`` is scaled by (Å).
    double wavelength_A{0.0};
    /// DPS Bravais lattice id of the chosen solution, e.g. ``"tP"``.
    std::string lattice_system;
    /// DPS lattice character (1–44) of the chosen solution.
    int lattice_character{0};
    /// Spots given to the indexer (after the I/σ cut).
    std::size_t n_spots_used{0};
    /// Spots whose hkl all lie within HKLDEV of integers under ``amat``.
    std::size_t n_indexed{0};
    /// ``n_indexed / n_spots_used``.
    double indexed_frac{0.0};
    /// √(Σ (hkl − nearest integer)² / (3 n_indexed)) over the indexed spots:
    /// RMS deviation per index, in fractional-index units.
    double rmsd_hkl{0.0};
};

struct ControlGoResult {
    bool ran_process{false};
    bool ran_autoindex{false};
    bool ran_findspots{false};
    bool ran_strategy{false};
    bool ran_correct{false};
    diffraction::ProcessResult process{};
    crystal::CrystalMetadata crystal{};
    std::filesystem::path image_used{};
    /// The indexing solution (set when ``ran_autoindex``).
    std::optional<AutoindexReport> autoindex;
    /// Inclusive PROCESS image range actually integrated this GO.
    int process_first{0};
    int process_last{0};
    /// DEFPIX for this PROCESS (empty if it did not run).
    std::optional<DefpixSummary> defpix;
    /// What STRATEGY found (empty unless ``ran_strategy``).
    std::optional<diffraction::StrategyResult> strategy;
    std::optional<diffraction::AbsenceAnalysis> correction;
    std::filesystem::path correction_mtz;
    std::filesystem::path correction_log;
    std::string message;
};

/// Hook that runs AUTOINDEX and writes CELL/MATRIX into ``state``.
/// ``image_override`` supplies header geometry CONTROL did not set.
using AutoIndexRunner = std::function<void(
    ControlState& state,
    const std::optional<std::filesystem::path>& image_override
)>;

/// Hook that runs FINDSPOTS (load image → peak find → write ``.spt``).
using FindSpotsRunner = std::function<void(
    ControlState& state,
    const std::optional<std::filesystem::path>& image_override
)>;

/// Hooks around each ``GO`` in :meth:`ControlSession::run_stream`, for run
/// records: ``before`` sees the state with the step still pending, ``after``
/// the result. ``step_done`` reports a step that finished inside a ``GO``
/// (``RunStep::DEFPIX`` at the start of ``PROCESS``), with the result so
/// far. An exception from ``go`` propagates after ``before`` ran.
struct GoObserver {
    std::function<void(const ControlState&)> before;
    std::function<void(const ControlGoResult&, const ControlState&)> after;
    std::function<void(io::RunStep, const ControlGoResult&, const ControlState&)> step_done;
};

/// Pure-C++ CONTROL driver (Phase D subset + Phase E extensions).
///
/// Supported: geometry keywords, ``PROCESS``, ``GO``/``RUN``, ``EXIT``,
/// ``FINDSPOTS`` / ``AUTOINDEX`` (when runners are registered), ``STRATEGY``,
/// ``NMASKS``, ``POSTREFINE``, ``NADD``, ``MULTILATTICE``. Unimplemented major
/// verbs (``REFIX``, …) throw. Other unknown keywords warn once then continue.
class ControlSession {
public:
    /// Register DPS AUTOINDEX implementation (from ``processinglab_indexing``).
    static void register_autoindex_runner(AutoIndexRunner runner);

    /// Register DiffractionLab-style FINDSPOTS (from ``processinglab_indexing``).
    static void register_findspots_runner(FindSpotsRunner runner);

    /// Parse one logical line (comments stripped). Throws on malformed
    /// known keywords or unimplemented major verbs.
    void parse_line(std::string_view line);

    /// Parse a whole script file.
    void parse_file(const std::filesystem::path& path);

    /// Execute ``GO``/``RUN``: AUTOINDEX, STRATEGY, and/or PROCESS.
    [[nodiscard]] ControlGoResult go(
        const std::optional<std::filesystem::path>& image_override = std::nullopt
    );

    /// Build a PROCESS request for one 1-based image number (φ / batch).
    [[nodiscard]] diffraction::ProcessRequest make_process_request(
        const image::DiffractionImage& image,
        int frame
    ) const;

    /// Resolve the path for ``frame`` (TEMPLATE expands; HDF5 masters reuse path).
    [[nodiscard]] std::filesystem::path resolve_image_path(
        const std::optional<std::filesystem::path>& image_override =
            std::nullopt,
        int frame = -1
    ) const;

    [[nodiscard]] const ControlState& state() const { return state_; }
    /// Set :member:`ControlState::output_directory`.
    void set_output_directory(const std::filesystem::path& dir) { state_.output_directory = dir; }
    /// Observe each ``GO`` run by :meth:`run_stream`.
    void set_go_observer(GoObserver observer) { go_observer_ = std::move(observer); }
    [[nodiscard]] bool exit_requested() const { return state_.exit_requested; }
    [[nodiscard]] bool done_run() const { return state_.done_run; }
    [[nodiscard]] bool strategy_done() const { return state_.strategy_done; }

    /// True when EOF should emit Fortran-style no-RUN warning.
    [[nodiscard]] bool needs_no_run_warning() const {
        return !state_.done_run && !state_.strategy_done;
    }

    /// Read CONTROL lines from ``in`` until EOF or EXIT, running each GO/RUN.
    ///
    /// \param in             Command source (stdin, script file, …).
    /// \param image_override Image used instead of IMAGE/TEMPLATE if set.
    /// \param prompt         If non-empty, written to stdout and flushed
    ///     before each line is read (interactive terminals only).
    [[nodiscard]] std::vector<ControlGoResult> run_stream(
        std::istream& in,
        const std::optional<std::filesystem::path>& image_override =
            std::nullopt,
        std::string_view prompt = {}
    );

    [[nodiscard]] std::vector<ControlGoResult> run_script(
        const std::filesystem::path& script,
        const std::optional<std::filesystem::path>& image_override =
            std::nullopt
    );

private:
    ControlState state_;
    GoObserver go_observer_;
    int matrix_needed_{0};
    std::vector<double> matrix_buf_;
    std::set<std::string> warned_unknown_;
    /// PROFILE WIDTHNORM asked for without a measured radial sigma curve.
    mutable bool warned_no_radial_sigma_{false};
    /// DEFPIX trusted mask of the running PROCESS (row-major, 1 = use).
    std::shared_ptr<const std::vector<std::uint8_t>> defpix_mask_;
    int defpix_width_{0};
    /// Bumped on every reset and every assignment of ``defpix_mask_``, and
    /// folded into the trusted-mask cache key. The mask's address cannot
    /// identify it: ``run_defpix`` resets the pointer before building the
    /// next mask and nothing else holds a reference, so the allocator may
    /// return the freed address for a different DEFPIX result and the cache
    /// would serve the mask merged from the previous one. See
    /// ``diffraction::trusted_mask_cache_key``.
    std::uint64_t defpix_generation_{0};

    /// Trusted-region mask cache. build_trusted_mask() evaluates hypot,
    /// atan2 and sin per pixel -- 18.1 M pixels on an Eiger 16M -- and its
    /// result depends only on panel size, detector geometry, the resolution
    /// limits and the DEFPIX mask, none of which vary between frames of a
    /// PROCESS chunk (geometry is frozen inside the OpenMP region by
    /// construction). Rebuilding it per frame made it the hottest compute
    /// path in a sampling profile of PROCESS. Keyed on the exact bits of
    /// every input, so any change still rebuilds; make_process_request is
    /// const and runs on every thread, hence mutable plus a mutex.
    mutable std::mutex trusted_cache_mu_;
    mutable std::shared_ptr<const std::vector<std::uint8_t>> trusted_cache_;
    mutable std::string trusted_cache_key_;
    /// Low-resolution limit (Å) DEFPIX set just outside the beam halo; 0 if none.
    double halo_dmax_A_{0.0};
    /// Integration's low-resolution limit: DMAX / RESOLUTION if given,
    /// otherwise the tighter of the default and the halo's.
    [[nodiscard]] double integration_dmax_A() const;

    /// Run DEFPIX on frames ``first``…``last`` (``osc_deg`` each) and keep
    /// its mask.
    [[nodiscard]] std::optional<DefpixSummary> run_defpix_stage(
        const std::optional<std::filesystem::path>& image_override,
        const image::DiffractionImage& image0,
        int first,
        int last,
        double osc_deg
    );

    void apply_keyword(const std::string& key, const std::vector<std::string>& args);
    void ingest_matrix_numbers(const std::vector<double>& vals);
    void finish_matrix_if_ready();
    void parse_autoindex_args(const std::vector<std::string>& args);
    void parse_findspots_args(const std::vector<std::string>& args);
    void parse_strategy_args(const std::vector<std::string>& args);
    /// Run the pending STRATEGY into ``out``.
    void run_strategy(const std::optional<std::filesystem::path>& image_override, ControlGoResult& out);
};

}  // namespace mosflm::control
