#pragma once

#include "mosflm/io/ImportedSweepGeometry.hpp"
#include "mosflm/io/Json.hpp"

#include <array>
#include <ctime>
#include <filesystem>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace mosflm::io {

/// Where a resolved experiment value came from, lowest priority first.
enum class MetadataSource {
    None,
    ImageHeader,
    XdsInp,
    Xinfo,
    Xparm,    ///< ``--xparm`` XPARM.XDS / GXPARM.XDS
    PreviousRun,  ///< ``run --from``: the earlier run's refined GXPARM.XDS
    Control,  ///< CONTROL script keyword (script mode)
    CommandLine,
};

/// Label for logs (``"HDF5 header"``, ``"XDS.INP"``, …).
[[nodiscard]] const char* source_label(MetadataSource source, bool hdf5);
/// Identifier for records (``"image_header"``, ``"xds_inp"``, …).
[[nodiscard]] const char* source_id(MetadataSource source);

/// A value with the source that set it, and what it replaced.
template <class T>
struct Sourced {
    T value{};
    MetadataSource source{MetadataSource::None};
    /// Earlier values, oldest first, each with its source: a later source
    /// replaces the value but the record keeps what it overrode.
    std::vector<std::pair<T, MetadataSource>> overrides;

    [[nodiscard]] bool set() const { return source != MetadataSource::None; }
    /// Take ``v`` from ``src``, keeping the previous value in ``overrides``.
    void assign(T v, MetadataSource src) {
        if (set()) {
            overrides.emplace_back(value, source);
        }
        value = std::move(v);
        source = src;
    }
};

/// The final model of an earlier run (``process.json`` ``experiment``), as
/// ``run --from`` carries it forward. Lengths in Å / mm, angles in degrees.
struct PreviousModel {
    std::array<double, 6> cell{};
    int space_group{1};
    double wavelength_A{0.0};
    double distance_mm{0.0};
    std::pair<double, double> beam_mm{};
    std::pair<double, double> pixel_mm{};
    std::pair<double, double> tilt_twist_mrad{};
    /// Goniometer axis ``n = normalize(1, y, z)`` in the predictor frame.
    std::pair<double, double> spindle_yz{0.0, 0.0};
    double mosaicity_deg{0.0};
    /// MOSFLM [A] (row-major; rows lab X, Y, Z; columns a*, b*, c*), scaled
    /// by ``matrix_wavelength_A`` (A = λ·UB).
    std::array<double, 9> matrix{};
    double matrix_wavelength_A{0.0};
    /// Detector handedness the matrix was derived in (CONTROL ``INVERTX``).
    bool invertx{false};
};

/// Parameters ``--refine`` names (and ``all`` / ``none``).
inline constexpr const char* kRefinableParameters[] = {
    "orientation", "cell", "distance", "beam", "tilt_twist", "spindle_axis", "mosaicity"};

/// Inputs for one sweep of ``ProcessingLab run``.
struct ExperimentInputs {
    /// ``--image``: an HDF5/NeXus master, or one frame of a CBF/SMV sweep.
    std::optional<std::filesystem::path> image;
    std::optional<std::filesystem::path> xds_inp;
    std::optional<std::filesystem::path> xinfo;
    /// ``--sweep``: which ``.xinfo`` sweep (required if it has several).
    std::optional<std::string> sweep;
    /// ``--range FIRST:LAST`` (inclusive).
    std::optional<std::pair<int, int>> range;
    /// ``--xparm`` (or the GXPARM.XDS of ``--from``): cell, symmetry,
    /// geometry and orientation, above ``.xinfo`` and below the command line.
    std::optional<std::filesystem::path> xparm;
    /// Provenance of ``xparm``: ``Xparm``, or ``PreviousRun`` for ``--from``.
    MetadataSource xparm_source{MetadataSource::Xparm};
    /// Detector tilt and twist (mrad) from ``--from``'s ``process.json``
    /// (XPARM files do not carry them); provenance ``xparm_source``.
    std::optional<std::pair<double, double>> tilt_twist_mrad;
    /// ``--cell`` and ``--spacegroup``: the command line wins over every
    /// import and ``--from``. With a known orientation the matrix is rebuilt
    /// for this cell (same crystal orientation).
    std::optional<std::array<double, 6>> cell;
    std::optional<int> symmetry;
    /// ``--from`` (schema 2): the earlier run's final model, over the
    /// imports and below the command line. Version 1 runs use ``xparm``.
    std::optional<PreviousModel> previous;
    /// ``--refine``: the parameters PROCESS may refine (from
    /// ``kRefinableParameters``); the rest are held fixed. Without it, a
    /// known orientation refines ``orientation`` and re-estimates
    /// ``mosaicity``; otherwise everything is refined.
    std::optional<std::vector<std::string>> refine;
    /// ``--untrusted`` / ``--exclude-resolution`` / ``--exclude-ice`` as
    /// CONTROL lines, added to any from XDS.INP.
    std::vector<std::string> trusted_region_control;
};

/// The experiment once every source is merged, with per-field provenance.
///
/// Precedence per field, lowest to highest: image header, ``XDS.INP``,
/// ``.xinfo``, XPARM (``--xparm`` / ``--from``), command line. A source only overrides the fields it sets, so
/// an ``.xinfo`` without detector geometry keeps the header's.
struct ExperimentModel {
    Sourced<std::filesystem::path> image;  ///< HDF5 master or first frame.
    bool hdf5{false};                      ///< ``image`` holds every frame.
    std::filesystem::path directory;       ///< CBF/SMV: frame directory.
    std::string image_template;            ///< CBF/SMV: ``name_####.cbf``.
    Sourced<double> wavelength_A;
    Sourced<double> distance_mm;
    Sourced<std::pair<double, double>> beam_mm;
    Sourced<std::pair<double, double>> pixel_mm;
    Sourced<double> oscillation_deg;
    Sourced<std::array<double, 6>> cell;
    Sourced<int> symmetry;
    Sourced<std::pair<int, int>> frame_range;
    /// Orientation matrix (row-major) from an XPARM; when set, ``run`` skips
    /// autoindexing and refines only the orientation.
    Sourced<std::array<double, 9>> orientation;
    /// Detector tilt / twist (mrad), when an earlier run refined them.
    Sourced<std::pair<double, double>> tilt_twist_mrad;
    /// Goniometer axis ``(ay, az)`` from an earlier run.
    Sourced<std::pair<double, double>> spindle_yz;
    /// Mosaicity (°) carried from ``--from``; fixed or re-estimated as the
    /// refinement policy says.
    Sourced<double> mosaicity_deg;
    /// The parameters PROCESS refines (``kRefinableParameters`` names).
    std::vector<std::string> refine;
    int frames_available{0};  ///< Frames found on disk / in the master.
    int first_frame{1};       ///< First frame number on disk (CBF/SMV).
    /// First frame's header, for XDS.INP: detector size (px), detector id,
    /// overload (counts, 0 if unknown), φ start (°) and rotation-axis omega
    /// (°: 0 = axis along slow, 270 = along fast).
    int detector_nx{0};
    int detector_ny{0};
    std::string detector_id;
    double saturation_counts{0.0};
    double phi_start_deg{0.0};
    double rotation_axis_omega_deg{0.0};
    /// Scientifically meaningful disagreements between sources (the higher
    /// priority value is used; nothing is reconciled silently).
    std::vector<std::string> warnings;
    /// Values from imports/CLI, for CONTROL (header values are left to the
    /// session's own header defaults).
    ImportedSweepGeometry imported;
    /// CONTROL lines that set ``orientation`` (``INVERTX``, ``REFINE``,
    /// ``MATRIX``), after the imported geometry.
    std::vector<std::string> orientation_control;
    /// CONTROL lines for the refinement policy (``REFINE …``, ``MOSAIC``).
    std::vector<std::string> refinement_control;

    /// CONTROL lines: DIRECTORY/TEMPLATE for CBF/SMV, then imported geometry.
    [[nodiscard]] std::vector<std::string> control_lines() const;
    /// "Experiment metadata" block for the log.
    void write_summary(std::ostream& os) const;
    /// ``experiment`` section of ``input.json``: each field as
    /// ``{value, unit, source, overrides: [{value, source}, …]}``.
    [[nodiscard]] Json to_json() const;
};

/// Refuse a cell that the space group's crystal system does not allow
/// (e.g. a ≠ b for a tetragonal group).
///
/// :raises std::runtime_error: With the rule the cell breaks.
void check_cell_fits_spacegroup(const std::array<double, 6>& cell, int space_group);

/// Script mode: geometry set in a parsed (not run) CONTROL ``state`` that
/// differs from ``model`` — from ``--xparm`` or the script's keywords —
/// overrides it with provenance ``source``; differences are warned like
/// imports. Values the imports already supplied are unchanged.
void apply_control_state(
    ExperimentModel& model,
    const control::ControlState& state,
    MetadataSource source = MetadataSource::Control
);

/// Merge image header, ``XDS.INP``, ``.xinfo`` and CLI values for one sweep.
///
/// :param inputs: Command-line inputs (``image`` may come from an import).
/// :return: The resolved model.
/// :raises std::runtime_error: If no image source is given, the ``.xinfo``
///     sweep is ambiguous or missing, or the image cannot be read.
[[nodiscard]] ExperimentModel resolve_experiment(const ExperimentInputs& inputs);

/// Create a fresh output directory and return it.
///
/// With ``requested`` it must not exist yet (no silent reuse). Otherwise
/// ``parent/processing_YYYYMMDD_HHMMSS`` is created, with ``_2``, ``_3``, …
/// appended if another run took that name first (creation is atomic, so two
/// simultaneous jobs never share a directory).
///
/// :raises std::runtime_error: If ``requested`` exists or nothing can be made.
[[nodiscard]] std::filesystem::path create_output_directory(
    const std::optional<std::filesystem::path>& requested,
    const std::filesystem::path& parent,
    std::time_t now
);

}  // namespace mosflm::io
