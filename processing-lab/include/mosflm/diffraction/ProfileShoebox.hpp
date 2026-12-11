#pragma once

#include "mosflm/diffraction/StandardProfile.hpp"
#include "mosflm/geometry/UnitCell.hpp"

#include <cstdint>
#include <filesystem>
#include <mutex>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// One held-out peak-box capture for residual-map diagnosis.
///
/// Central φ slice carries the fit (``P``, background plane, ``k_fit``).
/// Optional adjacent frames fill ``D_stack`` / ``mask_stack`` so residuals
/// can be inspected through the rocking range with the same model.
struct ProfileShoeboxRecord {
    int id{-1};
    int h{};
    int k{};
    int l{};
    int batch{};
    double phi_deg{0.0};
    double fraction{1.0};
    double d_A{0.0};
    double x_mm{};
    double y_mm{};
    double xobs_px{};
    double yobs_px{};
    int col0{};
    int row0{};
    int side{};  ///< Peak box side (``2·half+1``).
    double I{};
    double SIGI{};
    double IPR{};
    double SIGIPR{};
    ProfileSource source{ProfileSource::Global};
    int nlearn{0};
    double gof{0.0};
    double pkratio{0.0};
    double bg_a{0.0};
    double bg_b{0.0};
    double bg_c{0.0};
    double bg_rms{0.0};
    /// LS amplitude: model pixel = ``B + k_fit · P`` (pre-LP).
    double k_fit{0.0};
    double volume{0.0};  ///< ΣP used for ``I = k · volume``.
    int n_masked{0};
    int n_overload{0};
    bool profile_ok{false};
    bool summation_invalid{false};
    int nphi{1};       ///< Stack depth (odd); centre at ``nphi/2``.
    int peak_frame{};  ///< Central batch / frame index.

    /// Central-slice peak arrays, length ``side*side`` (row-major, dr outer).
    std::vector<float> D;
    std::vector<std::uint8_t> mask;  ///< 1 = entered the LS fit.
    std::vector<float> P;

    /// Optional φ stack: ``nphi * side * side`` (centre slice matches ``D``).
    std::vector<float> D_stack;
    std::vector<std::uint8_t> mask_stack;
};

/// Stratified, thread-safe collector for ``PROFILE SHOEBOX``.
///
/// Accepts profile-ok observations from holdout-eval fits until per-shell
/// quotas fill (~2–4k total). Prioritises 20–6 Å with smaller mid/high
/// control samples.
class ProfileShoeboxCollector {
public:
    struct Config {
        int target_total{3000};
        int quota_low{1800};     ///< d > 6 Å
        int quota_mid{800};      ///< 2.5 ≥ d > 2.0
        int quota_high{400};     ///< 1.5 ≥ d > 1.3
        int quota_other{200};    ///< remaining shells
        int phi_margin{2};       ///< ±frames around peak → nφ = 2m+1
        double beam_x_px{0.0};
        double beam_y_px{0.0};
        UnitCell cell{};
        bool have_cell{false};
    };

    explicit ProfileShoeboxCollector(Config cfg);

    [[nodiscard]] const Config& config() const { return cfg_; }
    [[nodiscard]] std::size_t size() const;
    [[nodiscard]] bool empty() const { return size() == 0; }
    [[nodiscard]] std::vector<ProfileShoeboxRecord>& records();
    [[nodiscard]] const std::vector<ProfileShoeboxRecord>& records() const;

    /// Offer one fitted peak box. Returns true if kept.
    bool try_add(ProfileShoeboxRecord&& rec);

    /// Write ``index.csv`` + ``boxes.bin`` under ``dir``.
    void write(const std::filesystem::path& dir) const;

    [[nodiscard]] static const char* source_name(ProfileSource s);

private:
    enum class Shell : std::uint8_t { Low = 0, Mid, High, Other };

    [[nodiscard]] Shell shell_of(double d_A) const;
    [[nodiscard]] int& quota_left(Shell s);
    [[nodiscard]] int radius_bin(double xobs, double yobs) const;

    Config cfg_;
    mutable std::mutex mutex_;
    std::vector<ProfileShoeboxRecord> records_;
    int left_low_{0};
    int left_mid_{0};
    int left_high_{0};
    int left_other_{0};
    int next_id_{0};
    /// Soft balance: count kept per (shell, source).
    int source_count_[4][5]{};
};

/// Load records written by :meth:`ProfileShoeboxCollector::write` (tests /
/// tools). Returns empty on missing/corrupt files.
[[nodiscard]] std::vector<ProfileShoeboxRecord> read_profile_shoeboxes(
    const std::filesystem::path& dir
);

}  // namespace mosflm::diffraction
