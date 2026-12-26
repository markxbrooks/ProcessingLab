#pragma once

#include "mosflm/geometry/DetectorGeometry.hpp"
#include "mosflm/image/DiffractionImage.hpp"

#include <cstdint>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// INIT/DEFPIX-lite: circular + resolution trusted-pixel map for fine-pixel
/// detectors (Eiger). Untrusted pixels are excluded from background rims.
struct TrustedRegionSettings {
    /// Keep pixels inside this fraction of the panel half-diagonal (0–1).
    /// Ignored when ``cover_panel`` is true.
    double trusted_radius_frac{0.98};
    /// Trust the rectangular panel. The beam-centered circle misses the far
    /// corner when the beam is offset. ``dmin_A`` / ``dmax_A`` still apply.
    bool cover_panel{false};
    /// Resolution limits in Å (dmax, dmin); 0 disables that bound.
    double dmax_A{0.0};
    double dmin_A{0.0};
    /// Beam centre in mm (panel origin); if ≤0 use detector.beam_* or panel mid.
    double beam_x_mm{0.0};
    double beam_y_mm{0.0};
};

/// ``trusted[row * width + col]`` — 1 = use, 0 = reject.
[[nodiscard]] std::vector<std::uint8_t> build_trusted_mask(
    const image::DiffractionImage& image,
    const DetectorGeometry& detector,
    const TrustedRegionSettings& settings
);

/// Cache key for ``build_trusted_mask``'s result, over every input it reads.
///
/// Keyed on exact bit patterns, never a rounded value, so any change to the
/// geometry or the limits rebuilds. ``defpix_generation`` stands in for the
/// DEFPIX mask's identity: keying on the mask's address cannot work, because
/// ``ControlSession`` resets the owning ``shared_ptr`` before building the
/// next one and nothing else holds a reference, so a later allocation can
/// land on the freed address and a stale merged mask would be served for a
/// different DEFPIX result. A counter bumped on every reset and assignment
/// makes each mask a distinct key.
[[nodiscard]] inline std::string trusted_mask_cache_key(
    int width,
    int height,
    const DetectorGeometry& detector,
    const TrustedRegionSettings& settings,
    std::uint64_t defpix_generation,
    int defpix_width
) {
    const auto bits = [](double v) {
        std::uint64_t u = 0;
        static_assert(sizeof(u) == sizeof(v));
        std::memcpy(&u, &v, sizeof(u));
        return u;
    };
    std::ostringstream ks;
    ks << width << ':' << height << ':' << bits(detector.pixel_size_x_mm)
       << ':' << bits(detector.pixel_size_y_mm) << ':'
       << bits(detector.distance_mm) << ':' << bits(detector.wavelength_A)
       << ':' << bits(detector.beam_x_mm) << ':' << bits(detector.beam_y_mm)
       << ':' << bits(settings.trusted_radius_frac) << ':'
       << (settings.cover_panel ? 1 : 0) << ':' << bits(settings.dmin_A) << ':'
       << bits(settings.dmax_A) << ':' << bits(settings.beam_x_mm) << ':'
       << bits(settings.beam_y_mm) << ':' << defpix_generation << ':'
       << defpix_width;
    return ks.str();
}

[[nodiscard]] inline bool is_trusted(
    const std::vector<std::uint8_t>& mask,
    int width,
    int col,
    int row
) {
    if (mask.empty() || width <= 0) {
        return true;
    }
    const int h = static_cast<int>(mask.size()) / width;
    if (col < 0 || row < 0 || col >= width || row >= h) {
        return false;
    }
    return mask[static_cast<std::size_t>(row) * static_cast<std::size_t>(width) +
                static_cast<std::size_t>(col)] != 0;
}

}  // namespace mosflm::diffraction
