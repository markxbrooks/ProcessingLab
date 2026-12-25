#include "mosflm/diffraction/MeasurementBox.hpp"

#include "mosflm/diffraction/LpCorrection.hpp"
#include "mosflm/geometry/LabFrame.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdint>
#include <vector>

namespace mosflm::diffraction {
namespace {

inline std::int32_t pixel_at(
    const image::DiffractionImage& image,
    int col,
    int row
) {
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    if (col < 0 || row < 0 || col >= w || row >= h) {
        return 0;
    }
    return image.pixels[static_cast<std::size_t>(row) * static_cast<std::size_t>(w) +
                        static_cast<std::size_t>(col)];
}

void to_pixel(
    const DetectorGeometry& detector,
    const IntegrationSettings& settings,
    double x_mm,
    double y_mm,
    int& col,
    int& row
) {
    if (settings.mosflm_detector_axes) {
        double xdet = 0.0;
        double ydet = 0.0;
        mosflm::cpp_mm_to_mosflm_xdet_yscale(
            x_mm,
            y_mm,
            settings.image_beam_x_mm,
            settings.image_beam_y_mm,
            detector.pixel_size_x_mm,
            detector.pixel_size_y_mm,
            detector.yscale,
            xdet,
            ydet
        );
        col = static_cast<int>(std::lround(xdet));
        row = static_cast<int>(std::lround(ydet));
        return;
    }
    SummationIntegrator::mm_to_image_pixel(detector, x_mm, y_mm, col, row);
}

int derive_peak_half(
    const DetectorGeometry& detector,
    const MeasurementBoxSettings& box
) {
    if (box.peak_half_px >= 0) {
        return box.peak_half_px;
    }
    const double px = std::max(detector.pixel_size_x_mm, 1e-9);
    const double py = std::max(detector.pixel_size_y_mm, 1e-9);
    // Peak footprint ≈ half SEPARATION (mm → px), at least 2 px.
    const int hx = static_cast<int>(std::lround(0.5 * box.separation_x_mm / px));
    const int hy = static_cast<int>(std::lround(0.5 * box.separation_y_mm / py));
    return std::max(2, std::min(hx, hy));
}

}  // namespace (helpers above stay local)

void refine_centroid_com(
    const image::DiffractionImage& image,
    int& col,
    int& row,
    int half,
    double max_shift_px
) {
    if (half < 1 || max_shift_px <= 0.0) {
        return;
    }
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    double sum = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    double vmax = 0.0;
    int n_pix = 0;
    for (int dr = -half; dr <= half; ++dr) {
        for (int dc = -half; dc <= half; ++dc) {
            const int c = col + dc;
            const int r = row + dr;
            if (c < 0 || r < 0 || c >= w || r >= h) {
                continue;
            }
            const auto idx =
                static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                static_cast<std::size_t>(c);
            const double v = static_cast<double>(image.pixels[idx]);
            if (v <= 0.0) {
                continue;
            }
            sum += v;
            sx += v * static_cast<double>(c);
            sy += v * static_cast<double>(r);
            vmax = std::max(vmax, v);
            ++n_pix;
        }
    }
    if (sum < 1e-6 || n_pix < 4) {
        return;
    }
    // Skip weak / flat windows — COM walks to noise and hurts I correlation.
    const double mean = sum / static_cast<double>(n_pix);
    if (!(vmax > 1.5 * mean + 1.0)) {
        return;
    }
    const double c_new = sx / sum;
    const double r_new = sy / sum;
    const double dx = c_new - static_cast<double>(col);
    const double dy = r_new - static_cast<double>(row);
    const double shift = std::hypot(dx, dy);
    if (shift > max_shift_px) {
        const double s = max_shift_px / shift;
        col = static_cast<int>(std::lround(static_cast<double>(col) + dx * s));
        row = static_cast<int>(std::lround(static_cast<double>(row) + dy * s));
    } else {
        col = static_cast<int>(std::lround(c_new));
        row = static_cast<int>(std::lround(r_new));
    }
}

namespace {

bool in_neighbour_peak(
    int c,
    int r,
    int peak_half,
    const std::vector<int>& neigh_cols,
    const std::vector<int>& neigh_rows
) {
    for (std::size_t k = 0; k < neigh_cols.size(); ++k) {
        if (std::abs(c - neigh_cols[k]) <= peak_half &&
            std::abs(r - neigh_rows[k]) <= peak_half) {
            return true;
        }
    }
    return false;
}

struct BgSample {
    double p{};
    double q{};
    double od{};
};

std::vector<BgSample> collect_bg_samples(
    const image::DiffractionImage& image,
    int c0,
    int r0,
    int peak_half,
    int outer,
    const std::vector<int>& neigh_cols,
    const std::vector<int>& neigh_rows,
    const std::vector<std::uint8_t>* trusted_mask = nullptr,
    int trusted_width = 0
) {
    std::vector<BgSample> samples;
    samples.reserve(static_cast<std::size_t>((2 * outer + 1) * (2 * outer + 1)));
    const int w = image.metadata.width;
    for (int dr = -outer; dr <= outer; ++dr) {
        for (int dc = -outer; dc <= outer; ++dc) {
            if (std::abs(dr) <= peak_half && std::abs(dc) <= peak_half) {
                continue;
            }
            const int c = c0 + dc;
            const int r = r0 + dr;
            if (c < 0 || r < 0 || c >= w || r >= image.metadata.height) {
                continue;
            }
            if (trusted_mask != nullptr && trusted_width > 0 &&
                !trusted_mask->empty()) {
                const auto idx =
                    static_cast<std::size_t>(r) *
                        static_cast<std::size_t>(trusted_width) +
                    static_cast<std::size_t>(c);
                if (idx >= trusted_mask->size() || (*trusted_mask)[idx] == 0) {
                    continue;
                }
            }
            if (in_neighbour_peak(c, r, peak_half, neigh_cols, neigh_rows)) {
                continue;
            }
            // Masked (−1) / overloaded (−2) pixels are not background.
            if (pixel_at(image, c, r) < 0) {
                continue;
            }
            samples.push_back(
                {static_cast<double>(dc), static_cast<double>(dr),
                 static_cast<double>(pixel_at(image, c, r))}
            );
        }
    }
    return samples;
}

BackgroundPlane solve_plane(const std::vector<BgSample>& samples) {
    BackgroundPlane out;
    out.n_used = static_cast<int>(samples.size());
    if (samples.empty()) {
        return out;
    }
    double spp = 0, sqq = 0, spq = 0, sp = 0, sq = 0, sn = 0;
    double spod = 0, sqod = 0, sod = 0;
    for (const auto& s : samples) {
        spp += s.p * s.p;
        sqq += s.q * s.q;
        spq += s.p * s.q;
        sp += s.p;
        sq += s.q;
        sn += 1.0;
        spod += s.p * s.od;
        sqod += s.q * s.od;
        sod += s.od;
    }
    if (sn < 6.0) {
        out.c = sod / sn;
        out.ok = true;
        return out;
    }
    const double det =
        spp * (sqq * sn - sq * sq) - spq * (spq * sn - sq * sp) +
        sp * (spq * sq - sqq * sp);
    if (std::fabs(det) < 1e-12) {
        out.c = sod / sn;
        out.ok = true;
        return out;
    }
    out.a = (spod * (sqq * sn - sq * sq) - spq * (sqod * sn - sq * sod) +
             sp * (sqod * sq - sqq * sod)) /
            det;
    out.b = (spp * (sqod * sn - sq * sod) - spod * (spq * sn - sq * sp) +
             sp * (spq * sod - sqod * sp)) /
            det;
    out.c = (spp * (sqq * sod - sqod * sq) - spq * (spq * sod - sqod * sp) +
             spod * (spq * sq - sqq * sp)) /
            det;
    out.ok = true;
    return out;
}

}  // namespace

double poisson_upper_limit(double lambda, double nsigma) {
    const double mu = std::max(lambda, 1e-6);
    if (mu > 100.0) {
        return mu + nsigma * std::sqrt(mu);
    }
    const double p = 0.5 * std::erfc(nsigma / std::sqrt(2.0));
    double term = std::exp(-mu);  // P(X = 0)
    double cdf = term;
    int k = 0;
    while (1.0 - cdf >= p && k < 1000) {
        ++k;
        term *= mu / static_cast<double>(k);
        cdf += term;
    }
    return static_cast<double>(k);
}

BackgroundPlane fit_background_plane(
    const image::DiffractionImage& image,
    int c0,
    int r0,
    int peak_half,
    int outer,
    const std::vector<int>& neigh_cols,
    const std::vector<int>& neigh_rows,
    double reject_nsigma,
    const std::vector<std::uint8_t>* trusted_mask,
    int trusted_width
) {
    auto samples = collect_bg_samples(
        image, c0, r0, peak_half, outer, neigh_cols, neigh_rows, trusted_mask,
        trusted_width
    );
    const int n0 = static_cast<int>(samples.size());
    BackgroundPlane plane = solve_plane(samples);
    if (!plane.ok) {
        plane.n_rejected = 0;
        return plane;
    }

    if (reject_nsigma > 0.0 && samples.size() >= 6) {
        for (int pass = 0; pass < 3; ++pass) {
            std::vector<double> resid;
            resid.reserve(samples.size());
            for (const auto& s : samples) {
                resid.push_back(s.od - plane.at(s.p, s.q));
            }
            double mean = 0.0;
            for (double v : resid) {
                mean += v;
            }
            mean /= static_cast<double>(resid.size());
            double var = 0.0;
            for (double v : resid) {
                const double d = v - mean;
                var += d * d;
            }
            const double sd =
                std::sqrt(var / static_cast<double>(resid.size()));
            if (sd < 1e-9) {
                break;
            }
            // High outliers only (zingers, neighbour tails): low counts are
            // genuine background on sparse photon-counting detectors.
            std::vector<BgSample> kept;
            kept.reserve(samples.size());
            for (std::size_t i = 0; i < samples.size(); ++i) {
                const double model = samples[i].od - resid[i];
                const double lim = std::max(
                    model + mean + reject_nsigma * sd,
                    poisson_upper_limit(model, reject_nsigma)
                );
                if (samples[i].od <= lim) {
                    kept.push_back(samples[i]);
                }
            }
            if (kept.size() == samples.size() || kept.size() < 6) {
                samples.swap(kept);
                break;
            }
            samples.swap(kept);
            plane = solve_plane(samples);
            if (!plane.ok) {
                break;
            }
        }
    }

    plane.n_rejected = n0 - static_cast<int>(samples.size());
    plane.n_used = static_cast<int>(samples.size());
    if (!samples.empty()) {
        double ss = 0.0;
        for (const auto& s : samples) {
            const double d = s.od - plane.at(s.p, s.q);
            ss += d * d;
        }
        plane.rms = std::sqrt(ss / static_cast<double>(samples.size()));
    }
    return plane;
}

SpotExtentEstimator::SpotExtentEstimator(
    int window_half, double min_snr, double threshold_frac, std::size_t min_spots
)
    : R_(std::max(window_half, 3)),
      min_snr_(min_snr),
      threshold_frac_(threshold_frac),
      min_spots_(min_spots) {
    const auto cells = static_cast<std::size_t>((2 * R_ + 1) * (2 * R_ + 1));
    all_.avg.assign(cells, 0.0);
    all_.cnt.assign(cells, 0.0);
    bins_.assign(6, all_);
}

void SpotExtentEstimator::add(
    const image::DiffractionImage& image,
    const std::vector<std::pair<double, double>>& centres_px,
    const std::vector<std::pair<double, double>>* others
) {
    if (centres_px.empty()) {
        return;
    }
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    const int R = R_;
    const int side = 2 * R + 1;
    const auto at = [&](int c, int r) {
        return image.pixels[static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                            static_cast<std::size_t>(c)];
    };
    const auto sum3 = [&](int c, int r) {
        double t = 0.0;
        for (int k = -1; k <= 1; ++k) {
            for (int m = -1; m <= 1; ++m) {
                t += static_cast<double>(std::max<std::int32_t>(at(c + m, r + k), 0));
            }
        }
        return t;
    };
    // Voronoi mask: a window pixel belongs to this spot only if no other
    // predicted spot is nearer, so neighbours (insulin ~24 px apart) cannot
    // grow the enclosed-flux curve. Hash all centres on a grid of side.
    std::vector<std::pair<double, double>> all_c(centres_px);
    if (others != nullptr) {
        all_c.insert(all_c.end(), others->begin(), others->end());
    }
    const int gcell = side;
    const int gw = w / gcell + 1;
    const int gh = h / gcell + 1;
    std::vector<std::vector<int>> grid(static_cast<std::size_t>(gw * gh));
    for (int k = 0; k < static_cast<int>(all_c.size()); ++k) {
        const int gx = std::clamp(static_cast<int>(all_c[static_cast<std::size_t>(k)].first) / gcell, 0, gw - 1);
        const int gy = std::clamp(static_cast<int>(all_c[static_cast<std::size_t>(k)].second) / gcell, 0, gh - 1);
        grid[static_cast<std::size_t>(gy * gw + gx)].push_back(k);
    }
    std::vector<char> own(static_cast<std::size_t>(side * side), 1);
    std::vector<int> near;
    std::vector<double> win;
    std::vector<double> sorted;
    for (const auto& [col, row] : centres_px) {
        const int c0 = static_cast<int>(std::lround(col));
        const int r0 = static_cast<int>(std::lround(row));
        if (c0 - R - 4 < 0 || r0 - R - 4 < 0 || c0 + R + 4 >= w || r0 + R + 4 >= h) {
            continue;
        }
        // Re-centre on the 3×3 maximum within ±3 px of the prediction.
        int pc = c0;
        int pr = r0;
        double best = -1.0;
        for (int dr = -3; dr <= 3; ++dr) {
            for (int dc = -3; dc <= 3; ++dc) {
                const double t = sum3(c0 + dc, r0 + dr);
                if (t > best) {
                    best = t;
                    pc = c0 + dc;
                    pr = r0 + dr;
                }
            }
        }
        win.clear();
        bool masked = false;
        for (int r = pr - R; r <= pr + R; ++r) {
            for (int c = pc - R; c <= pc + R; ++c) {
                const std::int32_t v = at(c, r);
                masked |= v < 0 && std::abs(c - pc) <= 3 && std::abs(r - pr) <= 3;
                win.push_back(static_cast<double>(std::max<std::int32_t>(v, 0)));
            }
        }
        if (masked) {
            continue;
        }
        near.clear();
        {
            const int gx = std::clamp(static_cast<int>(col) / gcell, 0, gw - 1);
            const int gy = std::clamp(static_cast<int>(row) / gcell, 0, gh - 1);
            for (int yy = std::max(gy - 1, 0); yy <= std::min(gy + 1, gh - 1); ++yy) {
                for (int xx = std::max(gx - 1, 0); xx <= std::min(gx + 1, gw - 1); ++xx) {
                    for (int k : grid[static_cast<std::size_t>(yy * gw + xx)]) {
                        const auto& o = all_c[static_cast<std::size_t>(k)];
                        if (std::hypot(o.first - col, o.second - row) > 1e-6) {
                            near.push_back(k);
                        }
                    }
                }
            }
        }
        for (int dr = -R; dr <= R; ++dr) {
            for (int dc = -R; dc <= R; ++dc) {
                const double x = pc + dc;
                const double y = pr + dr;
                const double d_own = std::hypot(x - col, y - row);
                bool mine = true;
                for (int k : near) {
                    const auto& o = all_c[static_cast<std::size_t>(k)];
                    if (std::hypot(x - o.first, y - o.second) < d_own) {
                        mine = false;
                        break;
                    }
                }
                own[static_cast<std::size_t>((dr + R) * side + (dc + R))] = mine ? 1 : 0;
            }
        }
        // Background: the window median, robust to neighbours and spot
        // pixels; on sparse photon-counting frames (median < 10 counts,
        // mostly 0s) the median sits below the mean and left a pedestal
        // that grew the box with its area, so there use the outer ring's
        // mean (≥ R−2 from the centre) with one Poisson-limit clip.
        sorted = win;
        auto mid = sorted.begin() + static_cast<std::ptrdiff_t>(sorted.size() / 2);
        std::nth_element(sorted.begin(), mid, sorted.end());
        double bg = *mid;
        if (bg < 10.0) {
        double bsum = 0.0;
        int bn = 0;
        for (int dr = -R; dr <= R; ++dr) {
            for (int dc = -R; dc <= R; ++dc) {
                if (std::max(std::abs(dc), std::abs(dr)) >= R - 2) {
                    bsum += win[static_cast<std::size_t>((dr + R) * side + (dc + R))];
                    ++bn;
                }
            }
        }
        bg = bn > 0 ? bsum / bn : 0.0;
        const double clip = poisson_upper_limit(bg, 3.0);
        bsum = 0.0;
        bn = 0;
        for (int dr = -R; dr <= R; ++dr) {
            for (int dc = -R; dc <= R; ++dc) {
                const double v = win[static_cast<std::size_t>((dr + R) * side + (dc + R))];
                if (std::max(std::abs(dc), std::abs(dr)) >= R - 2 && v <= clip) {
                    bsum += v;
                    ++bn;
                }
            }
        }
        if (bn > 0) {
            bg = bsum / bn;
        }
        }
        const double signal = best - 9.0 * bg;
        const double snr = signal / std::sqrt(9.0 * std::max(bg, 1.0));
        const auto deposit = [&](Acc& acc) {
            for (std::size_t k = 0; k < win.size(); ++k) {
                if (own[k]) {
                    acc.avg[k] += (win[k] - bg) / signal;
                    acc.cnt[k] += 1.0;
                }
            }
            ++acc.n;
        };
        if (snr >= min_snr_) {
            deposit(all_);
            if (axis_) {
                const int nb = static_cast<int>(bins_.size());
                const int b = std::clamp(static_cast<int>(axis_->distance(pc, pr) / max_distance_ * nb), 0, nb - 1);
                deposit(bins_[static_cast<std::size_t>(b)]);
            }
            if (nx_ > 0 && ny_ > 0 && det_w_ > 0 && det_h_ > 0) {
                const int ix = std::clamp(pc * nx_ / det_w_, 0, nx_ - 1);
                const int iy = std::clamp(pr * ny_ / det_h_, 0, ny_ - 1);
                deposit(grid_[static_cast<std::size_t>(iy * nx_ + ix)]);
            }
            if (!radial_.empty() && rad_max_ > 0.0) {
                const double dx = static_cast<double>(pc) - rad_bx_;
                const double dy = static_cast<double>(pr) - rad_by_;
                const auto nb = static_cast<int>(radial_.size());
                const int b = std::clamp(
                    static_cast<int>(std::hypot(dx, dy) / rad_max_ * nb), 0, nb - 1
                );
                deposit(radial_[static_cast<std::size_t>(b)]);
            }
        }
    }
}

void SpotExtentEstimator::set_beam_radial(
    double beam_col, double beam_row, int nbins, double r_max
) {
    rad_bx_ = beam_col;
    rad_by_ = beam_row;
    rad_max_ = r_max;
    Acc blank;
    blank.avg.assign(all_.avg.size(), 0.0);
    blank.cnt.assign(all_.cnt.size(), 0.0);
    radial_.assign(static_cast<std::size_t>(std::max(nbins, 1)), blank);
}

std::optional<RadialSigmaMap> SpotExtentEstimator::sigma_radial() const {
    if (radial_.empty() || !(rad_max_ > 0.0)) {
        return std::nullopt;
    }
    const auto g = extent_of(all_, min_spots_);
    if (!g) {
        return std::nullopt;
    }
    RadialSigmaMap out;
    out.beam_col = rad_bx_;
    out.beam_row = rad_by_;
    out.r_max = rad_max_;
    out.sigma_overall = 0.5 * (g->sigma_x + g->sigma_y);
    // Same quorum as the 5×5 regional boxes: a bin short of it is left
    // unmeasured and filled from its neighbours in :meth:`RadialSigmaMap::at`.
    const std::size_t min_bin = std::max<std::size_t>(min_spots_ / 4, 4);
    out.sigma.reserve(radial_.size());
    for (const auto& bin : radial_) {
        const auto reg = extent_of(bin, min_bin);
        out.sigma.push_back(reg ? 0.5 * (reg->sigma_x + reg->sigma_y) : -1.0);
    }
    if (!(out.sigma_overall > 0.0)) {
        return std::nullopt;
    }
    // Carry the trend past the last bin that had five strong spots.
    //
    // Without this the curve holds its last value over the whole outer
    // region -- on thaumatin everything past 2.0 Å -- and a σ that is
    // *constant* over a slot normalises nothing: it is one scale factor on
    // every offset, and the profile fit is invariant to that. The
    // normalisation would quietly stop working exactly where the learners
    // run out and the shells that need it most are. A line through the
    // outer half of the measured bins carries the growth on; it is never
    // allowed to fall below the last measurement, because σ grows with 2θ.
    const auto nb = static_cast<int>(out.sigma.size());
    const auto radius_of = [&](int i) {
        return (static_cast<double>(i) + 0.5) / static_cast<double>(nb) *
               out.r_max;
    };
    int first = -1;
    int last = -1;
    for (int i = 0; i < nb; ++i) {
        if (out.sigma[static_cast<std::size_t>(i)] > 0.0) {
            if (first < 0) {
                first = i;
            }
            last = i;
        }
    }
    if (first >= 0 && last > first && last + 1 < nb) {
        const int from = first + (last - first) / 2;
        double n = 0.0;
        double sx = 0.0;
        double sy = 0.0;
        double sxx = 0.0;
        double sxy = 0.0;
        for (int i = from; i <= last; ++i) {
            const double sg = out.sigma[static_cast<std::size_t>(i)];
            if (!(sg > 0.0)) {
                continue;
            }
            const double x = radius_of(i);
            n += 1.0;
            sx += x;
            sy += sg;
            sxx += x * x;
            sxy += x * sg;
        }
        const double det = n * sxx - sx * sx;
        if (n >= 3.0 && std::fabs(det) > 1e-9) {
            const double slope = std::max((n * sxy - sx * sy) / det, 0.0);
            const double icept = (sy - slope * sx) / n;
            const double floor_sig = out.sigma[static_cast<std::size_t>(last)];
            for (int i = last + 1; i < nb; ++i) {
                out.sigma[static_cast<std::size_t>(i)] =
                    std::max(icept + slope * radius_of(i), floor_sig);
            }
            out.n_measured = last + 1 - first;
        }
    }
    return out;
}

double RadialSigmaMap::at(double col, double row) const {
    if (empty() || !(r_max > 0.0)) {
        return sigma_overall;
    }
    const auto nb = static_cast<int>(sigma.size());
    const double r = std::hypot(col - beam_col, row - beam_row);
    // Bin centres sit at (i + 0.5)·r_max/nb, so u is the position on the
    // centre lattice; the ends hold the first / last populated bin.
    const double u = r / r_max * nb - 0.5;
    const int i0 = static_cast<int>(std::floor(u));
    const auto nearest = [&](int from, int step) {
        for (int i = from; i >= 0 && i < nb; i += step) {
            if (sigma[static_cast<std::size_t>(i)] > 0.0) {
                return sigma[static_cast<std::size_t>(i)];
            }
        }
        return -1.0;
    };
    const double a = i0 < 0 ? -1.0 : nearest(std::min(i0, nb - 1), -1);
    const double b = i0 + 1 >= nb ? -1.0 : nearest(std::max(i0 + 1, 0), 1);
    if (a > 0.0 && b > 0.0) {
        // Only interpolate between the two bins that actually bracket r;
        // past the ends (or across a run of empty bins) hold the nearer one.
        if (sigma[static_cast<std::size_t>(i0)] > 0.0 &&
            sigma[static_cast<std::size_t>(i0 + 1)] > 0.0) {
            const double f = u - i0;
            return (1.0 - f) * a + f * b;
        }
        return (u - i0) < 0.5 ? a : b;
    }
    if (a > 0.0) {
        return a;
    }
    if (b > 0.0) {
        return b;
    }
    const double outward = nearest(0, 1);
    return outward > 0.0 ? outward : sigma_overall;
}

std::optional<SpotExtent> SpotExtentEstimator::extent_of(
    const Acc& acc_in, std::size_t min_spots
) const {
    if (acc_in.n < min_spots || acc_in.n == 0) {
        return std::nullopt;
    }
    // Per-cell mean over the spots that own the cell (Voronoi mask).
    Acc acc = acc_in;
    for (std::size_t k = 0; k < acc.avg.size(); ++k) {
        acc.avg[k] = acc.cnt[k] > 0.0 ? acc.avg[k] / acc.cnt[k] : 0.0;
    }
    const int R = R_;
    const int side = 2 * R + 1;
    const auto centre = static_cast<std::size_t>(R * side + R);
    const double cut = threshold_frac_ * acc.avg[centre];
    std::vector<char> in(acc.avg.size(), 0);
    std::vector<int> stack{static_cast<int>(centre)};
    in[centre] = 1;
    SpotExtent out;
    out.n_spots = acc.n;
    double sw = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, syy = 0.0;
    while (!stack.empty()) {
        const int k = stack.back();
        stack.pop_back();
        const int dc = k % side - R;
        const int dr = k / side - R;
        out.half_x = std::max(out.half_x, std::abs(dc));
        out.half_y = std::max(out.half_y, std::abs(dr));
        const double v = acc.avg[static_cast<std::size_t>(k)];
        sw += v;
        sx += v * dc;
        sy += v * dr;
        sxx += v * dc * dc;
        syy += v * dr * dr;
        const int nb[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
        for (const auto& d : nb) {
            const int c = dc + d[0];
            const int r = dr + d[1];
            if (std::abs(c) > R || std::abs(r) > R) {
                continue;
            }
            const auto q = static_cast<std::size_t>((r + R) * side + (c + R));
            if (!in[q] && acc.avg[q] >= cut) {
                in[q] = 1;
                stack.push_back(static_cast<int>(q));
            }
        }
    }
    if (sw > 0.0) {
        const double mx = sx / sw;
        const double my = sy / sw;
        out.sigma_x = std::sqrt(std::max(sxx / sw - mx * mx, 0.0));
        out.sigma_y = std::sqrt(std::max(syy / sw - my * my, 0.0));
    }
    // Integration box from the spot σ (MOSFLM / XDS size the box from the
    // spot): ±(2σ̄ + 1 px), σ̄ the mean of the two axes, the extra pixel for
    // spots that grow away from the beam. Threshold and enclosed-flux rules
    // were each thrown off by a background pedestal on one detector (Eiger
    // sparse counts, Pilatus integer medians); the strong-spot σ is stable.
    // The square box follows the mean σ, not the larger: 76c1b's spots are
    // 0.7 × 1.6 px and an 11×11 box cost CC½ 4 points against 7×7.
    // Thaumatin 7×7, insulin 13×13, 76c1b 9×9.
    out.half_box =
        static_cast<int>(std::ceil(2.0 * 0.5 * (out.sigma_x + out.sigma_y))) + 1;
    return out;
}

std::optional<SpotExtent> SpotExtentEstimator::result() const {
    auto out = extent_of(all_, min_spots_);
    if (!out || grid_.empty()) {
        return out;
    }
    // Regional σ: size the box for the worst tile (detector corners on
    // thaumatin need ~11×11 while the beam-centre mean is 7×7).
    out->half_box_max = out->half_box;
    out->sigma_max = 0.5 * (out->sigma_x + out->sigma_y);
    for (const auto& cell : grid_) {
        const auto reg = extent_of(cell, std::max<std::size_t>(min_spots_ / 4, 4));
        if (!reg) {
            continue;
        }
        const double sig = 0.5 * (reg->sigma_x + reg->sigma_y);
        if (sig > out->sigma_max) {
            out->sigma_max = sig;
            out->half_box_max = reg->half_box;
        }
    }
    return out;
}

double SpotExtentEstimator::enclosed_fraction(const Acc& acc, int half_box) const {
    const int R = R_;
    const int side = 2 * R + 1;
    const int outer = std::max(R - 3, half_box);
    double box = 0.0;
    double total = 0.0;
    for (int dr = -outer; dr <= outer; ++dr) {
        for (int dc = -outer; dc <= outer; ++dc) {
            const auto k = static_cast<std::size_t>((dr + R) * side + (dc + R));
            const double v = acc.cnt[k] > 0.0 ? acc.avg[k] / acc.cnt[k] : 0.0;
            total += v;
            if (std::abs(dc) <= half_box && std::abs(dr) <= half_box) {
                box += v;
            }
        }
    }
    // Store the true enclosed fraction (tiny floor only for numerics). The
    // intensity 1/f boost is capped at apply time in ProcessPipeline.
    return total > 0.0 ? std::clamp(box / total, 0.05, 1.0) : 1.0;
}

void SpotExtentEstimator::set_axis(const RotationAxisLine& axis, int width, int height) {
    axis_ = axis;
    // The farthest a pixel can be from the axis line.
    max_distance_ = std::max({axis.distance(0, 0), axis.distance(width, height), 1.0});
    det_w_ = width;
    det_h_ = height;
}

void SpotExtentEstimator::set_grid(int nx, int ny, int width, int height) {
    nx_ = std::max(nx, 1);
    ny_ = std::max(ny, 1);
    det_w_ = width;
    det_h_ = height;
    Acc blank;
    blank.avg.assign(all_.avg.size(), 0.0);
    blank.cnt.assign(all_.cnt.size(), 0.0);
    grid_.assign(static_cast<std::size_t>(nx_ * ny_), blank);
}

std::optional<ApertureMap> SpotExtentEstimator::aperture(int half_box) const {
    if (all_.n < min_spots_) {
        return std::nullopt;
    }
    ApertureMap map;
    map.half_box = half_box;
    map.overall = enclosed_fraction(all_, half_box);
    map.detector_width = det_w_;
    map.detector_height = det_h_;
    if (axis_) {
        map.axis = *axis_;
        map.max_distance = max_distance_;
    }
    const bool use_grid = nx_ > 1 && ny_ > 1 && !grid_.empty();
    if (!use_grid && !axis_) {
        return std::nullopt;
    }
    const std::vector<Acc>& cells = use_grid ? grid_ : bins_;
    if (use_grid) {
        map.n_bins_x = nx_;
        map.n_bins_y = ny_;
    } else {
        map.n_bins_x = static_cast<int>(bins_.size());
        map.n_bins_y = 1;
    }
    const std::size_t min_cell =
        use_grid ? std::max<std::size_t>(min_spots_ / 4, 4) : min_spots_;
    std::vector<int> measured;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        map.n_spots.push_back(cells[i].n);
        map.fraction.push_back(
            cells[i].n >= min_cell ? enclosed_fraction(cells[i], half_box) : -1.0
        );
        if (map.fraction.back() >= 0.0) {
            measured.push_back(static_cast<int>(i));
        }
    }
    // Empty cells take the nearest measured neighbour (2D chessboard / 1D).
    for (std::size_t i = 0; i < map.fraction.size(); ++i) {
        if (map.fraction[i] >= 0.0) {
            continue;
        }
        if (measured.empty()) {
            map.fraction[i] = map.overall;
            continue;
        }
        const int ix = use_grid ? static_cast<int>(i) % nx_ : static_cast<int>(i);
        const int iy = use_grid ? static_cast<int>(i) / nx_ : 0;
        const int near = *std::min_element(
            measured.begin(), measured.end(), [&](int a, int b) {
                const int ax = use_grid ? a % nx_ : a;
                const int ay = use_grid ? a / nx_ : 0;
                const int bx = use_grid ? b % nx_ : b;
                const int by = use_grid ? b / nx_ : 0;
                const int da = std::abs(ax - ix) + std::abs(ay - iy);
                const int db = std::abs(bx - ix) + std::abs(by - iy);
                return da < db;
            }
        );
        map.fraction[i] = map.fraction[static_cast<std::size_t>(near)];
    }
    return map;
}

int HalfBoxMap::at(double col, double row) const {
    if (half_box.empty() || n_bins_x < 1 || n_bins_y < 1 ||
        detector_width < 1 || detector_height < 1) {
        return fallback;
    }
    const int ix = std::clamp(
        static_cast<int>(col) * n_bins_x / detector_width, 0, n_bins_x - 1
    );
    const int iy = std::clamp(
        static_cast<int>(row) * n_bins_y / detector_height, 0, n_bins_y - 1
    );
    return half_box[static_cast<std::size_t>(iy * n_bins_x + ix)];
}

void SpotExtentEstimator::set_divergence_gradient(
    double distance_mm, double pixel_mm
) {
    div_distance_mm_ = distance_mm;
    div_pixel_mm_ = pixel_mm;
}

std::optional<HalfBoxMap> SpotExtentEstimator::half_box_map() const {
    if (nx_ < 1 || ny_ < 1 || grid_.empty() || det_w_ < 1 || det_h_ < 1) {
        return std::nullopt;
    }
    HalfBoxMap map;
    map.n_bins_x = nx_;
    map.n_bins_y = ny_;
    map.detector_width = det_w_;
    map.detector_height = det_h_;
    if (const auto g = extent_of(all_, min_spots_)) {
        map.fallback = std::clamp(g->half_box, 2, 14);
    }
    // Fewer spots per cell so corner tiles can diverge from the beam-centre
    // 7×7 (thaumatin stayed uniform when min_cell was max(n/2, 8)).
    const std::size_t min_cell = std::max<std::size_t>(min_spots_ / 4, 4);
    std::vector<int> measured;
    for (std::size_t i = 0; i < grid_.size(); ++i) {
        const auto reg = extent_of(grid_[i], min_cell);
        if (reg) {
            map.half_box.push_back(std::clamp(reg->half_box, 2, 14));
            measured.push_back(static_cast<int>(i));
        } else {
            map.half_box.push_back(-1);
        }
    }
    for (std::size_t i = 0; i < map.half_box.size(); ++i) {
        if (map.half_box[i] >= 0) {
            continue;
        }
        if (measured.empty()) {
            map.half_box[i] = map.fallback;
            continue;
        }
        const int ix = static_cast<int>(i) % nx_;
        const int iy = static_cast<int>(i) / nx_;
        const int near = *std::min_element(
            measured.begin(), measured.end(), [&](int a, int b) {
                const int ax = a % nx_;
                const int ay = a / nx_;
                const int bx = b % nx_;
                const int by = b / nx_;
                return std::abs(ax - ix) + std::abs(ay - iy) <
                       std::abs(bx - ix) + std::abs(by - iy);
            }
        );
        const int near_half = map.half_box[static_cast<std::size_t>(near)];
        map.half_box[i] = near_half;

        // Scale along the divergence gradient rather than copying flat. g(r)
        // is the radial footprint of a fixed angular spread, |r|^2 / D; only
        // its ratio is used so sigma_D cancels. Shrinking is permitted as
        // well as growing: an unsampled tile nearer the beam than its
        // reference genuinely subtends less.
        if (div_distance_mm_ > 0.0 && div_pixel_mm_ > 0.0 &&
            rad_max_ > 0.0) {
            const auto g_of = [&](std::size_t tile) {
                const int tx = static_cast<int>(tile) % nx_;
                const int ty = static_cast<int>(tile) / nx_;
                const double col = (static_cast<double>(tx) + 0.5) *
                                   static_cast<double>(det_w_) /
                                   static_cast<double>(nx_);
                const double row = (static_cast<double>(ty) + 0.5) *
                                   static_cast<double>(det_h_) /
                                   static_cast<double>(ny_);
                const double r_mm =
                    std::hypot(col - rad_bx_, row - rad_by_) * div_pixel_mm_;
                const double r_abs = std::hypot(div_distance_mm_, r_mm);
                return r_abs * r_abs / div_distance_mm_;
            };
            const double g_near = g_of(static_cast<std::size_t>(near));
            if (g_near > 0.0) {
                const double scaled =
                    static_cast<double>(near_half) * g_of(i) / g_near;
                map.half_box[i] =
                    std::clamp(static_cast<int>(std::lround(scaled)), 2, 14);
            }
        }
    }
    return map;
}

std::optional<ApertureMap> SpotExtentEstimator::aperture(
    const HalfBoxMap& half_boxes
) const {
    if (all_.n < min_spots_ || half_boxes.half_box.empty()) {
        return std::nullopt;
    }
    // Build with the fallback half first, then overwrite each tile's
    // fraction using that tile's own peak box.
    auto map = aperture(half_boxes.fallback);
    if (!map || map->n_bins_x != half_boxes.n_bins_x ||
        map->n_bins_y != half_boxes.n_bins_y || grid_.size() != half_boxes.half_box.size()) {
        return map;
    }
    const std::size_t min_cell = std::max<std::size_t>(min_spots_ / 4, 4);
    for (std::size_t i = 0; i < grid_.size(); ++i) {
        if (grid_[i].n < min_cell) {
            continue;
        }
        map->fraction[i] =
            enclosed_fraction(grid_[i], half_boxes.half_box[i]);
    }
    return map;
}

double ApertureMap::at(double col, double row) const {
    const int nb = static_cast<int>(fraction.size());
    if (nb == 0) {
        return overall;
    }
    if (n_bins_x > 1 && n_bins_y > 1 && detector_width > 0 &&
        detector_height > 0) {
        // Bilinear on bin centres; clamp outside the outer centres.
        const double fx = std::clamp(
            col / static_cast<double>(detector_width) * n_bins_x - 0.5, 0.0,
            n_bins_x - 1.0
        );
        const double fy = std::clamp(
            row / static_cast<double>(detector_height) * n_bins_y - 0.5, 0.0,
            n_bins_y - 1.0
        );
        const int ix0 = std::min(static_cast<int>(fx), std::max(n_bins_x - 2, 0));
        const int iy0 = std::min(static_cast<int>(fy), std::max(n_bins_y - 2, 0));
        const int ix1 = std::min(ix0 + 1, n_bins_x - 1);
        const int iy1 = std::min(iy0 + 1, n_bins_y - 1);
        const double tx = fx - ix0;
        const double ty = fy - iy0;
        const auto cell = [&](int ix, int iy) {
            return fraction[static_cast<std::size_t>(iy * n_bins_x + ix)];
        };
        const double v00 = cell(ix0, iy0);
        const double v10 = cell(ix1, iy0);
        const double v01 = cell(ix0, iy1);
        const double v11 = cell(ix1, iy1);
        return (1.0 - ty) * ((1.0 - tx) * v00 + tx * v10) +
               ty * ((1.0 - tx) * v01 + tx * v11);
    }
    // Radial fallback: bin centres at (i + ½)·max/nb.
    const double f = std::clamp(
        axis.distance(col, row) / max_distance * nb - 0.5, 0.0, nb - 1.0
    );
    const int i = std::min(static_cast<int>(f), std::max(nb - 2, 0));
    const double t = nb > 1 ? f - i : 0.0;
    return nb > 1
               ? (1.0 - t) * fraction[static_cast<std::size_t>(i)] +
                     t * fraction[static_cast<std::size_t>(i + 1)]
               : fraction[0];
}

std::optional<SpotExtent> estimate_spot_extent(
    const image::DiffractionImage& image,
    const std::vector<std::pair<double, double>>& centres_px,
    int window_half,
    double min_snr,
    double threshold_frac,
    std::size_t min_spots
) {
    SpotExtentEstimator est(window_half, min_snr, threshold_frac, min_spots);
    est.add(image, centres_px);
    return est.result();
}

std::vector<MeasObservation> MeasIntegrator::integrate(
    const IntegrationRequest& request,
    const MeasurementBoxSettings& box
) const {
    const auto& image = request.image;
    const auto& detector = request.detector;
    const auto& predictions = request.reflections;
    const auto& settings = request.settings;

    std::vector<MeasObservation> out;
    const int n = static_cast<int>(predictions.size());
    if (n == 0) {
        return out;
    }

    const int peak_half_fallback = derive_peak_half(detector, box);
    const int rim = std::max(0, box.bg_rim_px);
    if (peak_half_fallback < 0) {
        return out;
    }

    std::vector<int> col(static_cast<std::size_t>(n));
    std::vector<int> row(static_cast<std::size_t>(n));
    std::vector<int> peak_half(static_cast<std::size_t>(n), peak_half_fallback);
    int max_peak = peak_half_fallback;
    for (int i = 0; i < n; ++i) {
        to_pixel(
            detector, settings, predictions[static_cast<std::size_t>(i)].x_mm,
            predictions[static_cast<std::size_t>(i)].y_mm,
            col[static_cast<std::size_t>(i)], row[static_cast<std::size_t>(i)]
        );
        if (box.refine_centroid) {
            refine_centroid_com(
                image, col[static_cast<std::size_t>(i)],
                row[static_cast<std::size_t>(i)], box.centroid_half_px,
                box.centroid_max_shift_px
            );
        }
        if (box.half_box_map) {
            peak_half[static_cast<std::size_t>(i)] = box.half_box_map->at(
                col[static_cast<std::size_t>(i)],
                row[static_cast<std::size_t>(i)]
            );
            max_peak = std::max(max_peak, peak_half[static_cast<std::size_t>(i)]);
        }
    }
    const int outer_max = max_peak + rim;

    const double sep_x_px =
        box.separation_x_mm / std::max(detector.pixel_size_x_mm, 1e-9);
    const double sep_y_px =
        box.separation_y_mm / std::max(detector.pixel_size_y_mm, 1e-9);
    std::vector<char> overlapped(static_cast<std::size_t>(n), 0);
    std::vector<std::vector<int>> neighbours(static_cast<std::size_t>(n));
    if (box.mark_overlaps) {
        const double neigh_x =
            std::max(sep_x_px, static_cast<double>(2 * outer_max + 1));
        const double neigh_y =
            std::max(sep_y_px, static_cast<double>(2 * outer_max + 1));
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                const double dx = static_cast<double>(
                    col[static_cast<std::size_t>(i)] -
                    col[static_cast<std::size_t>(j)]
                );
                const double dy = static_cast<double>(
                    row[static_cast<std::size_t>(i)] -
                    row[static_cast<std::size_t>(j)]
                );
                if (std::fabs(dx) < sep_x_px && std::fabs(dy) < sep_y_px) {
                    overlapped[static_cast<std::size_t>(i)] = 1;
                    overlapped[static_cast<std::size_t>(j)] = 1;
                }
                if (std::fabs(dx) < neigh_x && std::fabs(dy) < neigh_y) {
                    neighbours[static_cast<std::size_t>(i)].push_back(j);
                    neighbours[static_cast<std::size_t>(j)].push_back(i);
                }
            }
        }
    }

    out.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        MeasObservation r;
        const auto& pred = predictions[static_cast<std::size_t>(i)];
        const int ph = peak_half[static_cast<std::size_t>(i)];
        const int outer = ph + rim;
        r.h = pred.h;
        r.k = pred.k;
        r.l = pred.l;
        r.x_mm = pred.x_mm;
        r.y_mm = pred.y_mm;
        r.overlapped = overlapped[static_cast<std::size_t>(i)] != 0;
        r.box_half_px = outer;

        if (r.overlapped && !box.integrate_overlaps) {
            r.ok = false;
            out.push_back(r);
            continue;
        }

        const int c0 = col[static_cast<std::size_t>(i)];
        const int r0 = row[static_cast<std::size_t>(i)];
        std::vector<int> nc;
        std::vector<int> nr;
        for (int j : neighbours[static_cast<std::size_t>(i)]) {
            nc.push_back(col[static_cast<std::size_t>(j)]);
            nr.push_back(row[static_cast<std::size_t>(j)]);
        }

        const std::vector<std::uint8_t>* tmask =
            (!box.trusted_mask || box.trusted_mask->empty())
                ? nullptr
                : box.trusted_mask.get();
        const int tw = box.trusted_width;
        BackgroundPlane bg;
        if (box.use_bg_plane) {
            bg = fit_background_plane(
                image, c0, r0, ph, outer, nc, nr, box.bg_reject_nsigma,
                tmask, tw
            );
        } else {
            // Flat mean of rim (legacy path).
            auto samples = collect_bg_samples(
                image, c0, r0, ph, outer, nc, nr, tmask, tw
            );
            if (box.bg_reject_nsigma > 0.0 && samples.size() >= 4) {
                for (int pass = 0; pass < 3; ++pass) {
                    double sum = 0.0;
                    for (const auto& s : samples) {
                        sum += s.od;
                    }
                    const double mean = sum / static_cast<double>(samples.size());
                    double var = 0.0;
                    for (const auto& s : samples) {
                        const double d = s.od - mean;
                        var += d * d;
                    }
                    const double sd =
                        std::sqrt(var / static_cast<double>(samples.size()));
                    if (sd < 1e-9) {
                        break;
                    }
                    const double lim = std::max(
                        mean + box.bg_reject_nsigma * sd,
                        poisson_upper_limit(mean, box.bg_reject_nsigma)
                    );
                    std::vector<BgSample> kept;
                    for (const auto& s : samples) {
                        if (s.od <= lim) {
                            kept.push_back(s);
                        }
                    }
                    if (kept.size() == samples.size() || kept.size() < 4) {
                        samples.swap(kept);
                        break;
                    }
                    samples.swap(kept);
                }
            }
            bg.n_used = static_cast<int>(samples.size());
            if (!samples.empty()) {
                double sum = 0.0;
                for (const auto& s : samples) {
                    sum += s.od;
                }
                bg.c = sum / static_cast<double>(samples.size());
                bg.ok = true;
            }
        }

        r.n_bg_rejected = bg.n_rejected;
        r.npix_bg = bg.n_used;
        r.bg_a = bg.a;
        r.bg_b = bg.b;
        r.bg_c = bg.c;
        r.bg_rms = bg.rms;

        double peak_sum = 0.0;
        double bg_under_peak = 0.0;
        int n_peak = 0;
        // Positive background-subtracted signal for the observed centroid.
        double cw = 0.0;
        double cx = 0.0;
        double cy = 0.0;
        for (int dr = -ph; dr <= ph; ++dr) {
            for (int dc = -ph; dc <= ph; ++dc) {
                const int c = c0 + dc;
                const int rr = r0 + dr;
                if (c < 0 || rr < 0 || c >= image.metadata.width ||
                    rr >= image.metadata.height) {
                    continue;
                }
                if (box.defpix_mask &&
                    (*box.defpix_mask)[static_cast<std::size_t>(rr) * static_cast<std::size_t>(tw) +
                                       static_cast<std::size_t>(c)] == 0) {
                    ++r.n_masked;  // untrusted (DEFPIX)
                    continue;
                }
                const std::int32_t raw = pixel_at(image, c, rr);
                if (raw < 0) {
                    // −1 masked (gap / bad pixel), −2 overloaded.
                    ++(raw == -2 ? r.n_overload : r.n_masked);
                    continue;
                }
                const double od = static_cast<double>(raw);
                peak_sum += od;
                const double b = bg.ok ? bg.at(
                    static_cast<double>(dc), static_cast<double>(dr)
                ) : 0.0;
                bg_under_peak += b;
                const double s = std::max(0.0, od - b);
                cw += s;
                cx += s * static_cast<double>(dc);
                cy += s * static_cast<double>(dr);
                ++n_peak;
            }
        }
        r.npix_peak = n_peak;
        r.n_valid_peak = n_peak;
        // MOSFLM-strict: a masked peak pixel (module gap / DEFPIX / bad
        // pixel) rejects the whole spot. Relaxing this to ``n_peak == 0``
        // was Stage 3 lever A, taken when it was the largest omit class and
        // the observation deficit looked like a measurement problem. It was
        // not: the deficit was an inverted cusp cull (lever C), and once
        // that supplied real observations the relaxed guard lost on every
        // quality measure — merged R-meas 0.154 against 0.149, lowest shell
        // 0.052 against 0.050, outer 0.865 against 0.854, and Rfree worse by
        // 0.0008 (2.3σ) at 1.50 Å, paired on four free sets. It bought only
        // observation count. See COMPARISON_PLAN Stage 3 item 9.
        //
        // Lever A was the wrong relaxation, not the wrong question. It let
        // *summation* integrate a clipped box, which is simply a missing
        // piece of the sum; the profile fit has no such problem, because it
        // estimates the amplitude from the valid pixels and multiplies by
        // the whole profile's volume. So the box is kept when enough of it
        // survives, and marked unusable for summation only.
        const int n_box = n_peak + r.n_masked + r.n_overload;
        const double valid_frac =
            n_box > 0 ? static_cast<double>(n_peak) / static_cast<double>(n_box)
                      : 0.0;
        const bool clipped = r.n_masked > 0;
        if (n_peak == 0 ||
            (clipped && !(valid_frac >= box.min_valid_peak_frac))) {
            r.ok = false;
            out.push_back(r);
            continue;
        }
        r.summation_invalid = clipped;

        if (!bg.ok) {
            bg_under_peak = 0.0;
        }
        r.intensity = peak_sum - bg_under_peak;
        // Counting-stats with detector gain: g·|peak| + bg contribution.
        const double gain = std::max(box.detector_gain, 1e-6);
        const double var =
            gain * std::fabs(peak_sum) +
            (r.npix_bg > 0
                 ? (static_cast<double>(n_peak * n_peak) /
                    static_cast<double>(r.npix_bg)) *
                       gain * std::fabs(bg_under_peak / std::max(n_peak, 1))
                 : 0.0);
        // Pre-LP floor in raw counts; apply_lp_inplace re-floors σ after LP.
        r.sigma = std::sqrt(std::max(var, 1.0));
        if (cw > 0.0 && r.intensity >= 3.0 * r.sigma) {
            // Re-centre the peak window on the centroid (≤3 passes, within
            // the background rim) so it is not pulled toward the prediction.
            double ox = cx / cw;
            double oy = cy / cw;
            for (int pass = 0; pass < 3; ++pass) {
                const int sx = static_cast<int>(std::lround(ox));
                const int sy = static_cast<int>(std::lround(oy));
                if (std::abs(sx) + ph > outer || std::abs(sy) + ph > outer) {
                    break;
                }
                double w2 = 0.0, x2 = 0.0, y2 = 0.0;
                for (int dr = sy - ph; dr <= sy + ph; ++dr) {
                    for (int dc = sx - ph; dc <= sx + ph; ++dc) {
                        const int c = c0 + dc;
                        const int rr = r0 + dr;
                        if (c < 0 || rr < 0 || c >= image.metadata.width ||
                            rr >= image.metadata.height) {
                            continue;
                        }
                        const double b = bg.ok ? bg.at(static_cast<double>(dc),
                                                       static_cast<double>(dr))
                                               : 0.0;
                        const std::int32_t raw = pixel_at(image, c, rr);
                        if (raw < 0) {
                            continue;
                        }
                        const double s = std::max(0.0, static_cast<double>(raw) - b);
                        w2 += s;
                        x2 += s * static_cast<double>(dc);
                        y2 += s * static_cast<double>(dr);
                    }
                }
                if (!(w2 > 0.0)) {
                    break;
                }
                const double nx = x2 / w2;
                const double ny = y2 / w2;
                const bool settled = std::hypot(nx - ox, ny - oy) < 0.05;
                ox = nx;
                oy = ny;
                if (settled) {
                    break;
                }
            }
            r.xobs_px = static_cast<double>(c0) + ox;
            r.yobs_px = static_cast<double>(r0) + oy;
        }
        if (settings.apply_lp) {
            apply_lp_inplace(
                detector, r.x_mm, r.y_mm, r.intensity, r.sigma,
                settings.polarization_fraction
            );
        }
        r.ok = true;
        out.push_back(r);
    }
    return out;
}

}  // namespace mosflm::diffraction
