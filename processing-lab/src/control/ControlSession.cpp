#include "mosflm/control/ControlSession.hpp"

#include "mosflm/crystal/SpaceGroupInfo.hpp"
#include "mosflm/diffraction/BatchScaling.hpp"
#include "mosflm/diffraction/OutlierRejection.hpp"
#include "mosflm/diffraction/ErrorModel.hpp"
#include "mosflm/diffraction/DataQualityStats.hpp"
#include "mosflm/diffraction/SystematicAbsences.hpp"
#include "mosflm/diffraction/Defpix.hpp"
#include "mosflm/diffraction/DetectorInit.hpp"
#include "mosflm/diffraction/PartialSummation.hpp"
#include "mosflm/diffraction/Profile3d.hpp"
#include "mosflm/diffraction/ProfileShoebox.hpp"
#include "mosflm/diffraction/ReflectionPredictor.hpp"
#include "mosflm/diffraction/Shoebox.hpp"
#include "mosflm/diffraction/Strategy.hpp"
#include "mosflm/diffraction/TrustedRegion.hpp"
#include "mosflm/geometry/CellFix.hpp"
#include "mosflm/geometry/LabFrame.hpp"
#include "mosflm/geometry/OrientationMatrix.hpp"
#include "mosflm/io/XparmIO.hpp"
#include "mosflm/image/ImageIO.hpp"
#include "mosflm/indexing/SpotList.hpp"
#include "mosflm/indexing/SpotToRlp.hpp"
#include "mosflm/refinement/PositionalRefinement.hpp"
#include "mosflm/refinement/PostRefinement.hpp"
#include "mosflm/util/FailureGate.hpp"
#include "mosflm/util/StageAccount.hpp"
#include "mosflm/util/OpenMP.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <cctype>
#include <cmath>
#include <fstream>
#include <functional>
#include <chrono>
#include <iomanip>
#include <numbers>
#include <exception>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <cstring>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace mosflm::control {
namespace {

AutoIndexRunner& autoindex_runner_slot() {
    static AutoIndexRunner runner;
    return runner;
}

FindSpotsRunner& findspots_runner_slot() {
    static FindSpotsRunner runner;
    return runner;
}

std::string strip_comment(std::string_view line) {
    // Only ``!`` starts a comment. ``#`` is the MOSFLM TEMPLATE digit
    // placeholder (e.g. ``insulin_1_###.img``) and must be preserved.
    std::string out;
    out.reserve(line.size());
    for (char c : line) {
        if (c == '!') {
            break;
        }
        out.push_back(c);
    }
    while (!out.empty() &&
           std::isspace(static_cast<unsigned char>(out.back()))) {
        out.pop_back();
    }
    return out;
}

std::string upper(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(
            std::toupper(static_cast<unsigned char>(c))
        );
    }
    return s;
}

std::vector<std::string> tokenize(const std::string& line) {
    std::vector<std::string> tok;
    std::istringstream iss(line);
    std::string w;
    while (iss >> w) {
        if (w.size() >= 2 &&
            ((w.front() == '"' && w.back() == '"') ||
             (w.front() == '\'' && w.back() == '\''))) {
            w = w.substr(1, w.size() - 2);
        }
        tok.push_back(w);
    }
    return tok;
}

double require_double(const std::string& s, const char* ctx) {
    try {
        std::size_t idx = 0;
        const double v = std::stod(s, &idx);
        if (idx != s.size()) {
            throw std::invalid_argument("trailing junk");
        }
        return v;
    } catch (const std::exception&) {
        throw std::invalid_argument(
            std::string("CONTROL ") + ctx + ": expected number, got '" + s +
            "'"
        );
    }
}

int require_int(const std::string& s, const char* ctx) {
    try {
        std::size_t idx = 0;
        const int v = std::stoi(s, &idx);
        if (idx != s.size()) {
            throw std::invalid_argument("trailing junk");
        }
        return v;
    } catch (const std::exception&) {
        throw std::invalid_argument(
            std::string("CONTROL ") + ctx + ": expected integer, got '" + s +
            "'"
        );
    }
}

std::string expand_template(const std::string& tmpl, int frame) {
    const auto hash = tmpl.find('#');
    if (hash == std::string::npos) {
        return tmpl;
    }
    std::size_t n = 0;
    while (hash + n < tmpl.size() && tmpl[hash + n] == '#') {
        ++n;
    }
    std::string num = std::to_string(frame);
    if (num.size() < n) {
        num.insert(0, n - num.size(), '0');
    }
    return tmpl.substr(0, hash) + num + tmpl.substr(hash + n);
}

bool is_unimplemented_major(const std::string& key) {
    static const char* k[] = {
        "REFIX", "PICK", "XDISPLAY", "TCPIP", "SOCKET",
        nullptr
    };
    for (const char** p = k; *p != nullptr; ++p) {
        if (key == *p) {
            return true;
        }
    }
    return false;
}

}  // namespace

void ControlSession::register_autoindex_runner(AutoIndexRunner runner) {
    autoindex_runner_slot() = std::move(runner);
}

void ControlSession::register_findspots_runner(FindSpotsRunner runner) {
    findspots_runner_slot() = std::move(runner);
}

void ControlSession::ingest_matrix_numbers(const std::vector<double>& vals) {
    for (double v : vals) {
        if (matrix_needed_ <= 0) {
            break;
        }
        matrix_buf_.push_back(v);
        --matrix_needed_;
    }
    finish_matrix_if_ready();
}

void ControlSession::finish_matrix_if_ready() {
    if (matrix_needed_ != 0 || matrix_buf_.size() != 9) {
        return;
    }
    state_.amat << matrix_buf_[0], matrix_buf_[1], matrix_buf_[2],
        matrix_buf_[3], matrix_buf_[4], matrix_buf_[5], matrix_buf_[6],
        matrix_buf_[7], matrix_buf_[8];
    state_.has_matrix = true;
    matrix_buf_.clear();
}

void ControlSession::parse_autoindex_args(const std::vector<std::string>& args) {
    state_.autoindex_pending = true;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string u = upper(args[i]);
        if (u == "DPS" || u == "UNITCELL" || u == "UNITCELLDIST" ||
            u == "UNITECELLDIST") {
            continue;
        }
        if ((u == "THRESHOLD" || u == "THRESH") && i + 1 < args.size()) {
            state_.autoindex.min_isigi =
                static_cast<float>(require_double(args[++i], "AUTOINDEX"));
            continue;
        }
        if (u == "HKLDEV" && i + 1 < args.size()) {
            state_.autoindex.hkldev =
                static_cast<float>(require_double(args[++i], "AUTOINDEX"));
            continue;
        }
        if (u == "NVECT" && i + 1 < args.size()) {
            state_.autoindex.nvect = require_int(args[++i], "AUTOINDEX");
            continue;
        }
        if (u == "NVREF" && i + 1 < args.size()) {
            state_.autoindex.nvref = require_int(args[++i], "AUTOINDEX");
            continue;
        }
        if (u == "CHARACTER" && i + 1 < args.size()) {
            // Select the solution with this lattice character (1–44), as
            // listed in the penalty table / process.json indexing.solutions.
            const int ch = require_int(args[++i], "AUTOINDEX");
            if (ch < 1 || ch > 44) {
                throw std::invalid_argument("AUTOINDEX CHARACTER needs 1–44");
            }
            state_.autoindex.prefer_character = ch;
            continue;
        }
        if (u == "SOLUTION" && i + 1 < args.size()) {
            // MOSFLM SOLUTION n selects a printed indexing solution; map the
            // common insulin case (12 → cI) via prefer_system. Do not treat n
            // as a Bravais character index (1–44).
            const int sol = require_int(args[++i], "AUTOINDEX");
            if (sol == 12 && state_.autoindex.prefer_system.empty()) {
                state_.autoindex.prefer_system = "cI";
            }
            continue;
        }
        if (u == "IMAGE" && i + 1 < args.size()) {
            state_.autoindex.image_number = require_int(args[++i], "AUTOINDEX");
            continue;
        }
        if (u == "FILE" && i + 1 < args.size()) {
            state_.autoindex.spot_file = args[++i];
            continue;
        }
        if (u == "SYSTEM" && i + 1 < args.size()) {
            state_.autoindex.prefer_system = args[++i];
            continue;
        }
        if (u == "SEPMIN" && i + 1 < args.size()) {
            state_.autoindex.sepmin =
                static_cast<float>(require_double(args[++i], "AUTOINDEX"));
            continue;
        }
        if ((u == "CLUSTER_RADIUS" || u == "CLUSTERRADIUS") &&
            i + 1 < args.size()) {
            state_.autoindex.cluster_radius =
                static_cast<float>(require_double(args[++i], "AUTOINDEX"));
            continue;
        }
        if (u == "MININDEXED" && i + 1 < args.size()) {
            state_.autoindex.min_indexed_frac =
                static_cast<float>(require_double(args[++i], "AUTOINDEX"));
            continue;
        }
        if (u == "DELTA" || u == "DIFFVECTOR") {
            state_.autoindex.use_diff_vector = true;
            continue;
        }
        if (u == "NODELTA" || u == "NODIFFVECTOR") {
            state_.autoindex.use_diff_vector = false;
            continue;
        }
        // IDXREF: enable Δ-vector (historical alias) + geometry refine on.
        if (u == "IDXREF") {
            state_.autoindex.use_diff_vector = true;
            state_.autoindex.use_idxref_refine = true;
            continue;
        }
        if (u == "NOIDXREF") {
            state_.autoindex.use_idxref_refine = false;
            continue;
        }
        if (u == "FFT" || u == "FFT3D") {
            state_.autoindex.use_fft3d = true;
            continue;
        }
        if (u == "NOFFT" || u == "NOFFT3D") {
            state_.autoindex.use_fft3d = false;
            continue;
        }
        if (u == "DPSONLY") {
            state_.autoindex.use_diff_vector = false;
            state_.autoindex.use_fft3d = false;
            state_.autoindex.use_dps = true;
            continue;
        }
        if (u == "FFTONLY") {
            state_.autoindex.use_dps = false;
            state_.autoindex.use_diff_vector = false;
            state_.autoindex.use_fft3d = true;
            continue;
        }
    }
}

void ControlSession::parse_findspots_args(const std::vector<std::string>& args) {
    state_.findspots_pending = true;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string u = upper(args[i]);
        if (u == "FIND" && i + 1 < args.size()) {
            state_.findspots.image_number = require_int(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "FILE" && i + 1 < args.size()) {
            state_.findspots.spot_file = args[++i];
            continue;
        }
        if (u == "PHI" && i + 2 < args.size()) {
            state_.findspots.phi_start_deg =
                require_double(args[++i], "FINDSPOTS");
            state_.findspots.phi_end_deg =
                require_double(args[++i], "FINDSPOTS");
            state_.findspots.has_phi = true;
            continue;
        }
        if ((u == "THRESHOLD" || u == "THRESH") && i + 1 < args.size()) {
            state_.findspots.threshold_sigma =
                static_cast<float>(require_double(args[++i], "FINDSPOTS"));
            continue;
        }
        if (u == "MAXSPOTS" && i + 1 < args.size()) {
            state_.findspots.max_spots = require_int(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "MINDIST" && i + 1 < args.size()) {
            state_.findspots.min_distance = require_int(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "BORDER" && i + 1 < args.size()) {
            state_.findspots.border = require_int(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "RANGE" && i + 2 < args.size()) {
            state_.findspots.range_first = require_int(args[++i], "FINDSPOTS");
            state_.findspots.range_last = require_int(args[++i], "FINDSPOTS");
            state_.findspots.multiframe = true;
            continue;
        }
        if (u == "MULTIFRAME" || u == "COLSPOT3D" || u == "COLSPOT") {
            state_.findspots.multiframe = true;
            continue;
        }
        if (u == "MERGE_XY" && i + 1 < args.size()) {
            state_.findspots.merge_xy_mm =
                require_double(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "MERGE_PHI" && i + 1 < args.size()) {
            state_.findspots.merge_phi_tol_deg =
                require_double(args[++i], "FINDSPOTS");
            continue;
        }
        if (u == "MINFRAMES" && i + 1 < args.size()) {
            state_.findspots.min_frames = require_int(args[++i], "FINDSPOTS");
            continue;
        }
        // Ignore MOSFLM FINDSPOTS noise keywords (LOCAL, AUTORESLN, …).
    }
    // MULTIFRAME without RANGE: default a 50-frame COLSPOT wedge from FIND.
    if (state_.findspots.multiframe && state_.findspots.range_last <= 0) {
        const int start = state_.findspots.image_number > 0
                              ? state_.findspots.image_number
                              : 1;
        state_.findspots.range_first = start;
        state_.findspots.range_last = start + 49;
    }
}

void ControlSession::parse_strategy_args(const std::vector<std::string>& args) {
    // STRATEGY [AUTO] [ROTATE r] [COMPLETENESS pct] [ANOMALOUS | NOANOMALOUS]
    //          [FRAMES first last | FULL] [RESOLUTION d] [STEP deg]
    // (MOSFLM: STRATEGY AUTO ROTATE 60 ANOM; ANGLE / RANGE = ROTATE.)
    auto& s = state_.strategy;
    const auto value = [&](std::size_t& i, const char* what) {
        if (i + 1 >= args.size()) {
            throw std::invalid_argument(std::string("CONTROL STRATEGY ") + what + " needs a value");
        }
        return require_double(args[++i], "STRATEGY");
    };
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string u = upper(args[i]);
        if (u == "AUTO" || u == "GO") {
            continue;
        }
        if (u.rfind("ROT", 0) == 0 || u == "ANGLE" || u == "RANGE") {
            s.rotation_deg = value(i, "ROTATE");
        } else if (u.rfind("COMP", 0) == 0) {
            const double pct = value(i, "COMPLETENESS");
            s.target_completeness = std::clamp(pct > 1.0 ? pct / 100.0 : pct, 0.01, 1.0);
        } else if (u.rfind("ANOM", 0) == 0) {
            s.anomalous = true;
        } else if (u.rfind("NOAN", 0) == 0 || u == "NOTANOM") {
            s.anomalous = false;
        } else if (u == "FRAMES" || u == "SWEEP") {
            const int f0 = static_cast<int>(value(i, "FRAMES"));
            const int f1 = static_cast<int>(value(i, "FRAMES"));
            state_.strategy_frames = std::pair(std::min(f0, f1), std::max(f0, f1));
        } else if (u == "FULL") {
            state_.strategy_frames.reset();
        } else if (u.rfind("RES", 0) == 0) {
            state_.strategy_dmin_A = value(i, "RESOLUTION");
        } else if (u == "STEP") {
            s.step_deg = std::max(0.1, value(i, "STEP"));
        } else {
            throw std::invalid_argument(
                "CONTROL STRATEGY: unexpected '" + args[i] +
                "' (ROTATE r, COMPLETENESS pct, ANOMALOUS, NOANOMALOUS, FRAMES first last, FULL, RESOLUTION d, "
                "STEP deg)");
        }
    }
    state_.strategy_pending = true;
}

void ControlSession::apply_keyword(
    const std::string& key,
    const std::vector<std::string>& args
) {
    if (key == "DISTANCE") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL DISTANCE needs 1 value");
        }
        state_.distance_mm = require_double(args[0], "DISTANCE");
        state_.has_distance = true;
        return;
    }
    if (key == "WAVELENGTH" || key == "WAVE") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL WAVELENGTH needs 1 value");
        }
        state_.wavelength_A = require_double(args[0], "WAVELENGTH");
        state_.has_wavelength = true;
        return;
    }
    if (key == "PIXEL") {
        if (args.size() < 2) {
            throw std::invalid_argument("CONTROL PIXEL needs 2 values");
        }
        state_.pixel_x_mm = require_double(args[0], "PIXEL");
        state_.pixel_y_mm = require_double(args[1], "PIXEL");
        state_.has_pixel = true;
        return;
    }
    if (key == "BEAM") {
        if (args.size() < 2) {
            throw std::invalid_argument("CONTROL BEAM needs 2 values");
        }
        state_.beam_x_mm = require_double(args[0], "BEAM");
        state_.beam_y_mm = require_double(args[1], "BEAM");
        state_.has_beam = true;
        return;
    }
    if (key == "CELL") {
        if (args.size() < 6) {
            throw std::invalid_argument("CONTROL CELL needs 6 values");
        }
        state_.cell.a = require_double(args[0], "CELL");
        state_.cell.b = require_double(args[1], "CELL");
        state_.cell.c = require_double(args[2], "CELL");
        state_.cell.alpha_deg = require_double(args[3], "CELL");
        state_.cell.beta_deg = require_double(args[4], "CELL");
        state_.cell.gamma_deg = require_double(args[5], "CELL");
        state_.has_cell = true;
        return;
    }
    if (key == "SYMMETRY" || key == "SYMM") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL SYMMETRY needs 1 value");
        }
        try {
            state_.symmetry_number = require_int(args[0], "SYMMETRY");
        } catch (const std::invalid_argument&) {
            const auto* sg =
                crystal::SpaceGroupInfo::find_by_name(args[0].c_str());
            if (sg == nullptr) {
                throw std::invalid_argument(
                    "CONTROL SYMMETRY: unknown space group '" + args[0] + "'"
                );
            }
            state_.symmetry_number = sg->number;
        }
        state_.has_symmetry = true;
        return;
    }
    if (key == "CELLFIX") {
        // CELLFIX [ON|OFF|HARD|SOFT] [softness]
        if (args.empty()) {
            state_.cellfix_enabled = true;
            state_.cellfix_softness = 1.0;
            return;
        }
        const std::string a0 = upper(args[0]);
        if (a0 == "OFF" || a0 == "NO" || a0 == "0") {
            state_.cellfix_enabled = false;
            return;
        }
        state_.cellfix_enabled = true;
        if (a0 == "SOFT") {
            state_.cellfix_softness = 0.5;
        } else if (a0 == "HARD" || a0 == "ON" || a0 == "YES" || a0 == "1") {
            state_.cellfix_softness = 1.0;
        } else {
            state_.cellfix_softness = require_double(args[0], "CELLFIX");
        }
        if (args.size() >= 2) {
            state_.cellfix_softness = require_double(args[1], "CELLFIX");
        }
        return;
    }
    if (key == "MOSAIC" || key == "MOSAICITY") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL MOSAIC needs 1 value");
        }
        state_.mosaic_deg = require_double(args[0], "MOSAIC");
        state_.mosaic_from_user = true;
        state_.has_mosaic = true;
        return;
    }
    if (key == "DIVERGENCE" || key == "DIVH" || key == "DIVV") {
        if (key == "DIVERGENCE") {
            if (args.size() < 2) {
                throw std::invalid_argument(
                    "CONTROL DIVERGENCE needs 2 values (DIVH DIVV)"
                );
            }
            state_.divh_deg = require_double(args[0], "DIVERGENCE");
            state_.divv_deg = require_double(args[1], "DIVERGENCE");
        } else if (key == "DIVH") {
            if (args.size() < 1) {
                throw std::invalid_argument("CONTROL DIVH needs 1 value");
            }
            state_.divh_deg = require_double(args[0], "DIVH");
        } else {
            if (args.size() < 1) {
                throw std::invalid_argument("CONTROL DIVV needs 1 value");
            }
            state_.divv_deg = require_double(args[0], "DIVV");
        }
        state_.has_divergence = true;
        return;
    }
    if (key == "SEPARATION") {
        if (args.size() < 2) {
            throw std::invalid_argument("CONTROL SEPARATION needs 2 values");
        }
        state_.separation_x_mm = require_double(args[0], "SEPARATION");
        state_.separation_y_mm = require_double(args[1], "SEPARATION");
        state_.has_separation = true;
        return;
    }
    if (key == "DIRECTORY" || key == "DIR") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL DIRECTORY needs a path");
        }
        state_.directory = args[0];
        return;
    }
    if (key == "TEMPLATE") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL TEMPLATE needs a name");
        }
        state_.image_template = args[0];
        return;
    }
    if (key == "IMAGE") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL IMAGE needs a path");
        }
        state_.image_path = args[0];
        return;
    }
    if (key == "XPARM" || key == "GXPARM") {
        if (args.empty()) {
            throw std::invalid_argument("CONTROL XPARM needs a path");
        }
        const auto g = io::read_xparm(args[0]);
        io::apply_xparm(*this, g);
        std::cout << "  Imported XPARM: " << args[0] << '\n';
        return;
    }
    if (key == "XPARMOUT" || key == "GXPARMOUT") {
        if (args.empty()) {
            throw std::invalid_argument("CONTROL XPARMOUT needs a path");
        }
        const std::string a0 = upper(args[0]);
        if (a0 == "OFF" || a0 == "NO" || a0 == "0") {
            state_.auto_gxparm = false;
            state_.has_xparm_out = false;
            return;
        }
        state_.xparm_out = args[0];
        state_.has_xparm_out = true;
        state_.auto_gxparm = true;
        const auto g = io::xparm_from_control(*this);
        io::write_xparm(state_.xparm_out, g);
        std::cout << "  Wrote XPARM: " << state_.xparm_out << '\n';
        return;
    }
    if (key == "HKLOUT") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL HKLOUT needs a path");
        }
        state_.hklout = args[0];
        return;
    }
    if (key == "MATRIX" || key == "AMAT") {
        matrix_buf_.clear();
        matrix_needed_ = 9;
        std::vector<double> vals;
        vals.reserve(args.size());
        for (const auto& a : args) {
            vals.push_back(require_double(a, key.c_str()));
        }
        ingest_matrix_numbers(vals);
        return;
    }
    if (key == "PROCESS") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL PROCESS needs a frame range");
        }
        state_.process_first = require_int(args[0], "PROCESS");
        state_.process_last = state_.process_first;
        bool saw_last = false;
        for (std::size_t i = 1; i < args.size(); ++i) {
            const std::string u = upper(args[i]);
            if (u == "TO" && i + 1 < args.size()) {
                state_.process_last = require_int(args[i + 1], "PROCESS");
                saw_last = true;
                ++i;
            } else if (u == "START" && i + 1 < args.size()) {
                state_.process_start_phi_deg =
                    require_double(args[i + 1], "PROCESS");
                state_.has_process_phi = true;
                ++i;
            } else if ((u == "ANGLE" || u == "OSCILLATION") &&
                       i + 1 < args.size()) {
                state_.process_angle_deg =
                    require_double(args[i + 1], "PROCESS");
                state_.has_process_phi = true;
                ++i;
            } else if (!saw_last) {
                // MOSFLM shorthand: ``PROCESS 1 100`` ⇒ first=1 last=100.
                try {
                    state_.process_last = require_int(args[i], "PROCESS");
                    saw_last = true;
                } catch (const std::invalid_argument&) {
                    // Non-numeric token; ignore (compat with extra keywords).
                }
            }
        }
        if (state_.process_last < state_.process_first) {
            std::swap(state_.process_last, state_.process_first);
        }
        state_.process_pending = true;
        return;
    }
    if (key == "INTENSITY") {
        if (args.empty()) {
            throw std::invalid_argument(
                "CONTROL INTENSITY needs PROFILE or SUMMATION"
            );
        }
        const std::string u0 = upper(args[0]);
        if (u0 == "PROFILE" || u0 == "IPR") {
            state_.intensity_from_profile = true;
        } else if (u0 == "SUMMATION" || u0 == "SUM" || u0 == "BOX") {
            state_.intensity_from_profile = false;
        } else {
            throw std::invalid_argument(
                "CONTROL INTENSITY: PROFILE or SUMMATION"
            );
        }
        return;
    }
    if (key == "PROFILE") {
        if (!args.empty()) {
            const std::string u0 = upper(args[0]);
            if (u0 == "3D") {
                state_.profile_3d = true;
                if (state_.nadd <= 1) {
                    state_.nadd = 5;
                }
                if (args.size() >= 4 && upper(args[1]) == "NMASKS") {
                    state_.nmasks_x = require_int(args[2], "NMASKS");
                    state_.nmasks_y = require_int(args[3], "NMASKS");
                    if (state_.nmasks_x < 1 || state_.nmasks_y < 1) {
                        throw std::invalid_argument(
                            "CONTROL NMASKS: nx,ny must be >= 1"
                        );
                    }
                }
                return;
            }
            if (u0 == "2D") {
                state_.profile_3d = false;
                return;
            }
            if (u0 == "FLUXWEIGHT") {
                state_.profile_flux_weight =
                    args.size() < 2 || upper(args[1]) == "ON";
                return;
            }
            if (u0 == "LEARNMIN" || u0 == "LEARNISIGI") {
                if (args.size() < 2) {
                    throw std::invalid_argument(
                        "CONTROL PROFILE LEARNMIN needs an I/σ threshold"
                    );
                }
                state_.profile_learn_min_isigi =
                    require_double(args[1], "LEARNMIN");
                if (!(state_.profile_learn_min_isigi > 0.0)) {
                    throw std::invalid_argument(
                        "CONTROL PROFILE LEARNMIN must be > 0"
                    );
                }
                return;
            }
            if (u0 == "RADIALFRAME") {
                state_.profile_radial_frame =
                    args.size() < 2 || upper(args[1]) == "ON";
                return;
            }
            if (u0 == "WIDTHNORM") {
                state_.profile_width_norm =
                    args.size() < 2 || upper(args[1]) == "ON";
                if (args.size() >= 3) {
                    state_.profile_width_gamma =
                        require_double(args[2], "WIDTHNORM");
                }
                return;
            }
            if (u0 == "EPS3" || u0 == "EPS3SLAB") {
                // PROFILE EPS3 ON [nslabs] [width_deg] | OFF
                //
                // Stage C: split the learned profile along the rocking
                // coordinate eps3 = zeta*(phi_mid - phi_calc), so a slice is
                // fitted with the shape belonging to its own point on the
                // rocking curve rather than a sweep-pooled average. See
                // doc/PL_3D_EWALD_PROFILE_PLAN.md; eps3 and not phi because
                // §8.5b measured the width flat in eps3 and spanning 3.38x
                // tile to tile in phi.
                if (args.size() >= 2 && upper(args[1]) == "OFF") {
                    state_.profile_eps3_slabs = 1;
                    return;
                }
                int slabs = 5;
                if (args.size() >= 3) {
                    slabs = require_int(args[2], "EPS3 slabs");
                    if (slabs < 1 || slabs > 31 || slabs % 2 == 0) {
                        throw std::invalid_argument(
                            "PROFILE EPS3 slabs must be odd and in [1, 31]"
                        );
                    }
                }
                if (args.size() >= 4) {
                    const double wdeg =
                        require_double(args[3], "EPS3 slab width");
                    if (!(wdeg > 0.0) || wdeg > 1.0) {
                        throw std::invalid_argument(
                            "PROFILE EPS3 slab width must be in (0, 1] deg"
                        );
                    }
                    state_.profile_eps3_slab_deg = wdeg;
                }
                state_.profile_eps3_slabs = slabs;
                return;
            }
            if (u0 == "HOLDOUT") {
                state_.profile_holdout =
                    args.size() < 2 || upper(args[1]) == "ON";
                return;
            }
            if (u0 == "SHOEBOX") {
                // PROFILE SHOEBOX ON [N] [MARGIN m]
                state_.profile_shoebox = true;
                for (std::size_t i = 1; i < args.size(); ++i) {
                    const std::string u = upper(args[i]);
                    if (u == "ON") {
                        continue;
                    }
                    if (u == "OFF") {
                        state_.profile_shoebox = false;
                        return;
                    }
                    if (u == "MARGIN") {
                        if (i + 1 >= args.size()) {
                            throw std::invalid_argument(
                                "CONTROL PROFILE SHOEBOX MARGIN needs m"
                            );
                        }
                        state_.profile_shoebox_margin =
                            require_int(args[++i], "SHOEBOX MARGIN");
                        if (state_.profile_shoebox_margin < 0) {
                            throw std::invalid_argument(
                                "CONTROL PROFILE SHOEBOX MARGIN must be >= 0"
                            );
                        }
                        continue;
                    }
                    state_.profile_shoebox_target =
                        require_int(args[i], "SHOEBOX");
                    if (state_.profile_shoebox_target < 1) {
                        throw std::invalid_argument(
                            "CONTROL PROFILE SHOEBOX target must be >= 1"
                        );
                    }
                }
                return;
            }
        }
    }
    if (key == "NMASKS" || key == "PROFILE") {
        // NMASKS nx ny  or  PROFILE NMASKS nx ny
        std::size_t i = 0;
        if (key == "PROFILE" && !args.empty() && upper(args[0]) == "NMASKS") {
            i = 1;
        }
        if (args.size() < i + 2) {
            throw std::invalid_argument("CONTROL NMASKS needs nx ny");
        }
        state_.nmasks_x = require_int(args[i], "NMASKS");
        state_.nmasks_y = require_int(args[i + 1], "NMASKS");
        if (state_.nmasks_x < 1 || state_.nmasks_y < 1) {
            throw std::invalid_argument("CONTROL NMASKS: nx,ny must be >= 1");
        }
        return;
    }
    if (key == "POLARIZATION" || key == "POLARISN") {
        if (args.empty()) {
            throw std::invalid_argument(
                "CONTROL POLARIZATION needs a fraction (0..1)"
            );
        }
        state_.polarization_fraction =
            require_double(args[0], "POLARIZATION");
        return;
    }
    if (key == "AIR" || key == "AIRABS") {
        if (args.empty()) {
            throw std::invalid_argument("CONTROL AIR needs a coefficient");
        }
        state_.air_absorption_mm_inv = require_double(args[0], "AIR");
        return;
    }
    if (key == "OUTLIER") {
        // OUTLIER [ON|OFF] [z]: leave-one-out |I-Ī|/σ cut in CORRECT.
        std::vector<std::string> numbers;
        bool saw_switch = false;
        for (const auto& a : args) {
            const std::string w = upper(a);
            if (w == "ON" || w == "YES" || w == "1") {
                state_.reject_outliers = true;
                saw_switch = true;
            } else if (w == "OFF" || w == "NO" || w == "0") {
                state_.reject_outliers = false;
                saw_switch = true;
            } else {
                numbers.push_back(a);
            }
        }
        if (!saw_switch) {
            state_.reject_outliers = true;
        }
        if (!numbers.empty()) {
            const double z = require_double(numbers[0], "OUTLIER");
            if (!(z > 0.0)) {
                throw std::invalid_argument(
                    "CONTROL OUTLIER: z cut must be > 0"
                );
            }
            state_.outlier_z_cut = z;
        }
        return;
    }
    if (key == "SCALE") {
        // SCALE [ON|OFF] [lambda]: per-frame scale refinement in CORRECT.
        // Distinct from PARTIALSCALE, which is the 1/FRACTIONCALC
        // full-equivalent rescaling of individual partial slices.
        // Words (ON / OFF / DECAY / NODECAY) in any order, then up to two
        // numbers: the smoothness and the iteration limit.
        std::vector<std::string> numbers;
        bool saw_switch = false;
        for (const auto& a : args) {
            const std::string w = upper(a);
            if (w == "ON" || w == "YES" || w == "1") {
                state_.scale_batches = true;
                saw_switch = true;
            } else if (w == "OFF" || w == "NO" || w == "0") {
                state_.scale_batches = false;
                saw_switch = true;
            } else if (w == "DECAY") {
                state_.scale_decay = true;
                state_.scale_batches = true;
                saw_switch = true;
            } else if (w == "NODECAY") {
                state_.scale_decay = false;
                saw_switch = true;
            } else {
                numbers.push_back(a);
            }
        }
        if (!saw_switch) {
            state_.scale_batches = true;  // bare SCALE, or SCALE 2.0
        }
        std::size_t next = 0;
        const std::vector<std::string>& nums = numbers;
        if (nums.size() > next) {
            const double lam = require_double(nums[next], "SCALE");
            if (lam < 0.0) {
                throw std::invalid_argument(
                    "CONTROL SCALE: smoothness must be >= 0"
                );
            }
            state_.scale_smoothness = lam;
            ++next;
        }
        if (nums.size() > next) {
            const double iters = require_double(nums[next], "SCALE");
            if (iters < 1.0) {
                throw std::invalid_argument(
                    "CONTROL SCALE: iteration limit must be >= 1"
                );
            }
            state_.scale_max_iterations = static_cast<int>(iters);
        }
        return;
    }
    if (key == "PARTIALSCALE" || key == "SCALEPARTIAL") {
        if (args.empty() || upper(args[0]) == "ON" || upper(args[0]) == "YES" ||
            args[0] == "1") {
            state_.scale_by_partiality = true;
        } else {
            state_.scale_by_partiality = false;
        }
        return;
    }
    if (key == "ROCKING") {
        state_.rocking_model =
            args.empty() || upper(args[0]) == "ON" || upper(args[0]) == "YES" ||
            args[0] == "1";
        return;
    }
    if (key == "AUTOSIGMA" || key == "AUTOSIGMAS") {
        if (args.empty() || upper(args[0]) == "ON" || upper(args[0]) == "YES" ||
            args[0] == "1") {
            state_.auto_sigma_msd = true;
        } else {
            state_.auto_sigma_msd = false;
        }
        return;
    }
    if (key == "NPROC" || key == "THREADS" || key == "NTHREADS") {
        if (args.empty() || upper(args[0]) == "OFF" || upper(args[0]) == "1") {
            state_.nproc = 1;
        } else {
            state_.nproc = std::max(1, std::min(require_int(args[0], "NPROC"), 32));
        }
        util::apply_nproc(state_.nproc);
        std::cout << "  NPROC: " << state_.nproc << " thread(s)"
                  << (util::openmp_enabled() ? " (OpenMP)" : " (serial build)")
                  << '\n';
        return;
    }
    if (key == "POSTREFINE" || key == "POSTREFL") {
        state_.enable_postrefinement = true;
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string u = upper(args[i]);
            if ((u == "PERIOD" || u == "EVERY") && i + 1 < args.size()) {
                state_.postrefine_period =
                    require_int(args[++i], "POSTREFINE");
                continue;
            }
            if (u == "OFF" || u == "NO" || u == "0") {
                state_.enable_postrefinement = false;
                state_.postrefine_period = 0;
            }
            if (u == "ON" || u == "YES") {
                state_.enable_postrefinement = true;
                if (state_.postrefine_period <= 0) {
                    state_.postrefine_period = 25;
                }
            }
        }
        if (!args.empty() && (upper(args[0]) == "OFF" || args[0] == "0")) {
            state_.enable_postrefinement = false;
            state_.postrefine_period = 0;
        }
        return;
    }
    if (key == "NADD") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL NADD needs 1 value");
        }
        state_.nadd = require_int(args[0], "NADD");
        if (state_.nadd < 1) {
            throw std::invalid_argument("CONTROL NADD must be >= 1");
        }
        return;
    }
    if (key == "DMAX") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL DMAX needs 1 value");
        }
        state_.dmax_A = require_double(args[0], "DMAX");
        state_.dmax_explicit = true;
        return;
    }
    if (key == "DMIN") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL DMIN needs 1 value");
        }
        state_.dmin_A = require_double(args[0], "DMIN");
        state_.dmin_explicit = true;
        return;
    }
    if (key == "RESOLUTION") {
        // RESOLUTION dmax dmin  OR  RESOLUTION dmin (high-res only).
        if (args.size() < 1) {
            throw std::invalid_argument(
                "CONTROL RESOLUTION needs 1 or 2 values"
            );
        }
        if (args.size() >= 2) {
            state_.dmax_A = require_double(args[0], "RESOLUTION");
            state_.dmin_A = require_double(args[1], "RESOLUTION");
            state_.dmax_explicit = true;
        } else {
            state_.dmin_A = require_double(args[0], "RESOLUTION");
        }
        state_.dmin_explicit = true;
        return;
    }
    if (key == "YSCALE") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL YSCALE needs 1 value");
        }
        state_.yscale = require_double(args[0], "YSCALE");
        return;
    }
    if (key == "TILT") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL TILT needs 1 value (mrad)");
        }
        state_.tilt_mrad = require_double(args[0], "TILT");
        return;
    }
    if (key == "TWIST") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL TWIST needs 1 value (mrad)");
        }
        state_.twist_mrad = require_double(args[0], "TWIST");
        return;
    }
    if (key == "AXIS") {
        if (args.size() < 2) {
            throw std::invalid_argument(
                "CONTROL AXIS needs ay az (n = normalize(1, ay, az))"
            );
        }
        state_.spindle_ay = require_double(args[0], "AXIS");
        state_.spindle_az = require_double(args[1], "AXIS");
        return;
    }
    if (key == "ROTMAT2") {
        if (args.empty()) {
            state_.use_rotmat2 = true;
            return;
        }
        const std::string u = upper(args[0]);
        if (u == "ON" || u == "YES" || u == "TRUE" || u == "1") {
            state_.use_rotmat2 = true;
        } else if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.use_rotmat2 = false;
        } else {
            throw std::invalid_argument(
                "CONTROL ROTMAT2 expects ON/OFF (or no argument for ON)"
            );
        }
        return;
    }
    if (key == "MINFRAC" || key == "MINFRACTION" || key == "MIN_FRACTION") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL MINFRAC needs 1 value");
        }
        state_.min_fractioncalc = require_double(args[0], "MINFRAC");
        return;
    }
    if (key == "REFINE") {
        // REFINE ALL | NONE | any of ORIENTATION CELL DISTANCE BEAM TILT AXIS:
        // the parameters positional refinement may change during PROCESS.
        // SWEEPLIVE additionally restores sweep-wide updates to the live
        // geometry during streaming; ALL does not imply it, because it says
        // which parameters may move, not when an update may be applied.
        if (args.empty()) {
            throw std::invalid_argument(
                "CONTROL REFINE needs ALL, NONE or ORIENTATION/CELL/DISTANCE/BEAM/TILT/AXIS"
            );
        }
        bool all = false;
        bool orientation = false;
        bool cell = false;
        bool distance = false;
        bool beam = false;
        bool tilt = false;
        bool axis = false;
        bool sweeplive = false;
        for (const auto& a : args) {
            const std::string w = upper(a);
            if (w == "ALL") {
                all = true;
            } else if (w == "NONE") {
                // Nothing positional; the flags below stay false.
            } else if (w.rfind("ORIENT", 0) == 0) {
                orientation = true;
            } else if (w == "CELL") {
                cell = true;
            } else if (w.rfind("DIST", 0) == 0) {
                distance = true;
            } else if (w == "BEAM") {
                beam = true;
            } else if (w == "TILT" || w == "TWIST" || w == "TILT/TWIST") {
                tilt = true;
            } else if (w == "AXIS" || w == "SPINDLE") {
                axis = true;
            } else if (w == "SWEEPLIVE") {
                sweeplive = true;
            } else {
                throw std::invalid_argument("CONTROL REFINE: unknown '" + a + "'");
            }
        }
        state_.refine_orientation = all || orientation;
        state_.refine_cell = all || cell;
        state_.refine_distance = all || distance;
        state_.refine_beam = all || beam;
        state_.refine_tilt_twist = all || tilt;
        state_.refine_spindle_axis = all || axis;
        state_.refine_sweep_live = sweeplive;
        return;
    }
    if (key == "INVERTX") {
        // INVERTX ON|OFF: handedness convention of the MATRIX (MOSFLM/ADSC
        // = ON, the default for a typed MATRIX; ProcessingLab .spt and XDS
        // XPARM frames = OFF). Selects the detector CCOM PROCESS uses.
        if (args.empty()) {
            throw std::invalid_argument("CONTROL INVERTX needs ON or OFF");
        }
        const std::string a0 = upper(args[0]);
        if (a0 == "ON" || a0 == "YES" || a0 == "1") {
            state_.spt_invertx = true;
        } else if (a0 == "OFF" || a0 == "NO" || a0 == "0") {
            state_.spt_invertx = false;
        } else {
            throw std::invalid_argument("CONTROL INVERTX needs ON or OFF");
        }
        return;
    }
    if (key == "PHI_OFFSET" || key == "PHIOFFSET") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL PHI_OFFSET needs 1 value");
        }
        state_.phi_offset_deg = require_double(args[0], "PHI_OFFSET");
        return;
    }
    if (key == "ERRORMODEL") {
        // ERRORMODEL PROFILE ON|OFF: also fit and apply the error model on
        // the profile column (IPR / SIGIPR). Default off -- see the comment
        // at the call site in CORRECT.
        if (args.size() >= 1 && upper(args[0]) == "PROFILE") {
            state_.error_model_profile =
                args.size() < 2 || upper(args[1]) == "ON";
            return;
        }
        throw std::invalid_argument(
            "CONTROL ERRORMODEL: expected PROFILE ON|OFF"
        );
    }
    if (key == "APERTURE") {
        // APERTURE ON|OFF: divide intensities by the fraction of the spot
        // flux the measured peak box encloses (default ON).
        state_.aperture_correction = args.empty() || upper(args[0]) == "ON";
        return;
    }
    if (key == "PEAKHALF" || key == "PEAK_HALF") {
        if (args.size() < 1) {
            throw std::invalid_argument("CONTROL PEAKHALF needs 1 integer");
        }
        state_.peak_half_px = require_int(args[0], "PEAKHALF");
        if (state_.peak_half_px < 1) {
            throw std::invalid_argument("CONTROL PEAKHALF must be >= 1");
        }
        return;
    }
    if (key == "DIVBOX") {
        // The regional half-box map is measured from strong spots, which sit
        // at low resolution, so its outer tiles go unsampled and inherit an
        // inner tile's box with no radial growth. ON fills them by scaling
        // the nearest measured tile along the divergence gradient
        // |r|^2 / D instead. Only the ratio is used, so sigma_D cancels --
        // which it must, since AUTOSIGMA back-derives sigma_D from the same
        // spot sigma the map is built from.
        //
        // OFF (default) is the historical flat copy.
        if (args.empty()) {
            throw std::invalid_argument("CONTROL DIVBOX needs ON or OFF");
        }
        const std::string u = upper(args[0]);
        if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.divbox_gradient = false;
            return;
        }
        if (u != "ON" && u != "YES" && u != "TRUE" && u != "1") {
            throw std::invalid_argument("CONTROL DIVBOX needs ON or OFF");
        }
        state_.divbox_gradient = true;
        return;
    }

    if (key == "PREDTABLE") {
        // Reuse one frame-invariant table of Ewald roots across the frames
        // of a refinement chunk instead of re-enumerating h/k/l per frame.
        // Section 17 measured prediction at 46-53% of parallel CPU against
        // integration's 17-19%, and found every quantity the loop computes
        // except the reach window and the partiality to depend only on
        // inputs that are frozen for the whole chunk.
        //
        // The table is cached on the bit patterns of those inputs, so a
        // geometry change simply misses and rebuilds: correctness does not
        // rest on the chunk claim, only speed does. OFF by default.
        if (args.empty()) {
            throw std::invalid_argument("CONTROL PREDTABLE needs ON or OFF");
        }
        const std::string u = upper(args[0]);
        if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.prediction_table = false;
            return;
        }
        if (u == "ON" || u == "YES" || u == "TRUE" || u == "1") {
            state_.prediction_table = true;
            return;
        }
        throw std::invalid_argument("CONTROL PREDTABLE needs ON or OFF");
    }
    if (key == "STAGETIME") {
        // Per-stage wall accounting for PROCESS, summed over threads, and
        // reported once the run ends. Measures where the time goes --
        // HDF5 lock contention, HDF5 itself, decode, prediction setup,
        // integration, or the serial consumer -- which a sampling profiler
        // separates only indirectly, because a thread blocked on a mutex
        // and a thread blocked at an OpenMP barrier both read as a wait.
        //
        // Reporting only; OFF (default) costs one relaxed load per probe.
        if (args.empty()) {
            throw std::invalid_argument("CONTROL STAGETIME needs ON or OFF");
        }
        const std::string u = upper(args[0]);
        if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.stage_timing = false;
            util::StageAccount::set_enabled(false);
            return;
        }
        if (u != "ON" && u != "YES" && u != "TRUE" && u != "1") {
            throw std::invalid_argument("CONTROL STAGETIME needs ON or OFF");
        }
        state_.stage_timing = true;
        util::StageAccount::reset();
        util::StageAccount::set_enabled(true);
        return;
    }

    if (key == "GAPFIT") {
        // Keep a peak box clipped by a module gap (or any DEFPIX-masked
        // pixel) and measure it with the profile column, which fits over the
        // valid pixels and rescales by the whole profile's volume. Summation
        // cannot measure such a box and is not used for those slices.
        //
        // OFF (default) is the MOSFLM-strict cull: one masked peak pixel
        // omits the slice. On thaumatin that is 9.1% of predicted slices,
        // all of them on the Eiger module-gap bands.
        if (args.empty()) {
            throw std::invalid_argument(
                "CONTROL GAPFIT needs ON [fraction] or OFF"
            );
        }
        const std::string u = upper(args[0]);
        if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.min_valid_peak_frac = 1.0;
            return;
        }
        if (u != "ON" && u != "YES" && u != "TRUE" && u != "1") {
            throw std::invalid_argument("CONTROL GAPFIT needs ON or OFF");
        }
        double frac = 0.5;
        if (args.size() > 1) {
            frac = require_double(args[1], "GAPFIT fraction");
            if (!(frac > 0.0) || frac > 1.0) {
                throw std::invalid_argument(
                    "CONTROL GAPFIT fraction must be in (0, 1]"
                );
            }
        }
        state_.min_valid_peak_frac = frac;
        return;
    }
    if (key == "EPSPROBE" || key == "EPS_PROBE") {
        // Stage B of doc/PL_3D_EWALD_PROFILE_PLAN.md: measure the spot width
        // in XDS's standard reflection coordinates {e1, e2, e3} and print it
        // per 2theta bin and detector tile. Diagnostic only -- it never
        // reaches an intensity, a sigma or a FLAG. Kabsch's premise holds on
        // this detector only if the widths come out flat in 2theta.
        if (args.empty()) {
            throw std::invalid_argument("CONTROL EPSPROBE needs ON or OFF");
        }
        const std::string u = upper(args[0]);
        if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.eps_probe = false;
            return;
        }
        if (u != "ON" && u != "YES" && u != "TRUE" && u != "1") {
            throw std::invalid_argument("CONTROL EPSPROBE needs ON or OFF");
        }
        state_.eps_probe = true;
        return;
    }
    if (key == "WIDEN_EWALD" || key == "WIDENEWALD") {
        if (args.empty()) {
            state_.widen_ewald_with_mosaic = true;
            return;
        }
        const std::string u = upper(args[0]);
        if (u == "ON" || u == "YES" || u == "TRUE" || u == "1") {
            state_.widen_ewald_with_mosaic = true;
        } else if (u == "OFF" || u == "NO" || u == "FALSE" || u == "0") {
            state_.widen_ewald_with_mosaic = false;
        } else {
            state_.mosaic_ewald_scale = require_double(args[0], "WIDEN_EWALD");
            state_.widen_ewald_with_mosaic = state_.mosaic_ewald_scale > 0.0;
        }
        return;
    }
    if (key == "AUTOINDEX") {
        parse_autoindex_args(args);
        return;
    }
    if (key == "FINDSPOTS") {
        parse_findspots_args(args);
        return;
    }
    if (key == "STRATEGY") {
        parse_strategy_args(args);
        return;
    }
    if (key == "CORRECT") {
        state_.correct_pending = true;
        state_.correct_done = false;
        return;
    }
    if (key == "MULTILATTICE" || key == "LATTICE") {
        // MULTILATTICE followed by 9 matrix numbers (extra lattice).
        if (args.size() < 9) {
            throw std::invalid_argument(
                "CONTROL MULTILATTICE needs 9 orientation-matrix values"
            );
        }
        Eigen::Matrix3d m;
        m << require_double(args[0], "MULTILATTICE"),
            require_double(args[1], "MULTILATTICE"),
            require_double(args[2], "MULTILATTICE"),
            require_double(args[3], "MULTILATTICE"),
            require_double(args[4], "MULTILATTICE"),
            require_double(args[5], "MULTILATTICE"),
            require_double(args[6], "MULTILATTICE"),
            require_double(args[7], "MULTILATTICE"),
            require_double(args[8], "MULTILATTICE");
        state_.extra_lattices.push_back(m);
        return;
    }
    if (key == "UNTRUSTED") {
        // UNTRUSTED RECTANGLE|ELLIPSE x1 x2 y1 y2, UNTRUSTED QUADRILATERAL
        // x1 y1 … x4 y4 (XDS pixels), UNTRUSTED CLEAR.
        if (!args.empty() && upper(args[0]) == "CLEAR") {
            state_.defpix.untrusted.clear();
        } else {
            state_.defpix.untrusted.push_back(diffraction::parse_untrusted_region(args));
        }
        return;
    }
    if (key == "EXCLUDE") {
        // EXCLUDE RESOLUTION d1 d2, EXCLUDE ICE, EXCLUDE CLEAR.
        const std::string what = args.empty() ? std::string() : upper(args[0]);
        auto& ranges = state_.defpix.excluded_resolution;
        if (what == "CLEAR") {
            ranges.clear();
        } else if (what == "ICE") {
            const auto ice = diffraction::ice_ring_ranges();
            ranges.insert(ranges.end(), ice.begin(), ice.end());
        } else if (what.rfind("RES", 0) == 0 && args.size() == 3) {
            ranges.push_back({require_double(args[1], "EXCLUDE RESOLUTION"),
                              require_double(args[2], "EXCLUDE RESOLUTION")});
        } else {
            throw std::invalid_argument("CONTROL EXCLUDE needs RESOLUTION d1 d2, ICE or CLEAR");
        }
        return;
    }
    if (key == "DEFPIX") {
        // DEFPIX [ON|OFF] [FRAMES n] [VALUE_RANGE lo hi] [SHADOWS ON|OFF]
        //        [DEFECTS ON|OFF] [HALO ON|OFF] [FILE name|OFF]
        auto& d = state_.defpix;
        const auto on = [&](std::size_t i) {
            if (i >= args.size()) {
                throw std::invalid_argument("CONTROL DEFPIX " + upper(args[i - 1]) + " needs ON or OFF");
            }
            const std::string v = upper(args[i]);
            return v == "ON" || v == "YES" || v == "1";
        };
        if (args.empty()) {
            d.enabled = true;
        }
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string a = upper(args[i]);
            if (a == "ON" || a == "OFF") {
                d.enabled = a == "ON";
            } else if (a == "FRAMES" && i + 1 < args.size()) {
                d.frames = std::clamp(require_int(args[++i], "DEFPIX FRAMES"), 1, 50);
            } else if (a == "VALUE_RANGE" && i + 2 < args.size()) {
                d.value_range_low = require_double(args[++i], "DEFPIX VALUE_RANGE");
                d.value_range_high = require_double(args[++i], "DEFPIX VALUE_RANGE");
            } else if (a == "SHADOWS") {
                d.find_shadows = on(++i);
            } else if (a == "DEFECTS") {
                d.find_defects = on(++i);
            } else if (a == "HALO") {
                d.find_halo = on(++i);
            } else if (a == "FILE" && i + 1 < args.size()) {
                const std::string f = args[++i];
                state_.defpix_file = upper(f) == "OFF" ? std::filesystem::path() : std::filesystem::path(f);
            } else {
                throw std::invalid_argument(
                    "CONTROL DEFPIX: unexpected '" + args[i] +
                    "' (ON, OFF, FRAMES n, VALUE_RANGE lo hi, SHADOWS ON|OFF, DEFECTS ON|OFF, HALO ON|OFF, FILE name|OFF)"
                );
            }
        }
        return;
    }
    if (key == "GO" || key == "RUN") {
        return;
    }
    if (key == "EXIT" || key == "QUIT") {
        state_.exit_requested = true;
        return;
    }
    if (is_unimplemented_major(key)) {
        throw std::runtime_error(
            "CONTROL: keyword '" + key +
            "' is not yet implemented in the C++ core (Phase E)"
        );
    }
    // Harmless / deferred keywords (GENFILE, NEWMAT, TITLE, …): warn once.
    if (warned_unknown_.insert(key).second) {
        std::cerr << " *** WARNING **   CONTROL: ignoring unknown keyword "
                  << key << '\n';
    }
}

void ControlSession::parse_line(std::string_view raw) {
    const std::string line = strip_comment(raw);
    if (line.empty()) {
        return;
    }

    if (matrix_needed_ > 0) {
        const auto tok = tokenize(line);
        std::vector<double> vals;
        vals.reserve(tok.size());
        for (const auto& t : tok) {
            vals.push_back(require_double(t, "MATRIX"));
        }
        ingest_matrix_numbers(vals);
        return;
    }

    const auto tok = tokenize(line);
    if (tok.empty()) {
        return;
    }
    const std::string key = upper(tok[0]);
    std::vector<std::string> args(tok.begin() + 1, tok.end());
    apply_keyword(key, args);
}

void ControlSession::parse_file(const std::filesystem::path& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("CONTROL: cannot open " + path.string());
    }
    std::string line;
    while (std::getline(in, line)) {
        parse_line(line);
        if (state_.exit_requested) {
            break;
        }
    }
    if (matrix_needed_ > 0) {
        throw std::runtime_error("CONTROL: incomplete MATRIX (need 9 numbers)");
    }
}

namespace {

bool path_looks_hdf5(const std::filesystem::path& path) {
    std::string e = path.extension().string();
    for (char& c : e) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return e == ".h5" || e == ".nxs" || e == ".hdf5";
}

/// XDS-lite auto σM / σD: infer reflecting range from partial FRACTIONCALC
/// and oscillation width (rocking ≈ osc / frac for partials).
bool auto_estimate_sigma_msd(
    ControlState& state,
    const diffraction::ProcessResult& acc,
    double osc_w_deg
) {
    if (!state.auto_sigma_msd || !(osc_w_deg > 1e-6)) {
        return false;
    }
    std::vector<double> rockings;
    rockings.reserve(256);
    for (const auto& row : acc.mosflm_reflections) {
        if (row.flag != 0 || !(row.sigma > 0.0f)) {
            continue;
        }
        if (static_cast<double>(row.intensity / row.sigma) < 5.0) {
            continue;
        }
        const double f = static_cast<double>(row.fractioncalc);
        if (f > 0.08 && f < 0.95) {
            rockings.push_back(osc_w_deg / f);
        }
    }
    if (rockings.size() < 40) {
        return false;
    }
    const std::size_t mid = rockings.size() / 2U;
    std::nth_element(
        rockings.begin(), rockings.begin() + static_cast<std::ptrdiff_t>(mid),
        rockings.end()
    );
    const double rocking = rockings[mid];
    // Split rocking into mosaic + small divergence (XDS σM / σD stand-in).
    const double div = std::clamp(0.15 * rocking, 0.01, 0.25);
    double mosaic = std::clamp(rocking - div, 0.05, 2.0);
    // If MOSAIC was set in CONTROL, only seed DIV; do not rewrite mosaic.
    if (state.has_mosaic) {
        if (!state.has_divergence) {
            state.divh_deg = div;
            state.divv_deg = div;
            state.has_divergence = true;
            std::cout << std::fixed << std::setprecision(3);
            std::cout << "  AUTOSIGMA: DIV=" << div
                      << " (MOSAIC kept " << state.mosaic_deg << ")\n";
            return true;
        }
        return false;
    }
    const bool changed = std::fabs(mosaic - state.mosaic_deg) > 0.02;
    if (!changed) {
        return false;
    }
    state.mosaic_deg = mosaic;
    state.has_mosaic = true;
    state.divh_deg = div;
    state.divv_deg = div;
    state.has_divergence = true;
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "  AUTOSIGMA: MOSAIC=" << mosaic << " DIV=" << div
              << " (from " << rockings.size() << " partials)\n";
    return true;
}

/// Strong spots centred on this frame, with observed centroids, for
/// :class:`refinement::PositionalRefiner`. Uses the profile observations
/// (original Miller indices, 1:1 with ``predictions``).
void collect_positional_observations(
    const diffraction::ProcessResult& one,
    std::vector<refinement::PositionalObservation>& out
) {
    const double f0 = one.scan.phi_start_deg;
    const double f1 = one.scan.phi_end_deg;
    const std::size_t n =
        std::min(one.profile_observations.size(), one.predictions.size());
    for (std::size_t i = 0; i < n; ++i) {
        const auto& o = one.profile_observations[i];
        const auto& pr = one.predictions[i];
        if (!o.ok || o.overlapped || !std::isfinite(o.xobs_px) ||
            !std::isfinite(o.yobs_px) || !(o.summation_sigma > 0.0) ||
            o.summation_intensity < 3.0 * o.summation_sigma) {
            continue;
        }
        const double mid = 0.5 * (pr.phi_begin_deg + pr.phi_end_deg);
        if (f1 > f0 && (mid < f0 || mid >= f1)) {
            continue;
        }
        out.push_back({o.h, o.k, o.l, mid, o.xobs_px, o.yobs_px, 1.0});
    }
}

/// FINDSPOTS spots as positional observations (XDS IDXREF's input): their
/// centroids come from the spot finder, so unlike measurement-box centroids
/// they are not pulled toward a poor prediction. Indexed with the current
/// matrix; spots further than ``max_dev`` from integer h, k, l are left out.
std::vector<refinement::PositionalObservation> spot_list_observations(
    const indexing::SpotList& spots,
    const ControlState& state,
    double wavelength_A,
    double distance_mm,
    double image_beam_x_mm,
    double image_beam_y_mm,
    double pixel_x_mm,
    double pixel_y_mm,
    double yscale,
    double phi_sigma_deg,
    double max_dev = 0.3
) {
    std::vector<float> x;
    std::vector<float> y;
    std::vector<float> z;
    // One reciprocal vector per spot, in order (every spot maps).
    (void)indexing::spots_to_rlp_xyz(
        spots, {}, {distance_mm, wavelength_A, image_beam_x_mm, image_beam_y_mm}, x, y, z
    );
    const Eigen::Matrix3d to_hkl =
        mosflm_amat_to_xyz_reciprocal(state.amat, wavelength_A, state.spt_invertx).inverse();
    std::vector<refinement::PositionalObservation> out;
    for (std::size_t i = 0; i < x.size() && i < spots.spots.size(); ++i) {
        const Eigen::Vector3d f = to_hkl * Eigen::Vector3d(x[i], y[i], z[i]);
        const Eigen::Vector3d n = f.array().round().matrix();
        if ((f - n).cwiseAbs().maxCoeff() > max_dev || n.isZero()) {
            continue;
        }
        const auto& s = spots.spots[i];
        // Same mapping as IDXREF (build_idxref_observations): .spt image mm
        // → MOSFLM XDET/YDET pixels, the frame the predictor works in.
        refinement::PositionalObservation o;
        o.h = static_cast<int>(n.x());
        o.k = static_cast<int>(n.y());
        o.l = static_cast<int>(n.z());
        cpp_mm_to_mosflm_xdet_yscale(
            s.y_mm - image_beam_y_mm, s.x_mm - image_beam_x_mm, image_beam_x_mm, image_beam_y_mm,
            pixel_x_mm, pixel_y_mm, yscale, o.xdet_obs_px, o.ydet_obs_px
        );
        // Merged spots carry their intensity-weighted φ centroid.
        o.phi_deg = s.phi_end_deg;
        o.phi_obs_deg = s.phi_end_deg;
        o.phi_sigma_deg = phi_sigma_deg;
        out.push_back(o);
    }
    return out;
}

/// Keep equal counts per radius band so a strongest-N list (FINDSPOTS,
/// inner-biased) still constrains tilt/twist at the detector edge.
std::vector<refinement::PositionalObservation> stratify_by_radius(
    const std::vector<refinement::PositionalObservation>& obs,
    double beam_col,
    double beam_row,
    std::size_t per_band = 400,
    int n_bands = 4
) {
    if (obs.size() <= per_band || n_bands < 2) {
        return obs;
    }
    double rmax = 0.0;
    std::vector<double> rad(obs.size());
    for (std::size_t i = 0; i < obs.size(); ++i) {
        rad[i] = std::hypot(
            obs[i].xdet_obs_px - beam_col, obs[i].ydet_obs_px - beam_row
        );
        rmax = std::max(rmax, rad[i]);
    }
    if (!(rmax > 1.0)) {
        return obs;
    }
    std::vector<std::vector<std::size_t>> band(static_cast<std::size_t>(n_bands));
    for (std::size_t i = 0; i < obs.size(); ++i) {
        const int b = std::min(
            n_bands - 1, static_cast<int>(n_bands * rad[i] / rmax)
        );
        band[static_cast<std::size_t>(b)].push_back(i);
    }
    std::vector<refinement::PositionalObservation> out;
    out.reserve(per_band * static_cast<std::size_t>(n_bands));
    std::cout << "    radius-stratified centroids:";
    for (int b = 0; b < n_bands; ++b) {
        const auto& idx = band[static_cast<std::size_t>(b)];
        const std::size_t take = std::min(per_band, idx.size());
        std::cout << ' ' << take << "/" << idx.size();
        if (take == 0) {
            continue;
        }
        const std::size_t stride = idx.size() / take;
        for (std::size_t k = 0; k < take; ++k) {
            out.push_back(obs[idx[k * stride]]);
        }
    }
    std::cout << " (per band, of " << obs.size() << ")\n";
    return out;
}

void log_residual_by_radius(
    const std::vector<refinement::PositionalObservation>& obs,
    const OrientationMatrix& om,
    double wavelength_A,
    DetectorGeometry det,
    double beam_x_mm,
    double beam_y_mm,
    double spindle_ay,
    double spindle_az
) {
    det.use_rotmat2 = true;
    const Eigen::Vector3d axis = spindle_axis_unit(spindle_ay, spindle_az);
    const double px = det.pixel_size_x_mm > 0.0 ? det.pixel_size_x_mm : 0.075;
    const double py = det.pixel_size_y_mm > 0.0 ? det.pixel_size_y_mm : px;
    const double bc = beam_x_mm / px;
    const double br = beam_y_mm / py;
    constexpr int kBands = 4;
    constexpr int kQuad = 4;
    constexpr double kEdge[kBands + 1] = {0.0, 700.0, 1400.0, 1900.0, 1.0e9};
    double sx[kBands][kQuad]{};
    double sy[kBands][kQuad]{};
    double s2[kBands][kQuad]{};
    int n[kBands][kQuad]{};
    for (const auto& o : obs) {
        const bool has_phi = std::isfinite(o.phi_obs_deg);
        const double phi = refinement::nearest_ewald_phi_deg(
            om.miller_to_lab(o.h, o.k, o.l), wavelength_A,
            has_phi ? o.phi_obs_deg : o.phi_deg, axis
        );
        double x = 0.0;
        double y = 0.0;
        if (!std::isfinite(phi) ||
            !refinement::predict_xdet_ydet_px(
                om, o.h, o.k, o.l, phi, wavelength_A, det, beam_x_mm, beam_y_mm,
                x, y, axis
            )) {
            continue;
        }
        const double dx = x - o.xdet_obs_px;
        const double dy = y - o.ydet_obs_px;
        const double rad = std::hypot(o.xdet_obs_px - bc, o.ydet_obs_px - br);
        int band = kBands - 1;
        for (int b = 0; b < kBands; ++b) {
            if (rad < kEdge[b + 1]) {
                band = b;
                break;
            }
        }
        const int q = (o.xdet_obs_px < bc ? 0 : 1) + (o.ydet_obs_px < br ? 0 : 2);
        sx[band][q] += dx;
        sy[band][q] += dy;
        s2[band][q] += dx * dx + dy * dy;
        ++n[band][q];
    }
    std::cout << "    residual by radius / quadrant (pred−obs px;"
                 " q= x-y-  x+y-  x-y+  x+y+):\n";
    for (int b = 0; b < kBands; ++b) {
        int nt = 0;
        double stx = 0.0;
        double sty = 0.0;
        double st2 = 0.0;
        std::cout << "      r " << std::fixed << std::setprecision(0) << kEdge[b]
                  << "–" << (kEdge[b + 1] > 1.0e8 ? 9999.0 : kEdge[b + 1]) << "  ";
        for (int q = 0; q < kQuad; ++q) {
            const int nq = n[b][q];
            nt += nq;
            stx += sx[b][q];
            sty += sy[b][q];
            st2 += s2[b][q];
            if (nq < 5) {
                std::cout << "  —";
                continue;
            }
            std::cout << std::setprecision(2) << " (" << sx[b][q] / nq << ","
                      << sy[b][q] / nq << ")";
        }
        if (nt >= 5) {
            std::cout << "  n=" << nt << " rms=" << std::setprecision(2)
                      << std::sqrt(st2 / nt) << " mean " << stx / nt << ","
                      << sty / nt;
        }
        std::cout << '\n';
    }
}

/// Which parameters a positional refinement may move.
enum class RefineScope {
    /// Everything REFINE allows: the pre-refinement, which sets the cell
    /// and detector tilt/twist for the sweep.
    Global,
    /// One block of frames: misset, beam and distance only (XDS INTEGRATE's
    /// default). Over a few degrees the spot radii fix only distance ÷ cell,
    /// and twist trades with the misset, so a free cell and tilt/twist
    /// wander together from block to block (76c1b: distance 385 → 392 mm,
    /// c 71.8 → 74.5 Å, twist −4 → −12 mrad) and pull the predicted φ off
    /// the spots. Distance alone takes up the radial scale without moving φ.
    Block,
    /// Fallback when a block's step exceeds the caps: misset and beam only,
    /// so the crystal is still followed.
    Orientation,
    /// The sweep so far (XDS CORRECT-like): misset, cell and tilt/twist from
    /// observations pooled over a wide φ range, which fixes the cell's shape
    /// where a few degrees cannot. Distance and beam stay with the blocks.
    Sweep,
};

/// MOSFLM-style positional refinement of misset, symmetry-constrained cell,
/// distance and beam against observed centroids; applies the result to
/// CONTROL state when the residual improves.
///
/// \return True if the geometry was updated.
bool refine_geometry_positional(
    ControlState& state,
    const std::vector<refinement::PositionalObservation>& obs,
    const DetectorGeometry& det,
    double image_beam_x_mm,
    double image_beam_y_mm,
    std::string_view label,
    RefineScope scope = RefineScope::Global
) {
    const gemmi::SpaceGroup* sg =
        state.has_symmetry
            ? crystal::SpaceGroupInfo::find_by_number(state.symmetry_number)
            : nullptr;
    const double lam = det.wavelength_A > 0.0 ? det.wavelength_A : state.wavelength_A;
    // MOSFLM [A] is λ-scaled (A = λ·UB_mosflm); the predictor wants Å⁻¹.
    const auto orient =
        OrientationMatrix::from_mosflm_orientation_matrix(state.amat, lam);
    refinement::PositionalRefinementSettings settings;
    settings.refine_orientation = state.refine_orientation;
    const bool wide = scope == RefineScope::Global || scope == RefineScope::Sweep;
    settings.refine_cell = state.refine_cell && wide;
    settings.refine_distance =
        state.refine_distance && (scope == RefineScope::Global || scope == RefineScope::Block);
    // Sweep keeps beam fixed (block refine already tracks it).
    settings.refine_beam = state.refine_beam && scope != RefineScope::Sweep;
    settings.refine_tilt_twist = state.refine_tilt_twist && wide;
    settings.spindle_ay = state.spindle_ay;
    settings.spindle_az = state.spindle_az;
    settings.refine_spindle_axis = state.refine_spindle_axis &&
                                   scope == RefineScope::Global;
    // Global runs before any frame is integrated and there is no better
    // geometry to keep, so it is judged on improvement alone (it starts from
    // the indexing solution and legitimately comes down from several px).
    // Every later scope updates a geometry that already predicts spots to
    // ~0.5 px, so a fit is only worth applying if it still fits afterwards:
    // the peak box is ±3 px, and a geometry accepted at a larger residual
    // mis-integrates every frame until the next update.
    if (scope != RefineScope::Global) {
        settings.max_accept_rms_px = state.refine_accept_rms_px;
    }
    const auto res = refinement::PositionalRefiner{}.refine(
        orient, sg, lam, det, image_beam_x_mm, image_beam_y_mm, obs, settings
    );
    std::cout << std::fixed << std::setprecision(3) << "  POSITIONAL REFINE ("
              << label << (scope == RefineScope::Orientation ? ", misset and beam only" : "")
              << "): n=" << res.n_used << "/" << res.n_input;
    if (!res.ok) {
        std::cout << " rms0=" << res.rms_initial_px << " px (not applied: "
                  << res.reason << ")\n";
        // A block that moves too far, or lands on too large a residual with
        // the cell and tilt/twist free, may still be followed with fewer
        // parameters.
        if (scope == RefineScope::Block &&
            (res.reason.starts_with("change exceeds caps") ||
             res.reason.starts_with("residual "))) {
            return refine_geometry_positional(
                state, obs, det, image_beam_x_mm, image_beam_y_mm, label, RefineScope::Orientation
            );
        }
        return false;
    }
    std::cout << " rms=" << res.rms_initial_px << "→" << res.rms_px << " (xy " << std::setprecision(2)
              << res.rms_xy_px << " px, mean " << res.mean_dx_px << "," << res.mean_dy_px << " px, φ "
              << res.rms_phi_deg << "°, moved " << res.predicted_shift_px << " px)"
              << std::setprecision(3)
              << " DISTANCE " << det.distance_mm << "→" << res.distance_mm
              << " BEAM " << res.beam_x_mm << " " << res.beam_y_mm
              << " TILT/TWIST " << std::setprecision(2) << res.tilt_mrad << "/"
              << res.twist_mrad << " AXIS " << 1000.0 * res.spindle_ay << "/"
              << 1000.0 * res.spindle_az << " mrad" << std::setprecision(3) << " CELL "
              << std::setprecision(3) << res.cell.a << " " << res.cell.b << " "
              << res.cell.c << " " << std::setprecision(2) << res.cell.alpha_deg
              << " " << res.cell.beta_deg << " " << res.cell.gamma_deg
              << (res.improved ? " (applied)" : " (no improvement)") << '\n';
    {
        DetectorGeometry det_r = det;
        det_r.distance_mm = res.distance_mm;
        det_r.tilt_mrad = res.tilt_mrad;
        det_r.twist_mrad = res.twist_mrad;
        det_r.use_rotmat2 = true;
        log_residual_by_radius(
            obs, res.orientation, lam, det_r, res.beam_x_mm, res.beam_y_mm,
            res.spindle_ay, res.spindle_az
        );
    }
    if (!res.improved) {
        return false;
    }
    if (scope == RefineScope::Block) {
        state.last_block_xy_rms_px = res.rms_xy_px;
        if (res.rms_xy_px > 0.0 && res.rms_xy_px <= 0.55) {
            ++state.good_xy_blocks;
        } else {
            state.good_xy_blocks = 0;
        }
    }
    state.amat = cpp_ub_to_mosflm_amat(res.orientation.ub(), lam);
    state.has_matrix = true;
    state.cell = res.cell;
    state.has_cell = true;
    state.distance_mm = res.distance_mm;
    state.has_distance = true;
    state.beam_x_mm = res.beam_x_mm;
    state.beam_y_mm = res.beam_y_mm;
    state.has_beam = true;
    state.tilt_mrad = res.tilt_mrad;
    state.twist_mrad = res.twist_mrad;
    state.spindle_ay = res.spindle_ay;
    state.spindle_az = res.spindle_az;
    state.use_rotmat2 = true;
    return true;
}

/// Complete, strong summed reflections with observed centroid and φ. The
/// φ centroid error is taken as ``max(osc, 0.35 σφ)`` (``σφ = WIDTH/6``),
/// which matched the observed spread against XDS on 76c1b.
void collect_summed_observations(
    const std::vector<crystal::MosflmReflection>& summed,
    double osc_deg,
    std::vector<refinement::PositionalObservation>& out
) {
    for (const auto& r : summed) {
        if (r.mpart != 0 || r.flag != 0 || !(r.sigma > 0.0f) ||
            r.intensity < 3.0f * r.sigma || !std::isfinite(r.xdet_obs) ||
            !std::isfinite(r.ydet_obs) || !std::isfinite(r.phi_obs)) {
            continue;
        }
        refinement::PositionalObservation o;
        o.h = r.h0;
        o.k = r.k0;
        o.l = r.l0;
        o.phi_deg = r.phi_obs;
        o.xdet_obs_px = r.xdet_obs;
        o.ydet_obs_px = r.ydet_obs;
        o.phi_obs_deg = r.phi_obs;
        o.phi_sigma_deg = std::max(osc_deg, 0.35 * static_cast<double>(r.width) / 6.0);
        out.push_back(o);
    }
}

/// XDS reflecting-range estimate. :func:`diffraction::fit_rocking_width`
/// returns σ_M, the median standard deviation of ε = ζ Δφ inside a fixed
/// 1° cap. First seed adopts the fit; later steps use EMA (α=0.3) and
/// asymmetric gains (0.7 down / 0.35 up, +0.015° up cap). Apply if
/// ``|Δ| ≥ 0.001°``.
/// \return True if MOSAIC changed.
bool estimate_rocking_width(
    ControlState& state,
    const std::vector<crystal::MosflmReflection>& slices,
    double osc_w_deg
) {
    if (!state.auto_sigma_msd || state.mosaic_from_user || !(osc_w_deg > 0.0)) {
        return false;
    }
    const double sigma_now = std::max(state.mosaic_deg, 1e-3);
    const auto fit = diffraction::fit_rocking_width(slices, sigma_now, osc_w_deg);
    if (!fit) {
        return false;
    }
    // EMA of fits damps single-block spikes; first seed still jumps.
    state.mosaic_fit_ema_deg = diffraction::mosaic_fit_ema_update(
        state.mosaic_fit_ema_deg, fit->sigma_m_deg, state.mosaic_fit_ema_set
    );
    state.mosaic_fit_ema_set = true;
    const double target = state.mosaic_fit_ema_deg;
    // Global MOSAIC: restore upward freeze (Lever A failed the R-meas gate).
    // Lever B: still record EMA on mosaic_schedule for scan-varying prediction.
    const bool freeze_up =
        state.has_mosaic && state.process_phi_covered_deg >= 90.0 &&
        ((state.process_phi_covered_deg >= 180.0) ||
         (state.good_xy_blocks >= 3 && state.last_block_xy_rms_px > 0.0 &&
          state.last_block_xy_rms_px <= 0.55));
    double mosaic = diffraction::mosaic_step_toward_fit(
        state.mosaic_deg, target, !state.has_mosaic
    );
    bool frozen = false;
    if (freeze_up && mosaic > state.mosaic_deg + 1e-6) {
        if (target < state.mosaic_deg - 1e-6) {
            mosaic = diffraction::mosaic_step_toward_fit(
                state.mosaic_deg, target, false
            );
        } else {
            frozen = true;
            mosaic = state.mosaic_deg;
            std::cout << std::fixed << std::setprecision(3) << "  SIGMAR: "
                      << fit->sigma_m_deg << " deg (EMA " << target
                      << ") from " << fit->n_reflections
                      << " reflections → MOSAIC upward frozen at "
                      << state.mosaic_deg << " (φ="
                      << state.process_phi_covered_deg << "° xyRMS="
                      << std::setprecision(2) << state.last_block_xy_rms_px
                      << " px)\n";
        }
    }
    // Schedule uses EMA so prediction can widen late even when applied freezes.
    state.mosaic_schedule.push_back({state.process_phi_covered_deg, target});
    state.mosaic_trace.push_back(
        {state.process_phi_covered_deg, state.mosaic_trace_frame,
         fit->sigma_m_deg, target, mosaic, frozen ? 1 : 0, fit->n_reflections,
         state.mosaic_trace_newald}
    );
    if (frozen) {
        return false;
    }
    std::cout << std::fixed << std::setprecision(3) << "  SIGMAR: "
              << fit->sigma_m_deg << " deg (EMA " << target << ") from "
              << fit->n_reflections << " reflections → MOSAIC "
              << state.mosaic_deg << "→" << mosaic << '\n';
    if (std::fabs(mosaic - state.mosaic_deg) < 0.001) {
        return false;
    }
    state.mosaic_deg = mosaic;
    state.has_mosaic = true;
    return true;
}

/// σ_M for prediction at φ: latest schedule entry with phi_mid ≤ φ.
double mosaic_for_prediction(const ControlState& state, double phi_deg) {
    if (state.mosaic_schedule.empty()) {
        return state.mosaic_deg;
    }
    double m = state.mosaic_schedule.front().mosaic_deg;
    for (const auto& e : state.mosaic_schedule) {
        if (e.phi_mid_deg <= phi_deg) {
            m = e.mosaic_deg;
        } else {
            break;
        }
    }
    return m;
}

void append_process_result(
    diffraction::ProcessResult& acc,
    diffraction::ProcessResult&& one,
    int batch,
    bool holdout_eval = false
) {
    for (auto& row : one.mosflm_reflections) {
        row.batch = batch;
    }
    for (auto& po : one.profile_observations) {
        po.profile_batch = batch;
        po.profile_holdout_eval = holdout_eval;
    }
    acc.batch_scans.push_back(
        {batch, one.scan.phi_start_deg, one.scan.phi_end_deg}
    );
    acc.n_overlapped += one.n_overlapped;
    acc.n_profile_ok += one.n_profile_ok;
    acc.n_omitted += one.n_omitted;
    acc.n_omit_not_ok += one.n_omit_not_ok;
    acc.n_omit_few_bg += one.n_omit_few_bg;
    acc.n_omit_minfrac += one.n_omit_minfrac;
    acc.n_omit_overlap_sum += one.n_omit_overlap_sum;
    acc.n_omit_sweep_edge += one.n_omit_sweep_edge;
    acc.n_overlap_flagged += one.n_overlap_flagged;
    for (auto& e : one.omit_events) {
        e.batch = batch;
        acc.omit_events.push_back(e);
    }
    acc.predictions.insert(
        acc.predictions.end(),
        std::make_move_iterator(one.predictions.begin()),
        std::make_move_iterator(one.predictions.end())
    );
    acc.integrated.insert(
        acc.integrated.end(),
        std::make_move_iterator(one.integrated.begin()),
        std::make_move_iterator(one.integrated.end())
    );
    acc.meas_observations.insert(
        acc.meas_observations.end(),
        std::make_move_iterator(one.meas_observations.begin()),
        std::make_move_iterator(one.meas_observations.end())
    );
    acc.profile_observations.insert(
        acc.profile_observations.end(),
        std::make_move_iterator(one.profile_observations.begin()),
        std::make_move_iterator(one.profile_observations.end())
    );
    acc.mtz_reflections.insert(
        acc.mtz_reflections.end(),
        std::make_move_iterator(one.mtz_reflections.begin()),
        std::make_move_iterator(one.mtz_reflections.end())
    );
    acc.mosflm_reflections.insert(
        acc.mosflm_reflections.end(),
        std::make_move_iterator(one.mosflm_reflections.begin()),
        std::make_move_iterator(one.mosflm_reflections.end())
    );
    // Keep last frame's postrefinement summary if any.
    if (one.postrefinement.ok) {
        acc.postrefinement = std::move(one.postrefinement);
    }
}

/// Per-image counters for XDS INTEGRATE-style PROCESS logging.
struct ProcessImageStats {
    int ier{0};
    double scale{1.0};
    std::size_t nbkg{0};
    std::size_t novl{0};
    std::size_t newald{0};
    std::size_t nstrong{0};
    std::size_t nrej{0};
    double sigmab{0.0};
    double sigmar{0.0};
    double mean_isigi{0.0};
    std::size_t n_integrated{0};
};

ProcessImageStats make_process_image_stats(
    const diffraction::ProcessResult& one,
    double sigmab,
    double sigmar
) {
    ProcessImageStats s;
    s.sigmab = sigmab;
    s.sigmar = sigmar;
    s.newald = one.predictions.size();
    s.novl = one.n_overlapped;
    s.nrej = one.n_omitted;
    s.nstrong = one.n_profile_ok;
    s.n_integrated = one.mtz_reflections.size();

    for (const auto& obs : one.integrated) {
        if (obs.npix_bg > 0) {
            s.nbkg += static_cast<std::size_t>(obs.npix_bg);
        }
    }
    if (s.nbkg == 0) {
        for (const auto& obs : one.meas_observations) {
            if (obs.npix_bg > 0) {
                s.nbkg += static_cast<std::size_t>(obs.npix_bg);
            }
        }
    }

    double sum_isigi = 0.0;
    std::size_t n_isigi = 0;
    for (const auto& row : one.mosflm_reflections) {
        if (row.flag != 0) {
            continue;
        }
        if (!(row.sigma > 0.0f) || !std::isfinite(row.sigma) ||
            !std::isfinite(row.intensity)) {
            continue;
        }
        sum_isigi += static_cast<double>(row.intensity / row.sigma);
        ++n_isigi;
    }
    if (n_isigi > 0) {
        s.mean_isigi = sum_isigi / static_cast<double>(n_isigi);
    }
    if (s.nstrong == 0 && n_isigi > 0) {
        // Fallback when profile learning did not fill n_profile_ok.
        for (const auto& row : one.mosflm_reflections) {
            if (row.flag == 0 && row.sigma > 0.0f &&
                row.intensity / row.sigma >= 3.0f) {
                ++s.nstrong;
            }
        }
    }
    return s;
}

void print_process_integrate_header(
    const ControlState& state,
    int first,
    int last,
    const std::filesystem::path& image_example,
    double osc_range_deg,
    double start_angle_deg,
    const image::ImageMetadata& img_meta
) {
    // Prefer image-header geometry when CONTROL did not override.
    const double wavelength =
        state.has_wavelength ? state.wavelength_A
                             : (img_meta.wavelength_angstrom > 0.0
                                    ? img_meta.wavelength_angstrom
                                    : state.wavelength_A);
    const double distance =
        state.has_distance ? state.distance_mm
                           : (img_meta.detector_distance_mm > 0.0
                                  ? img_meta.detector_distance_mm
                                  : state.distance_mm);
    const double pixel_x =
        state.has_pixel ? state.pixel_x_mm
                        : (img_meta.pixel_size_x_mm > 0.0
                               ? img_meta.pixel_size_x_mm
                               : state.pixel_x_mm);
    const double pixel_y =
        state.has_pixel ? state.pixel_y_mm
                        : (img_meta.pixel_size_y_mm > 0.0
                               ? img_meta.pixel_size_y_mm
                               : state.pixel_y_mm);
    const double beam_x =
        state.has_beam ? state.beam_x_mm
                       : (img_meta.beam_x_mm > 0.0 ? img_meta.beam_x_mm
                                                   : state.beam_x_mm);
    const double beam_y =
        state.has_beam ? state.beam_y_mm
                       : (img_meta.beam_y_mm > 0.0 ? img_meta.beam_y_mm
                                                   : state.beam_y_mm);

    // XDS INTEGRATE-style preamble (honest ProcessingLab field mapping).
    std::cout << "\n ***** INTEGRATE ***** (ProcessingLab PROCESS)\n\n";
    std::cout << " NAME_TEMPLATE_OF_DATA_FRAMES=" << image_example.string()
              << "\n";
    std::cout << " DATA_RANGE= " << std::setw(7) << first << " " << std::setw(7)
              << last << "\n";
    std::cout << " PROFILE_FITTING= TRUE\n";
    std::cout << " SPACE_GROUP_NUMBER= " << std::setw(4)
              << state.symmetry_number << "\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << " UNIT_CELL_CONSTANTS= " << std::setw(8) << state.cell.a << " "
              << std::setw(8) << state.cell.b << " " << std::setw(8)
              << state.cell.c << " " << std::setw(7) << state.cell.alpha_deg
              << " " << std::setw(7) << state.cell.beta_deg << " " << std::setw(7)
              << state.cell.gamma_deg << "\n";
    std::cout << std::setprecision(6);
    std::cout << " OSCILLATION_RANGE= " << std::setw(10) << osc_range_deg
              << " DEGREES\n";
    std::cout << std::setprecision(3);
    std::cout << " STARTING_ANGLE= " << std::setw(8) << start_angle_deg
              << " STARTING_FRAME= " << std::setw(7) << first << "\n";
    std::cout << std::setprecision(5);
    std::cout << " X-RAY_WAVELENGTH= " << std::setw(9) << wavelength
              << " ANGSTROM\n";
    std::cout << std::setprecision(3);
    std::cout << " DETECTOR_DISTANCE= " << std::setw(9) << distance << "\n";
    const double orgx = (pixel_x > 0.0) ? (beam_x / pixel_x) : 0.0;
    const double orgy = (pixel_y > 0.0) ? (beam_y / pixel_y) : 0.0;
    std::cout << " ORGX= " << std::setw(9) << orgx << "  ORGY= " << std::setw(9)
              << orgy << "  (beam / pixel)\n";
    std::cout << std::setprecision(5);
    std::cout << " QX= " << std::setw(8) << pixel_x << " QY= " << std::setw(8)
              << pixel_y << " (mm)\n";
    std::cout << std::setprecision(3);
    std::cout << " BEAM_DIVERGENCE_E.S.D.= ";
    if (state.has_divergence) {
        std::cout << std::setw(8)
                  << (0.5 * std::max(state.divh_deg, state.divv_deg));
        std::cout << "  (from DIVERGENCE " << std::setw(6) << state.divh_deg
                  << " " << std::setw(6) << state.divv_deg << ")\n";
    } else {
        std::cout << std::setw(8) << 0.0 << "  (DIVERGENCE not set)\n";
    }
    std::cout << " REFLECTING_RANGE_E.S.D.= " << std::setw(8) << state.mosaic_deg
              << "  (MOSAICITY)\n";
    std::cout << " RESOLUTION RANGE (ANGSTROM) " << std::setw(9) << state.dmax_A
              << " " << std::setw(9) << state.dmin_A << "\n";
    std::cout << " NMASKS= " << state.nmasks_x << " " << state.nmasks_y << "\n";
    std::cout << " YSCALE= " << std::setw(8) << state.yscale
              << "  TILT= " << std::setw(8) << state.tilt_mrad
              << "  TWIST= " << std::setw(8) << state.twist_mrad
              << "  AXIS= " << std::setw(8) << 1000.0 * state.spindle_ay << " "
              << std::setw(8) << 1000.0 * state.spindle_az << " mrad"
              << "  WIDEN_EWALD= " << (state.widen_ewald_with_mosaic ? "ON" : "OFF")
              << "\n";
    // Detector omega from the image (NeXus axis vs fast/slow); CCOM is the
    // MMTOPX rotation that inverts the FINDSPOTS/SpotToRlp frame.
    std::cout << " OMEGA= " << std::setw(8) << img_meta.rotation_axis_omega_deg
              << "  INVERTX= " << (state.spt_invertx ? "ON " : "OFF")
              << "  CCOM= " << std::setw(8)
              << ccom_from_spt_omega(
                     img_meta.rotation_axis_omega_deg, state.spt_invertx
                 )
              << "\n";
    std::cout << std::flush;
}

void print_process_batch_banner(
    int batch_first,
    int batch_last,
    bool print_symbols,
    int processors
) {
    std::cout << "\n ******************************************************************************\n";
    std::cout << "                     PROCESSING OF IMAGES " << std::setw(7)
              << batch_first << " ... " << std::setw(7) << batch_last << "\n";
    std::cout << " ******************************************************************************\n\n";
    std::cout << " USING " << std::setw(3) << processors << " PROCESSORS\n\n";
    if (print_symbols) {
        // Column meanings follow XDS INTEGRATE; MEANIS is ProcessingLab-only.
        std::cout << " *** DEFINITION OF SYMBOLS ***\n";
        std::cout << " IER     = ERROR CODE AFTER ACCESSING DATA IMAGE\n";
        std::cout << "              0: NO ERROR\n";
        std::cout << "             -1: CANNOT OPEN OR READ IMAGE FILE\n";
        std::cout << "             -3: WRONG DATA FORMAT / UNSUPPORTED IMAGE\n";
        std::cout << " SCALE   = SCALING FACTOR FOR THIS DATA IMAGE\n";
        std::cout << "            (1.0 until SCALE / postrefinement)\n";
        std::cout << " NBKG    = SUM OF BACKGROUND PIXELS USED PER REFLECTION\n";
        std::cout << " NOVL    = NUMBER OF OVERLAPPED REFLECTIONS ON DATA IMAGE\n";
        std::cout << "            (XDS: overloaded; here: spatial overlap)\n";
        std::cout << " NEWALD  = NUMBER OF PREDICTED REFLECTIONS (on detector)\n";
        std::cout << " NSTRONG = NUMBER OF PROFILE-FITTED / STRONG REFLECTIONS\n";
        std::cout << " NREJ    = NUMBER OF OMITTED REFLECTIONS\n";
        std::cout << " SIGMAB  = BEAM_DIVERGENCE_E.S.D.=SIGMAB (input; deg)\n";
        std::cout << " SIGMAR  = REFLECTING_RANGE_E.S.D.=SIGMAR (MOSAICITY)\n";
        std::cout << " MEANIS  = MEAN I/SIGMA OF ACCEPTED REFLECTIONS ON IMAGE\n";
        std::cout << "            (ProcessingLab extension; not an XDS column)\n\n";
    }
    std::cout << " IMAGE IER  SCALE     NBKG NOVL NEWALD NSTRONG  NREJ  SIGMAB  SIGMAR  MEANIS\n";
    std::cout << std::flush;
}

void print_process_image_row(int frame, const ProcessImageStats& s) {
    std::cout << std::setw(6) << frame << " " << std::setw(3) << s.ier << " "
              << std::fixed << std::setprecision(3) << std::setw(6) << s.scale
              << " " << std::setw(7) << s.nbkg << " " << std::setw(4) << s.novl
              << " " << std::setw(6) << s.newald << " " << std::setw(7)
              << s.nstrong << " " << std::setw(5) << s.nrej << " "
              << std::setprecision(4) << std::setw(7) << s.sigmab << " "
              << std::setw(7) << s.sigmar << " " << std::setprecision(1)
              << std::setw(7) << s.mean_isigi << "\n"
              << std::flush;
}

void print_process_batch_footer(
    std::size_t n_integrated_batch,
    const ControlState& state
) {
    std::cout << "\n  " << n_integrated_batch
              << " REFLECTION INTENSITIES INTEGRATED\n";
    std::cout << " SPACE GROUP NUMBER " << std::setw(6) << state.symmetry_number
              << "\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << " UNIT CELL PARAMETERS " << std::setw(8) << state.cell.a << " "
              << std::setw(8) << state.cell.b << " " << std::setw(8)
              << state.cell.c << " " << std::setw(7) << state.cell.alpha_deg
              << " " << std::setw(7) << state.cell.beta_deg << " " << std::setw(7)
              << state.cell.gamma_deg << "\n";
    std::cout << " CRYSTAL MOSAICITY (DEGREES) " << std::setw(8)
              << state.mosaic_deg << "\n";
    std::cout << " CRYSTAL TO DETECTOR DISTANCE (mm) " << std::setw(10)
              << state.distance_mm << "\n";
    std::cout << " BEAM X (mm) " << std::setw(10)
              << state.beam_x_mm << "\n";
    std::cout << " BEAM Y (mm) " << std::setw(10)
              << state.beam_y_mm << "\n";
    std::cout << " TWIST (mrad) " << std::setw(10)
              << state.twist_mrad << "\n";
    std::cout << " TILT (mrad) " << std::setw(10)
              << state.tilt_mrad << "\n";
    std::cout << " AXIS (mrad) " << std::setw(10) << 1000.0 * state.spindle_ay
              << " " << std::setw(10) << 1000.0 * state.spindle_az << "\n";
    std::cout << std::flush;
}

/// Cumulative data-quality table for frames ``first``–``last`` so far.
///
/// Rocking-mode slices are summed first. Reflections centred outside
/// ``phi_lo``–``phi_hi`` with under half their rocking curve recorded are
/// left out, as at the end of PROCESS: before the scan they were never
/// recorded; beyond ``phi_hi`` their slices are still to come.
void print_batch_data_quality(
    const diffraction::ProcessResult& acc,
    const crystal::CrystalMetadata& crystal,
    const ControlState& state,
    int first,
    int last,
    double phi_lo,
    double phi_hi
) {
    if (acc.mosflm_reflections.empty() || crystal.spacegroup == nullptr) {
        return;
    }
    auto rows = state.rocking_model
                    ? diffraction::sum_partial_slices(acc.mosflm_reflections)
                    : acc.mosflm_reflections;
    std::erase_if(rows, [&](const auto& r) {
        return (r.rot < phi_lo || r.rot > phi_hi) && r.fractioncalc < 0.5f;
    });
    std::cout << "\n DATA QUALITY AFTER FRAMES " << first << "-" << last
              << " (CUMULATIVE)\n";
    const auto quality = diffraction::compute_data_quality(
        crystal, rows, state.dmax_A, state.dmin_A
    );
    diffraction::write_data_quality_table(std::cout, quality);
}

void print_process_run_summary(
    const diffraction::ProcessResult& acc,
    int first,
    int last,
    std::size_t n_frames,
    const crystal::CrystalMetadata& crystal,
    double dmax_A,
    double dmin_A
) {
    std::cout << "\n ******************************************************************************\n";
    std::cout << "  PROCESS SUMMARY  FRAMES " << first << " ... " << last << "  ("
              << n_frames << " image(s))\n";
    std::cout << " ******************************************************************************\n";
    std::cout << "  " << std::setw(8) << acc.mtz_reflections.size()
              << " REFLECTIONS INTEGRATED\n";
    std::cout << "  " << std::setw(8) << acc.predictions.size()
              << " PREDICTIONS (all frames, concatenated)\n";
    std::cout << "  " << std::setw(8) << acc.n_profile_ok
              << " PROFILE-FITTED (strong)\n";
    std::cout << "  " << std::setw(8) << acc.n_overlapped << " OVERLAPPED\n";
    std::cout << "  " << std::setw(8) << acc.n_omitted << " OMITTED\n";
    std::cout << "           of which:\n";
    std::cout << "  " << std::setw(8) << acc.n_omit_not_ok << "   !ok / failed box\n";
    std::cout << "  " << std::setw(8) << acc.n_omit_few_bg << "   too few background\n";
    std::cout << "  " << std::setw(8) << acc.n_omit_minfrac << "   MINFRAC\n";
    std::cout << "  " << std::setw(8) << acc.n_omit_overlap_sum
              << "   overlap (all slices)\n";
    std::cout << "  " << std::setw(8) << acc.n_omit_sweep_edge
              << "   sweep-edge partial\n";
    std::cout << "  " << std::setw(8) << acc.n_overlap_flagged
              << " OVERLAP-FLAGGED slices (kept for mosaicity, stripped at sum)\n";
    if (!acc.mosflm_reflections.empty()) {
        double sum = 0.0;
        std::size_t n = 0;
        for (const auto& row : acc.mosflm_reflections) {
            if (row.flag == 0 && row.sigma > 0.0f &&
                std::isfinite(row.intensity) && std::isfinite(row.sigma)) {
                sum += static_cast<double>(row.intensity / row.sigma);
                ++n;
            }
        }
        if (n > 0) {
            std::cout << std::fixed << std::setprecision(2);
            std::cout << "  MEAN I/SIGMA (accepted) = "
                      << (sum / static_cast<double>(n)) << "  (N=" << n
                      << ")\n";
        }
    }
    std::cout << "\n" << std::flush;

    if (!acc.mosflm_reflections.empty() && crystal.spacegroup != nullptr) {
        const auto quality = diffraction::compute_data_quality(
            crystal, acc.mosflm_reflections, dmax_A, dmin_A
        );
        diffraction::write_data_quality_table(std::cout, quality);

        // Store the per-image components against full-sweep reflection means
        // so reports can plot raw PROCESS R-meas without reparsing Aimless.
        const auto image_rmeas = diffraction::compute_image_rmeas(
            crystal, acc.mosflm_reflections, dmax_A, dmin_A
        );
        const auto old_flags = std::cout.flags();
        const auto old_precision = std::cout.precision();
        std::cout << "\nIMAGE_RMEAS columns=image,n_accepted,n_compared,rmeas_pct\n";
        std::cout << "# Unscaled PROCESS data; weighted full-run HKL means; "
                     "n>=2; denominator=sum(abs(I)); filters match RESOLUTION_BINS.\n";
        std::cout << std::fixed << std::setprecision(1);
        for (const auto& row : image_rmeas) {
            std::cout << row.image << ',' << row.n_accepted << ','
                      << row.n_compared << ',' << row.rmeas_pct << '\n';
        }
        std::cout << "IMAGE_RMEAS_END\n";
        std::cout.flags(old_flags);
        std::cout.precision(old_precision);
    }
}

void run_process_profile_3d(
    ControlSession& session,
    diffraction::ProcessResult& acc,
    crystal::CrystalMetadata& crystal,
    std::size_t& n_frames,
    const std::optional<std::filesystem::path>& image_override,
    const image::DiffractionImage& image0,
    const std::filesystem::path& path0,
    int first,
    int last,
    double osc_log,
    double sigmab,
    double sigmar
) {
    const ControlState& state = session.state();
    int nadd = diffraction::odd_nadd(state.nadd <= 1 ? 5 : state.nadd);
    std::cout << "  PROFILE 3D: shoebox depth NADD=" << nadd << "\n";

    diffraction::FrameCache cache(
        static_cast<std::size_t>(last - first + nadd + 4)
    );
    cache.put(path0, first, image0);

    struct Seed {
        diffraction::ShoeboxRequest req;
        double dist{1e99};
    };
    std::map<std::tuple<int, int, int>, Seed> seeds;
    diffraction::ReflectionPredictor predictor;

    // PROFILE 3D integrates frames serially.
    print_process_batch_banner(first, last, true, 1);
    std::size_t batch_integrated = 0;
    auto tmpl = session.make_process_request(image0, first);
    crystal = tmpl.crystal;

    for (int frame = first; frame <= last; ++frame) {
        const auto img_path = session.resolve_image_path(image_override, frame);
        std::shared_ptr<const image::DiffractionImage> held;
        const image::DiffractionImage* image = nullptr;
        if (frame == first) {
            image = &image0;
        } else {
            held = cache.get(img_path, frame);
            image = held.get();
        }
        if (image == nullptr) {
            throw std::runtime_error(
                "PROFILE 3D: failed to load frame " + std::to_string(frame)
            );
        }
        auto req = session.make_process_request(*image, frame);
        diffraction::PredictionRequest preq{
            req.crystal,
            req.orientation,
            req.detector,
            req.scan,
            req.prediction
        };
        const auto pr = predictor.predict(preq);
        const double mid =
            0.5 * (req.scan.phi_start_deg + req.scan.phi_end_deg);
        // The batch header's phi range. ``append_process_result`` does this
        // for the 2D path; this runner bypasses it, and without a range
        // every header reads 0.000 -> 0.000, so aimless cannot place a
        // batch in rotation: it reports "insufficient information for
        // smooth scaling" and leaves every scale at 1.0. The 3D arm was
        // therefore merged unscaled while the 2D arm was scaled.
        acc.batch_scans.push_back(
            {frame, req.scan.phi_start_deg, req.scan.phi_end_deg}
        );
        ProcessImageStats stats;
        stats.sigmab = sigmab;
        stats.sigmar = sigmar;
        stats.newald = pr.reflections.size();
        print_process_image_row(frame, stats);
        batch_integrated += pr.reflections.size();

        // Box size per reflection. The scalar is the beam-centre mean and
        // tops out near 4 even when measured; the regional map carries the
        // 5..9 px spread that the 2D path integrates with, and spot width
        // grows with 2theta, so without the map the outer shells are
        // truncated (section 19.2). extract_shoebox takes a scalar, so the
        // lookup happens here, per seed.
        const int peak_half = req.measurement.peak_half_px >= 1
                                  ? req.measurement.peak_half_px
                                  : 5;
        const auto& hbmap = req.measurement.half_box_map;
        const int bg_rim = req.measurement.bg_rim_px;
        for (const auto& p : pr.reflections) {
            const double dist = std::isfinite(p.phi_calc_deg)
                                    ? std::fabs(mid - p.phi_calc_deg)
                                    : 0.0;
            const auto key = std::make_tuple(p.h, p.k, p.l);
            auto it = seeds.find(key);
            if (it != seeds.end() && dist >= it->second.dist) {
                continue;
            }
            Seed s;
            s.req.h = p.h;
            s.req.k = p.k;
            s.req.l = p.l;
            s.req.x_mm = p.x_mm;
            s.req.y_mm = p.y_mm;
            s.req.phi_calc_deg = p.phi_calc_deg;
            s.req.peak_frame = frame;
            s.req.nphi = nadd;
            if (hbmap) {
                int pcol = 0;
                int prow = 0;
                diffraction::shoebox_peak_pixel(
                    req.detector, req.integration, p.x_mm, p.y_mm, pcol, prow
                );
                s.req.peak_half_px = std::max(
                    1,
                    hbmap->at(
                        static_cast<double>(pcol), static_cast<double>(prow)
                    )
                );
            } else {
                s.req.peak_half_px = peak_half;
            }
            s.req.bg_rim_px = std::max(bg_rim, 8);
            s.req.centroid_max_shift_px = 12.0;
            s.dist = dist;
            seeds[key] = s;
        }
        ++n_frames;
    }
    print_process_batch_footer(batch_integrated, state);

    auto path_of = [&](int fr) {
        return session.resolve_image_path(image_override, fr);
    };
    const double osc = osc_log > 0.0 ? osc_log : 0.15;
    const double max_ewald_dist =
        0.5 * osc + 2.0 * std::max(0.05, state.mosaic_deg);
    std::vector<diffraction::Shoebox> boxes;
    boxes.reserve(seeds.size());
    for (const auto& kv : seeds) {
        if (kv.second.dist > max_ewald_dist) {
            continue;
        }
        auto box = diffraction::extract_shoebox(
            cache,
            path_of,
            kv.second.req,
            tmpl.detector,
            tmpl.integration,
            first,
            last
        );
        if (box.ok) {
            boxes.push_back(std::move(box));
        }
    }

    diffraction::Profile3dSettings s3;
    s3.box = tmpl.measurement;
    s3.nadd = nadd;
    s3.n_bins_x = state.nmasks_x;
    s3.n_bins_y = state.nmasks_y;
    s3.mosaic_spread_deg = state.mosaic_deg;
    s3.osc_deg = osc_log > 0.0 ? osc_log : 0.15;
    s3.learn_min_isigi = 8.0;
    s3.min_learners = 1000;
    s3.fallback_sigma_xy_px = 1.4;
    s3.fallback_sigma_phi_frames = 0.7;
    // Profile3dSettings defaults this true; the 3D path has overridden it
    // since 250f56d with no recorded reason. Measured both ways (19.9):
    // Rfree 0.2422 either way, identical to four decimals in all four free
    // sets, because a linear background slope across five adjacent frames
    // of a smooth background is very nearly zero -- mean I moves 7.7988 ->
    // 7.7990. Left as shipped: a null result does not justify changing
    // behaviour. It is NOT the non-planar background 19.2 describes, which
    // is curvature this plane cannot follow whichever way this flag is set.
    s3.use_phi_bg = false;

    const auto obs = diffraction::Profile3dFitter{}.fit(
        boxes, tmpl.detector, tmpl.integration, s3
    );
    acc.predictions.reserve(obs.size());
    acc.mosflm_reflections.reserve(obs.size());
    acc.mtz_reflections.reserve(obs.size());
    std::size_t n_ok = 0;
    for (const auto& o : obs) {
        diffraction::PredictedReflection pred;
        pred.h = o.h;
        pred.k = o.k;
        pred.l = o.l;
        pred.x_mm = o.x_mm;
        pred.y_mm = o.y_mm;
        pred.phi_calc_deg = o.phi_calc_deg;
        pred.fraction = o.fractioncalc;
        acc.predictions.push_back(pred);
        if (!o.ok) {
            ++acc.n_omitted;
            continue;
        }
        if (state.min_fractioncalc > 0.0 &&
            o.fractioncalc < state.min_fractioncalc) {
            ++acc.n_omitted;
            continue;
        }
        auto row = diffraction::profile3d_to_mosflm(
            o,
            tmpl.detector,
            tmpl.orientation,
            crystal,
            tmpl.integration,
            state.air_absorption_mm_inv,
            s3.osc_deg
        );
        acc.mosflm_reflections.push_back(row);
        acc.mtz_reflections.push_back(
            {row.h, row.k, row.l, row.intensity, row.sigma}
        );
        if (o.profile_ok) {
            ++acc.n_profile_ok;
        }
        ++n_ok;
    }
    std::cout << "  PROFILE 3D: fitted " << n_ok << " / " << obs.size()
              << " unique HKL (shoeboxes=" << boxes.size() << ")\n";
    {
        // Box sizes in play and whether the profile column is actually live.
        // Profiles are learned per peak_half (the regional map gives several),
        // so a starved group silently falls back to summation.
        std::map<int, int> by_half;
        for (const auto& b : boxes) {
            if (b.ok) {
                ++by_half[b.peak_half];
            }
        }
        std::size_t n_prof = 0;
        for (const auto& o : obs) {
            if (o.profile_ok) {
                ++n_prof;
            }
        }
        std::cout << "  PROFILE 3D: peak_half";
        for (const auto& kv : by_half) {
            std::cout << ' ' << kv.first << ':' << kv.second;
        }
        std::cout << "; profile fitted " << n_prof << " / " << obs.size()
                  << " (min_learners " << s3.min_learners << ")\n";
        // Which tier supplied each shape. "profile fitted" above counts only
        // the reflections that avoided summation fallback; it says nothing
        // about whether the shape was the tile's own or the whole detector's.
        // At min_learners = 1000 most tiles are starved and fall back, which
        // is why 19.4b's reading of that line was too generous (19.8).
        std::array<std::size_t, 3> by_slot{};
        for (const auto& o : obs) {
            if (o.profile_ok && o.profile_slot >= 0 && o.profile_slot < 3) {
                ++by_slot[static_cast<std::size_t>(o.profile_slot)];
            }
        }
        std::cout << "  PROFILE 3D: shape from tile " << by_slot[0]
                  << ", global " << by_slot[2] << '\n';
    }
    // Per-reflection fit residuals, for localising where the 3D fit is
    // worse than the 2D path's (19.10). The 2D path writes profile_fit.csv
    // from acc.profile_observations, which this runner does not populate;
    // this is the 3D counterpart, with gof on the same MOSFLM PKRATIO
    // definition so the two are directly comparable. Diagnostic only.
    {
        const auto path = output_path(state, "profile3d_fit.csv");
        std::ofstream ofs(path);
        if (ofs) {
            ofs << "h,k,l,x_mm,y_mm,two_theta_deg,d_A,phi_deg,phi_phase,"
                   "peak_frame,peak_half,slot,I,SIGI,IPR,SIGIPR,"
                   "profile_ok,gof,pkratio,bg_mean,npix_peak,npix_bg\n";
            ofs << std::setprecision(6);
            const double osc = s3.osc_deg > 0.0 ? s3.osc_deg : 0.15;
            std::size_t n_rows = 0;
            for (const auto& o : obs) {
                if (!o.ok) {
                    continue;
                }
                const double tth =
                    tmpl.detector.two_theta_deg(o.x_mm, o.y_mm);
                // d from Bragg; tth == 0 only at the beam centre, where no
                // reflection is predicted, but guard it anyway.
                const double sin_half =
                    std::sin(0.5 * tth * std::numbers::pi / 180.0);
                const double d_A =
                    sin_half > 1e-12
                        ? state.wavelength_A / (2.0 * sin_half)
                        : 0.0;
                // Where the maximum sits inside its frame: 0 at the leading
                // edge, 0.5 mid-frame. A reflection peaking on a frame
                // boundary is sampled differently from one peaking at a
                // centre, which is the rocking-curve axis of 19.10.
                const double frames = o.phi_calc_deg / osc;
                const double phase = frames - std::floor(frames);
                ofs << o.h << ',' << o.k << ',' << o.l << ',' << o.x_mm << ','
                    << o.y_mm << ',' << tth << ',' << d_A << ','
                    << o.phi_calc_deg << ',' << phase << ',' << o.peak_frame
                    << ',' << o.nphi << ',' << o.profile_slot << ','
                    << o.summation_intensity << ',' << o.summation_sigma
                    << ',' << o.profile_intensity << ',' << o.profile_sigma
                    << ',' << (o.profile_ok ? 1 : 0) << ',' << o.profile_gof
                    << ',' << o.pkratio << ',' << o.bg_mean << ','
                    << o.npix_peak << ',' << o.npix_bg << '\n';
                ++n_rows;
            }
            std::cout << "  PROFILE 3D fit ledger: " << n_rows
                      << " rows \u2192 \"" << path.string() << "\"\n";
        }
    }
}

/// REEK margin used by PROCESS prediction and the corner-resolution limit.
constexpr double kProcessDetectorMarginPx = 24.0;

void process_panel_beam(
    const ControlState& state,
    const image::ImageMetadata& meta,
    const DetectorGeometry& det,
    double& beam_x_mm,
    double& beam_y_mm
) {
    if (state.has_beam) {
        beam_x_mm = state.beam_x_mm;
        beam_y_mm = state.beam_y_mm;
        return;
    }
    if (meta.beam_x_mm > 0.0 || meta.beam_y_mm > 0.0) {
        beam_x_mm = meta.beam_x_mm;
        beam_y_mm = meta.beam_y_mm;
        return;
    }
    const double px = det.pixel_size_x_mm > 0.0 ? det.pixel_size_x_mm : 0.1;
    const double py = det.pixel_size_y_mm > 0.0 ? det.pixel_size_y_mm : 0.1;
    beam_x_mm = 0.5 * static_cast<double>(det.nfast) * px;
    beam_y_mm = 0.5 * static_cast<double>(det.nslow) * py;
}

DetectorGeometry process_limit_detector(
    const ControlState& state,
    const image::ImageMetadata& meta
) {
    DetectorGeometry det = meta.to_detector_geometry();
    if (state.has_distance) {
        det.distance_mm = state.distance_mm;
    } else if (det.distance_mm <= 0.0) {
        det.distance_mm = state.distance_mm;
    }
    if (state.has_wavelength) {
        det.wavelength_A = state.wavelength_A;
    } else if (det.wavelength_A <= 0.0) {
        det.wavelength_A = state.wavelength_A;
    }
    if (state.has_pixel) {
        det.pixel_size_x_mm = state.pixel_x_mm;
        det.pixel_size_y_mm = state.pixel_y_mm;
    }
    return det;
}

/// Peak half-width (px) before the spots are measured: half SEPARATION, at most 5.
int sizing_fallback_half_px(const ControlState& state, const image::ImageMetadata& meta) {
    const double px = std::max(state.has_pixel ? state.pixel_x_mm : meta.pixel_size_x_mm, 1e-6);
    const double half_sep_px = 0.5 * std::min(state.separation_x_mm, state.separation_y_mm) / px;
    return std::min(5, std::max(1, static_cast<int>(std::floor(half_sep_px + 1e-9))));
}

/// Explicit DMIN/RESOLUTION, otherwise the farthest inset detector corner.
double resolved_dmin_A(
    const ControlState& state,
    const image::ImageMetadata& meta
) {
    if (state.dmin_explicit && state.dmin_A > 0.0) {
        return state.dmin_A;
    }
    const DetectorGeometry det = process_limit_detector(state, meta);
    double beam_x = 0.0;
    double beam_y = 0.0;
    process_panel_beam(state, meta, det, beam_x, beam_y);
    const double dmin = detector_corner_dmin_A(
        det, beam_x, beam_y, kProcessDetectorMarginPx
    );
    return dmin > 0.0 ? dmin : 1.45;
}

}  // namespace

std::filesystem::path ControlSession::resolve_image_path(
    const std::optional<std::filesystem::path>& image_override,
    int frame
) const {
    const int use_frame = (frame > 0) ? frame : state_.process_first;
    // TEMPLATE must win over --image / IMAGE for multi-frame CBF/SMV: those
    // formats ignore the frame argument to read_diffraction_image, so reusing
    // a single --image path clones frame-1 pixels, φ, XDET and I onto every
    // batch (I/σ collapses to noise about the same empty boxes).
    if (!state_.image_template.empty()) {
        const std::string name =
            expand_template(state_.image_template, use_frame);
        return state_.directory / name;
    }
    if (image_override && !image_override->empty()) {
        return *image_override;
    }
    if (!state_.image_path.empty()) {
        if (state_.image_path.is_absolute()) {
            return state_.image_path;
        }
        return state_.directory / state_.image_path;
    }
    (void)use_frame;
    throw std::runtime_error(
        "CONTROL: no IMAGE/TEMPLATE and no image override for PROCESS"
    );
}

double ControlSession::integration_dmax_A() const {
    if (state_.dmax_explicit || !(halo_dmax_A_ > 0.0)) {
        return state_.dmax_A;
    }
    return state_.dmax_A > 0.0 ? std::min(state_.dmax_A, halo_dmax_A_) : halo_dmax_A_;
}

std::optional<DefpixSummary> ControlSession::run_defpix_stage(
    const std::optional<std::filesystem::path>& image_override,
    const image::DiffractionImage& image0,
    int first,
    int last,
    double osc_deg
) {
    defpix_mask_.reset();
    defpix_width_ = 0;
    ++defpix_generation_;
    halo_dmax_A_ = 0.0;
    if (!state_.defpix.enabled) {
        return std::nullopt;
    }
    // Over a few degrees a low-resolution spot stays bright, or saturated,
    // in every sampled frame: only look for defective / hot pixels when the
    // frames span more than a spot's rocking curve.
    constexpr double kDefectMinSpanDeg = 5.0;
    auto settings = state_.defpix;
    const double span_deg = (last - first + 1) * osc_deg;
    const bool defects_skipped = settings.find_defects && osc_deg > 0.0 && span_deg < kDefectMinSpanDeg;
    if (defects_skipped) {
        settings.find_defects = false;
    }
    const DetectorGeometry det = process_limit_detector(state_, image0.metadata);
    double beam_x = 0.0;
    double beam_y = 0.0;
    process_panel_beam(state_, image0.metadata, det, beam_x, beam_y);
    const auto frames = diffraction::defpix_frames(first, last, settings.frames);
    const auto read = [&](int f) {
        return f == first ? image0 : image::read_diffraction_image(resolve_image_path(image_override, f), f);
    };
    const auto res = diffraction::run_defpix(read, frames, det, beam_x, beam_y, settings);

    using diffraction::PixelStatus;
    DefpixSummary s;
    s.frames = res.frames_used;
    s.trusted = res.count(PixelStatus::Trusted);
    s.detector_masked = res.count(PixelStatus::DetectorMasked);
    s.untrusted_region = res.count(PixelStatus::UntrustedRegion);
    s.excluded_resolution = res.count(PixelStatus::ExcludedResolution);
    s.shaded = res.count(PixelStatus::Shaded);
    s.defective = res.count(PixelStatus::Defective);
    s.hot = res.count(PixelStatus::Hot);
    s.halo = res.count(PixelStatus::Halo);
    s.halo_radius_px = res.halo.found ? res.halo.radius_px : 0.0;
    if (res.halo.found && !state_.dmax_explicit) {
        halo_dmax_A_ = res.halo_dmax_A;
        s.halo_dmax_A = res.halo_dmax_A;
    }
    s.shadow_block_px = res.shadow_block_px;
    s.defects_skipped = defects_skipped;
    if (res.n_rejected() > 0) {
        defpix_mask_ = std::make_shared<const std::vector<std::uint8_t>>(res.trusted_mask());
        defpix_width_ = res.width;
        ++defpix_generation_;
    }

    // Numbers as given (2400, 3.93), whatever the log stream's format.
    const auto g = [](double v) {
        std::ostringstream o;
        o << std::setprecision(10) << v;
        return o.str();
    };
    std::cout << "\n ***** DEFPIX *****  pixels ignored in integration\n"
              << "  Background from " << s.frames.size() << " frame(s):";
    for (const int f : s.frames) {
        std::cout << ' ' << f;
    }
    std::cout << '\n';
    for (const auto& u : settings.untrusted) {
        std::cout << "  UNTRUSTED " << u.shape_name();
        for (const double v : u.values) {
            std::cout << ' ' << g(v);
        }
        std::cout << '\n';
    }
    for (const auto& r : settings.excluded_resolution) {
        std::cout << "  EXCLUDE RESOLUTION " << g(r.d1_A) << ' ' << g(r.d2_A) << '\n';
    }
    if (s.shadow_block_px > 0) {
        std::cout << "  VALUE_RANGE " << g(settings.value_range_low) << ' ' << g(settings.value_range_high)
                  << " (" << s.shadow_block_px << "x" << s.shadow_block_px << " px blocks vs. their resolution ring)\n";
    } else if (s.frames.size() < 3) {
        std::cout << "  Shaded / defective / hot pixels not looked for (needs 3 or more frames)\n";
    }
    if (res.halo.found) {
        std::cout << std::fixed << std::setprecision(0) << "  Beam halo: " << res.halo.n_pixels
                  << " pixels above " << g(settings.halo_factor) << "x their ring's background (>= "
                  << g(settings.halo_significance) << " sigma, " << res.halo.bin_px
                  << " px bins); ignored";
        if (res.halo.radius_px > 0.0) {
            std::cout << "; at the beam median " << res.halo.median_radius_px << " px, out to "
                      << res.halo.radius_px << " px";
        } else {
            std::cout << "; all beside the shaded region, none at the beam";
        }
        std::cout << '\n';
        if (s.halo_dmax_A > 0.0) {
            std::cout << "  Low-resolution limit for integration: " << std::fixed << std::setprecision(2) << s.halo_dmax_A
                      << " Å (halo + " << g(settings.halo_margin_px) << " px; indexing DMAX unchanged)\n";
        } else {
            std::cout << "  Low-resolution limit for integration stays " << g(state_.dmax_A)
                      << " Å (set by DMAX / RESOLUTION)\n";
        }
    } else if (settings.find_halo && s.shadow_block_px > 0) {
        std::cout << "  Beam halo: none (no region at the beam above " << g(settings.halo_factor)
                  << "x its ring's background and >= " << g(settings.halo_significance) << " sigma)\n";
    }
    if (defects_skipped) {
        std::cout << "  Defective / hot pixels not looked for: the frames span " << g(span_deg) << "°, under "
                  << g(kDefectMinSpanDeg) << "° (a spot could stay bright throughout); only pixels overloaded in "
                  << "every sampled frame (gaps, dead pixels) are counted as defective\n";
    }
    const auto row = [](const char* what, std::size_t n) {
        std::cout << "    " << std::left << std::setw(28) << what << std::right << std::setw(10) << n << '\n';
    };
    std::cout << "  Pixels\n";
    row("masked by the detector", s.detector_masked);
    row("in untrusted regions", s.untrusted_region);
    row("in excluded resolution", s.excluded_resolution);
    row("shaded", s.shaded);
    row("defective (overloaded)", s.defective);
    row("hot", s.hot);
    row("in the beam halo", s.halo);
    row("trusted", s.trusted);
    {
        const double px = det.pixel_size_x_mm > 0.0 ? det.pixel_size_x_mm : 0.075;
        const double py = det.pixel_size_y_mm > 0.0 ? det.pixel_size_y_mm : px;
        const double bc = px > 0.0 ? beam_x / px : 0.0;
        const double br = py > 0.0 ? beam_y / py : 0.0;
        constexpr int kBand = 20;
        constexpr int kNband = 80;
        std::array<int, kNband> tot{};
        std::array<int, kNband> n_sh{};
        std::array<int, kNband> n_ha{};
        for (int r = 0; r < res.height; ++r) {
            for (int c = 0; c < res.width; ++c) {
                const double rad = std::hypot(
                    static_cast<double>(c) - bc,
                    (static_cast<double>(r) - br) * py / px
                );
                const int b = std::min(kNband - 1, static_cast<int>(rad / kBand));
                ++tot[static_cast<std::size_t>(b)];
                const auto st = static_cast<PixelStatus>(
                    res.status[static_cast<std::size_t>(r) * static_cast<std::size_t>(res.width) +
                               static_cast<std::size_t>(c)]
                );
                if (st == PixelStatus::Shaded) {
                    ++n_sh[static_cast<std::size_t>(b)];
                }
                if (st == PixelStatus::Halo) {
                    ++n_ha[static_cast<std::size_t>(b)];
                }
            }
        }
        std::cout << "  Mask by radius (20 px bands; Shaded% Halo% of pixels in band):\n";
        for (int b = 0; b < kNband; ++b) {
            const int t = tot[static_cast<std::size_t>(b)];
            if (t == 0) {
                continue;
            }
            const double sh = 100.0 * n_sh[static_cast<std::size_t>(b)] / t;
            const double ha = 100.0 * n_ha[static_cast<std::size_t>(b)] / t;
            if (sh + ha < 2.0 && b % 5 != 0) {
                continue;
            }
            std::cout << std::fixed << std::setprecision(0) << "    r "
                      << b * kBand << "–" << (b + 1) * kBand << " px  shaded "
                      << std::setprecision(1) << sh << "%  halo " << ha << "%\n";
        }
    }
    int listed = 0;
    for (std::size_t i = 0; i < res.status.size() && listed < 10; ++i) {
        const auto st = static_cast<PixelStatus>(res.status[i]);
        if (st == PixelStatus::Defective || st == PixelStatus::Hot) {
            std::cout << (listed == 0 ? "  Defective / hot pixels (XDS x, y):" : "") << " ("
                      << i % static_cast<std::size_t>(res.width) + 1 << ", "
                      << i / static_cast<std::size_t>(res.width) + 1 << ")";
            ++listed;
        }
    }
    if (listed > 0) {
        std::cout << (s.defective + s.hot > 10 ? " …" : "") << '\n';
    }
    if (!state_.defpix_file.empty()) {
        const auto path = output_path(state_, state_.defpix_file);
        try {
            diffraction::write_defpix_cbf(path, res);
            s.image = path;
            std::cout << "  Control image: " << path.string() << '\n';
        } catch (const std::exception& ex) {
            std::cerr << " *** WARNING **   DEFPIX: " << ex.what() << '\n';
        }
    }
    return s;
}

diffraction::ProcessRequest ControlSession::make_process_request(
    const image::DiffractionImage& image,
    int frame
) const {
    if (!state_.has_matrix) {
        throw std::runtime_error(
            "CONTROL: MATRIX/AMAT required before PROCESS GO"
        );
    }
    if (!state_.has_cell) {
        throw std::runtime_error("CONTROL: CELL required before PROCESS GO");
    }

    const gemmi::SpaceGroup* sg = nullptr;
    if (state_.has_symmetry) {
        sg = crystal::SpaceGroupInfo::find_by_number(state_.symmetry_number);
        if (sg == nullptr) {
            throw std::runtime_error(
                "CONTROL: unknown SYMMETRY number " +
                std::to_string(state_.symmetry_number)
            );
        }
    } else {
        sg = crystal::SpaceGroupInfo::find_by_name("P 1");
    }

    // CELLFIX is applied in go_process (mutates state_.cell once). Here we
    // just use the current cell (already fixed if go_process ran CELLFIX).
    crystal::CrystalMetadata crystal;
    crystal.cell = gemmi::UnitCell(
        state_.cell.a,
        state_.cell.b,
        state_.cell.c,
        state_.cell.alpha_deg,
        state_.cell.beta_deg,
        state_.cell.gamma_deg
    );
    if (!crystal.cell.is_crystal()) {
        throw std::runtime_error("CONTROL: invalid CELL");
    }
    crystal.spacegroup = sg;

    DetectorGeometry det = image.metadata.to_detector_geometry();
    det.beam_x_mm = 0.0;
    det.beam_y_mm = 0.0;
    if (state_.has_distance) {
        det.distance_mm = state_.distance_mm;
    } else if (det.distance_mm <= 0.0) {
        det.distance_mm = state_.distance_mm;
    }
    if (state_.has_wavelength) {
        det.wavelength_A = state_.wavelength_A;
    } else if (det.wavelength_A <= 0.0) {
        det.wavelength_A = state_.wavelength_A;
    }
    if (state_.has_pixel) {
        det.pixel_size_x_mm = state_.pixel_x_mm;
        det.pixel_size_y_mm = state_.pixel_y_mm;
    }
    // Detector omega → CCOM in the frame AUTOINDEX indexed (INVERTX of the
    // .spt; default MOSFLM convention for a user MATRIX).
    det.ccom_deg = ccom_from_spt_omega(
        image.metadata.rotation_axis_omega_deg, state_.spt_invertx
    );
    // Detector fiducials: neutral defaults unless CONTROL YSCALE/TILT/TWIST.
    det.yscale = state_.yscale;
    det.tilt_mrad = state_.tilt_mrad;
    det.twist_mrad = state_.twist_mrad;
    det.use_rotmat2 = state_.use_rotmat2;

    diffraction::ScanRange scan;
    if (state_.has_process_phi) {
        const int offset = frame - state_.process_first;
        scan.phi_start_deg =
            state_.process_start_phi_deg +
            static_cast<double>(offset) * state_.process_angle_deg;
        scan.phi_end_deg = scan.phi_start_deg + state_.process_angle_deg;
    } else if (image.metadata.oscillation_range_deg > 0.0) {
        scan.phi_start_deg = image.metadata.oscillation_start_deg;
        scan.phi_end_deg =
            scan.phi_start_deg + image.metadata.oscillation_range_deg;
    } else {
        const int offset = frame - state_.process_first;
        scan.phi_start_deg =
            state_.process_start_phi_deg +
            static_cast<double>(offset) * state_.process_angle_deg;
        scan.phi_end_deg = scan.phi_start_deg + state_.process_angle_deg;
    }
    if (std::fabs(state_.phi_offset_deg) > 1e-12) {
        scan.phi_start_deg += state_.phi_offset_deg;
        scan.phi_end_deg += state_.phi_offset_deg;
    }

    diffraction::PredictionSettings prediction;
    // Lever B: scan-varying σ_M from EMA schedule (falls back to mosaic_deg).
    const double phi_mid =
        0.5 * (scan.phi_start_deg + scan.phi_end_deg);
    prediction.mosaic_spread_deg = mosaic_for_prediction(state_, phi_mid);
    prediction.divh_deg = state_.has_divergence ? state_.divh_deg : 0.0;
    prediction.divv_deg = state_.has_divergence ? state_.divv_deg : 0.0;
    prediction.dmin_A = resolved_dmin_A(state_, image.metadata);
    prediction.dmax_A = integration_dmax_A();
    prediction.phi_step_deg = state_.phi_step_deg;
    prediction.apply_systematic_absences = true;
    // REEK PROCESS: do not widen Ewald with mosaic (avoids multi-frame
    // over-prediction / extreme multiplicity vs DIALS).
    prediction.exclude_ice_rings = false;
    // The blind cone is resolution-dependent: a reflection is reachable while
    // |axis·q̂| ≤ sqrt(1 − (λ/2d)²), which is 0.945 at 1.5 Å but 0.9988 at
    // 10 Å, so any fixed cusp_fraction over-culls at low resolution. min_zeta
    // already guards the blind region with the geometry's own ζ, and the Ewald
    // solver returns nothing for reflections that never reach the sphere.
    prediction.exclude_cusp = false;
    prediction.cusp_fraction = 0.035;
    // NWMAX-like cap (degrees). Multiplicity is controlled by not widening
    // the Ewald gate with mosaic (REEK PROCESS policy).
    prediction.max_phi_width_deg = 5.0;
    prediction.apply_reek_detector_margin = true;
    prediction.detector_margin_px = kProcessDetectorMarginPx;
    {
        double beam_x = 0.0;
        double beam_y = 0.0;
        process_panel_beam(state_, image.metadata, det, beam_x, beam_y);
        prediction.use_panel_beam = det.nfast > 1 && det.nslow > 1;
        prediction.panel_beam_x_mm = beam_x;
        prediction.panel_beam_y_mm = beam_y;
    }
    prediction.widen_ewald_with_mosaic = state_.widen_ewald_with_mosaic;
    prediction.rocking_model = state_.rocking_model;
    prediction.use_prediction_table = state_.prediction_table;
    prediction.spindle_ay = state_.spindle_ay;
    prediction.spindle_az = state_.spindle_az;
    prediction.mosaic_ewald_scale = state_.mosaic_ewald_scale;
    // Keep Ewald angular half-width well below the image osc so mid-frame
    // spots are classified ``full`` (FRACTIONCALC=1) instead of spanning the
    // whole image as 0.5-partials. Default 0.0025 Å⁻¹ ≈ 0.14° at λ≈0.98 —
    // comparable to a 0.15° frame and made almost everything partial.
    {
        constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
        const double osc_w = std::max(
            1e-6, scan.phi_end_deg - scan.phi_start_deg
        );
        // Tuned for thaumatin/DIALS-like obs/image (~500–700) with correct beam.
        const double half_deg = 0.18 * osc_w;  // ~0.027° for 0.15° frames
        const double lam =
            det.wavelength_A > 0.0 ? det.wavelength_A : state_.wavelength_A;
        if (lam > 0.0) {
            prediction.ewald_tolerance_Ainv =
                (half_deg * kDeg2Rad) / lam;
        }
    }

    diffraction::IntegrationSettings integration;
    integration.box_half_px = 3;
    integration.bg_frame_px = 2;
    // Rotation-method LP is applied once in ProcessPipeline (divide by L·P);
    // the integrators' still-image multiply stays off.
    integration.apply_lp = false;
    integration.rotation_lp = true;
    integration.polarization_fraction = state_.polarization_fraction;
    integration.mosflm_detector_axes = true;
    integration.eps_probe = state_.eps_probe;
    integration.image_beam_x_mm =
        state_.has_beam ? state_.beam_x_mm : image.metadata.beam_x_mm;
    integration.image_beam_y_mm =
        state_.has_beam ? state_.beam_y_mm : image.metadata.beam_y_mm;

    diffraction::MeasurementBoxSettings measurement;
    measurement.separation_x_mm = state_.separation_x_mm;
    measurement.separation_y_mm = state_.separation_y_mm;
    // Fine-pixel (Eiger ≤0.08 mm): thicker bg rim; else modest rim.
    const double px_mm = state_.has_pixel
                             ? state_.pixel_x_mm
                             : image.metadata.pixel_size_x_mm;
    // Clamp PEAKHALF so the peak box stays within half SEPARATION (avoids
    // neighbour bleed on fine-pixel detectors).
    {
        const double px = std::max(px_mm, 1e-6);
        // Peak box must fit inside SEPARATION so neighbours do not share
        // peak pixels (half-separation in px is the hard upper bound).
        const double half_sep_px = 0.5 * std::min(
            state_.separation_x_mm, state_.separation_y_mm
        ) / px;
        const int max_half = std::max(
            1, static_cast<int>(std::floor(half_sep_px + 1e-9))
        );
        // PEAKHALF wins; else the size measured from the spots (MOSFLM /
        // XDS measurement box); SEPARATION then only marks overlaps. The
        // half-separation cap is the fallback before spots are measured:
        // on CCP4 insulin it kept 7×7 boxes round ~11 px spots (38% of
        // the flux).
        if (state_.peak_half_px >= 1) {
            measurement.peak_half_px = state_.peak_half_px;
        } else if (state_.spot_peak_half_px >= 1) {
            measurement.peak_half_px = state_.spot_peak_half_px;
        } else {
            measurement.peak_half_px = std::min(5, max_half);
        }
        if (state_.peak_half_px < 1 && state_.half_box_map) {
            measurement.half_box_map = state_.half_box_map;
        }
    }
    measurement.min_valid_peak_frac = state_.min_valid_peak_frac;
    // Eiger: modest rim (4); oversized rims dilute SNR without helping CC.
    measurement.bg_rim_px = (px_mm > 0.0 && px_mm <= 0.08) ? 4 : 3;
    measurement.bg_reject_nsigma = 3.0;
    // INIT-lite BLANK/GAIN: variance uses gain floored at 1 so a low blank
    // estimate on photon-counting detectors cannot thin σ and inflate |z|
    // rejects (Phase 4 thaumatin: gain≪1 → nrej 6.7% vs ~0.9%). High gain
    // still tightens bg-reject.
    {
        const auto init = diffraction::estimate_blank_gain(image, 32);
        if (init.ok && init.gain > 0.0) {
            measurement.detector_gain = std::max(1.0, init.gain);
            if (init.gain > 1.5) {
                measurement.bg_reject_nsigma =
                    std::max(2.5, 3.0 / std::sqrt(init.gain));
            }
        } else if (state_.detector_gain > 0.0) {
            measurement.detector_gain = std::max(1.0, state_.detector_gain);
        }
    }
    measurement.mark_overlaps = true;
    measurement.integrate_overlaps = true;
    // Local COM refine; cap shift to avoid noise walks on weak Eiger spots.
    measurement.refine_centroid = true;
    measurement.centroid_half_px = 2;
    measurement.centroid_max_shift_px = 1.5;
    // INIT/DEFPIX-lite trusted region (circular + DMIN/DMAX).
    {
        diffraction::TrustedRegionSettings tr;
        tr.cover_panel = true;
        tr.dmin_A = prediction.dmin_A;
        tr.dmax_A = std::max(integration_dmax_A(), 0.0);
        tr.beam_x_mm = prediction.panel_beam_x_mm;
        tr.beam_y_mm = prediction.panel_beam_y_mm;
        // The mask is a pure function of the panel size, the detector
        // geometry, the resolution limits and the DEFPIX mask -- all frozen
        // across the frames of a PROCESS chunk. Key on the exact bit
        // patterns so a changed input always rebuilds, never on a rounded
        // value. See trusted_cache_ in the header for why this is cached.
        const util::ScopedStage block_probe(util::Stage::MaskBlock);
        std::string key;
        {
            const util::ScopedStage key_probe(util::Stage::MaskKey);
            key = diffraction::trusted_mask_cache_key(
                image.metadata.width, image.metadata.height, det, tr,
                defpix_generation_, defpix_width_);
        }
        std::shared_ptr<const std::vector<std::uint8_t>> trusted;
        bool defpix_applied = false;
        {
            // Built under the lock: the alternative lets every thread of a
            // chunk miss and rebuild the same mask, which is most of what
            // this cache exists to avoid.
            const std::lock_guard<std::mutex> lock(trusted_cache_mu_);
            if (trusted_cache_ && trusted_cache_key_ == key) {
                trusted = trusted_cache_;
            } else {
                const util::ScopedStage mask_probe(util::Stage::TrustedMask);
                auto built = std::make_shared<std::vector<std::uint8_t>>(
                    diffraction::build_trusted_mask(image, det, tr));
                if (defpix_mask_ &&
                    defpix_width_ == image.metadata.width &&
                    defpix_mask_->size() == built->size()) {
                    for (std::size_t i = 0; i < built->size(); ++i) {
                        (*built)[i] &= (*defpix_mask_)[i];
                    }
                }
                trusted_cache_ = built;
                trusted_cache_key_ = key;
                trusted = std::move(built);
            }
            defpix_applied =
                defpix_mask_ && defpix_width_ == image.metadata.width &&
                defpix_mask_->size() == trusted->size();
        }
        measurement.trusted_mask = trusted;
        measurement.trusted_width = image.metadata.width;
        // DEFPIX: its rejected pixels are neither background nor peak.
        if (state_.aperture_correction && state_.aperture &&
            state_.peak_half_px < 1) {
            measurement.aperture = state_.aperture;
        }
        if (defpix_applied) {
            measurement.defpix_mask = defpix_mask_;
        }
    }

    diffraction::StandardProfileSettings profile;
    profile.box = measurement;
    // Eiger default learn I/σ≥3; override with PROFILE LEARNMIN.
    profile.learn_min_isigi = state_.profile_learn_min_isigi;
    profile.min_learners = 8;
    profile.fallback_sigma_px = 1.5;
    profile.prefer_profile = true;
    profile.max_pkratio_for_profile = 2.0;
    profile.n_bins_x = state_.nmasks_x;
    profile.n_bins_y = state_.nmasks_y;
    profile.width_norm = state_.profile_width_norm;
    profile.radial_frame = state_.profile_radial_frame;
    profile.flux_weighted = state_.profile_flux_weight;
    profile.eps3_slabs = state_.profile_eps3_slabs;
    profile.eps3_slab_deg = state_.profile_eps3_slab_deg;
    profile.spindle_ay = prediction.spindle_ay;
    profile.spindle_az = prediction.spindle_az;
    profile.scan_phi_start_deg = scan.phi_start_deg;
    profile.scan_phi_end_deg = scan.phi_end_deg;
    if (state_.profile_width_norm) {
        profile.radial_sigma = state_.radial_sigma;
        profile.width_gamma = state_.profile_width_gamma;
        // Only once the box is pinned, which is what skips the probe. The
        // probe's own pass gets here before the curve exists -- warning on
        // that would fire on every ordinary run.
        const bool probe_skipped =
            state_.peak_half_px >= 1 || state_.spot_peak_half_px >= 1;
        if (!state_.radial_sigma && probe_skipped &&
            !warned_no_radial_sigma_) {
            // PEAKHALF (and a SPOT-derived box) pin the box and skip the
            // strong-spot probe the curve is measured on, and without a
            // curve width normalisation is silently a no-op. Say so rather
            // than let a run look like it used it.
            warned_no_radial_sigma_ = true;
            std::cout << "  WARNING: PROFILE WIDTHNORM is on but no radial"
                      << " sigma curve was measured (the box is pinned, so"
                      << " the strong-spot probe is skipped); profiles are"
                      << " not width-normalised.\n";
        }
    }

    refinement::PostRefinementSettings postref;
    postref.refine_against_detector = true;
    postref.detector = det;
    postref.spindle_ay = state_.spindle_ay;
    postref.spindle_az = state_.spindle_az;
    postref.beam_x_mm =
        state_.has_beam ? state_.beam_x_mm : image.metadata.beam_x_mm;
    postref.beam_y_mm =
        state_.has_beam ? state_.beam_y_mm : image.metadata.beam_y_mm;
    // Prefer ControlSession periodic (measured XDET) over pipeline pre-pass.
    const bool pipeline_postref =
        state_.enable_postrefinement && state_.postrefine_period <= 0;

    return diffraction::ProcessRequest{
        crystal,
        // MOSFLM [A] is λ-scaled; the predictor's UB is in Å⁻¹.
        OrientationMatrix::from_mosflm_orientation_matrix(
            state_.amat, det.wavelength_A
        ),
        det,
        scan,
        prediction,
        integration,
        measurement,
        profile,
        /*use_profile=*/true,
        state_.intensity_from_profile,
        /*use_meas=*/true,
        pipeline_postref,
        postref,
        state_.min_fractioncalc,
        state_.scale_by_partiality,
        state_.air_absorption_mm_inv,
        image
    };
}

void ControlSession::run_strategy(
    const std::optional<std::filesystem::path>& image_override, ControlGoResult& out
) {
    if (!state_.has_matrix || !state_.has_cell) {
        throw std::runtime_error(
            "STRATEGY needs an orientation: AUTOINDEX first, or give MATRIX and CELL (or XPARM)"
        );
    }
    const int first = state_.strategy_frames ? state_.strategy_frames->first
                                             : std::max(1, state_.process_first);
    std::filesystem::path path;
    try {
        path = resolve_image_path(image_override, first);
    } catch (const std::runtime_error&) {
        throw std::runtime_error("STRATEGY needs an image (IMAGE, TEMPLATE or --image) for the detector geometry");
    }
    const auto image = image::read_diffraction_image(path, first);
    out.image_used = path;
    if (!state_.has_wavelength && image.metadata.wavelength_angstrom > 0.0) {
        state_.wavelength_A = image.metadata.wavelength_angstrom;
        state_.has_wavelength = true;
    }
    if (state_.strategy_dmin_A > 0.0) {
        state_.dmin_A = state_.strategy_dmin_A;
    } else if (state_.dmin_explicit && state_.dmin_A > 0.0) {
        // DMIN / RESOLUTION given: keep it.
    } else {
        // The nearest detector edge, as MOSFLM: beyond it only the corners
        // record data, so no rotation could be complete there.
        const DetectorGeometry det = process_limit_detector(state_, image.metadata);
        double bx = 0.0;
        double by = 0.0;
        process_panel_beam(state_, image.metadata, det, bx, by);
        const double edge_mm = std::min({bx, by, det.nfast * det.pixel_size_x_mm - bx,
                                         det.nslow * det.pixel_size_y_mm - by});
        const double two_theta = std::atan2(std::max(edge_mm, 1e-3), std::max(det.distance_mm, 1e-3));
        state_.dmin_A = state_.wavelength_A / (2.0 * std::sin(0.5 * two_theta));
    }
    const auto req = make_process_request(image, first);
    diffraction::PredictionRequest geometry{req.crystal, req.orientation, req.detector, req.scan, req.prediction};
    geometry.settings.dmin_A = state_.dmin_A;  // PROCESS would use the farthest corner

    auto settings = state_.strategy;
    const double osc = state_.has_process_phi && state_.process_angle_deg > 0.0
                           ? state_.process_angle_deg
                           : (image.metadata.oscillation_range_deg > 0.0 ? image.metadata.oscillation_range_deg
                                                                         : 1.0);
    settings.osc_deg = osc;
    const double phi_first = (state_.has_process_phi ? state_.process_start_phi_deg
                                                     : image.metadata.oscillation_start_deg) + state_.phi_offset_deg;
    if (state_.strategy_frames) {
        const auto [f0, f1] = *state_.strategy_frames;
        settings.sweep_deg = std::pair(phi_first, phi_first + (f1 - f0 + 1) * osc);
    }
    auto result = diffraction::compute_strategy(geometry, settings);
    // Frames of the collected sweep for a segment (start frame from its φ).
    const auto frames_of = [&](diffraction::StrategySegment& seg) {
        if (!state_.strategy_frames) {
            return;
        }
        const int f0 = first + static_cast<int>(std::lround((seg.start_deg - phi_first) / osc));
        seg.frames = std::pair(f0, std::min(f0 + seg.images - 1, state_.strategy_frames->second));
    };
    if (result.target) {
        frames_of(*result.target);
    }
    if (result.rotation) {
        frames_of(*result.rotation);
    }

    const auto pct = [](double f) {
        std::ostringstream o;
        o << std::fixed << std::setprecision(1) << 100.0 * f;
        return o.str();
    };
    std::cout << "\n ***** STRATEGY *****  rotation for "
              << pct(settings.target_completeness) << "% " << (settings.anomalous ? "anomalous " : "")
              << "completeness\n"
              << "  Space group " << req.crystal.spacegroup->xhm() << ", resolution "
              << std::fixed << std::setprecision(2) << result.dmax_A << "–" << result.dmin_A << " Å: "
              << result.unique_possible << " unique reflections (" << result.acentric_possible << " acentric)\n";
    if (settings.sweep_deg) {
        std::cout << "  Within the collected frames " << state_.strategy_frames->first << "–"
                  << state_.strategy_frames->second << " (φ " << std::setprecision(1) << settings.sweep_deg->first
                  << "–" << settings.sweep_deg->second << "°), images of " << std::setprecision(3) << osc << "°\n";
    } else {
        std::cout << "  Planning on a full turn, images of " << std::setprecision(3) << osc << "°\n";
    }
    std::cout << "\n   Rotation   Start   Completeness   Anomalous\n";
    const std::size_t n = result.curve.size();
    const std::size_t stride = std::max<std::size_t>(1, n / 18);
    for (std::size_t i = 0; i < n; ++i) {
        if (i % stride != 0 && i + 1 != n) {
            continue;
        }
        const auto& pt = result.curve[i];
        std::cout << "   " << std::setw(7) << std::setprecision(1) << pt.rotation_deg << "°  " << std::setw(6)
                  << pt.start_deg << "°  " << std::setw(10) << pct(pt.completeness) << "%  " << std::setw(9)
                  << pct(pt.anomalous_completeness) << "%\n";
    }
    const auto print_segment = [&](const char* what, const diffraction::StrategySegment& seg) {
        std::cout << "\n  " << what << " gives " << pct(seg.completeness) << "% of unique data ("
                  << pct(seg.anomalous_completeness) << "% of anomalous pairs), multiplicity "
                  << std::setprecision(2) << seg.multiplicity << "\n"
                  << "  From " << std::setprecision(1) << seg.start_deg << " to " << seg.end_deg << " degrees: "
                  << seg.images << " images";
        if (seg.frames) {
            std::cout << ", frames " << seg.frames->first << "–" << seg.frames->second;
        }
        std::cout << "\n\n     d_low   d_high  Possible  Observed  Complete  Multiplicity  Anomalous\n";
        for (const auto& sh : seg.shells) {
            std::cout << "   " << std::setw(7) << std::setprecision(2) << sh.d_low_A << std::setw(8) << sh.d_high_A
                      << std::setw(10) << sh.possible << std::setw(10) << sh.observed << std::setw(9)
                      << pct(sh.completeness) << "%" << std::setw(13) << std::setprecision(2) << sh.multiplicity
                      << std::setw(10) << pct(sh.anomalous_completeness) << "%\n";
        }
    };
    if (result.rotation) {
        print_segment(("Optimum rotation of " + pct(result.rotation->rotation_deg / 100.0) + "°").c_str(),
                      *result.rotation);
    }
    if (result.target) {
        print_segment("Smallest rotation for the target", *result.target);
        out.message = pct(result.target->completeness) + "% in " +
                      std::to_string(result.target->images) + " images from " + pct(result.target->start_deg / 100.0) +
                      "°";
    } else {
        std::cout << "\n  *** WARNING ** no rotation reaches " << pct(settings.target_completeness)
                  << "%: at most " << pct(settings.anomalous ? result.max_anomalous_completeness
                                                             : result.max_completeness)
                  << "% (the blind region or the collected range limits it)\n";
        out.message = "target not reached, at most " + pct(result.max_completeness) + "%";
    }
    std::cout << std::defaultfloat;
    state_.strategy_completeness_est = result.max_completeness;
    out.strategy = std::move(result);
}

ControlGoResult ControlSession::go(
    const std::optional<std::filesystem::path>& image_override
) {
    ControlGoResult out;
    const auto stage_wall_t0 = std::chrono::steady_clock::now();
    if (matrix_needed_ > 0) {
        throw std::runtime_error("CONTROL: incomplete MATRIX before GO");
    }

    if (state_.findspots_pending) {
        if (!findspots_runner_slot()) {
            throw std::runtime_error(
                "CONTROL FINDSPOTS: spot finder not linked into this build"
            );
        }
        findspots_runner_slot()(state_, image_override);
        state_.findspots_pending = false;
        state_.done_run = true;
        out.ran_findspots = true;
        out.image_used = resolve_image_path(image_override);
        out.message = "FINDSPOTS wrote " +
                      state_.findspots.spot_file.string() + " (" +
                      std::to_string(state_.findspots_n_spots) + " spots)";
        return out;
    }

    if (state_.autoindex_pending) {
        if (!autoindex_runner_slot()) {
            throw std::runtime_error(
                "CONTROL AUTOINDEX: DPS indexer not linked into this build"
            );
        }
        // Prefer FILE from prior FINDSPOTS when AUTOINDEX omitted it.
        if (state_.autoindex.spot_file.empty() &&
            !state_.findspots.spot_file.empty()) {
            state_.autoindex.spot_file = state_.findspots.spot_file;
        }
        autoindex_runner_slot()(state_, image_override);
        state_.autoindex_pending = false;
        state_.done_run = true;
        out.ran_autoindex = true;
        out.message = "AUTOINDEX complete";
        if (state_.has_matrix && state_.has_cell) {
            AutoindexReport rep;
            rep.cell = state_.cell;
            rep.amat = state_.amat;
            rep.wavelength_A = state_.wavelength_A;
            rep.lattice_system = state_.autoindex_system;
            rep.lattice_character = state_.autoindex_character;
            rep.n_spots_used = state_.autoindex_n_spots;
            rep.n_indexed = state_.autoindex_n_indexed;
            rep.indexed_frac = state_.autoindex_indexed_frac;
            rep.rmsd_hkl = state_.autoindex_rmsd_hkl;
            out.autoindex = std::move(rep);
        }
        // IDXREF analogue: write XPARM.XDS after successful index.
        if (state_.has_matrix && state_.has_cell) {
            const std::filesystem::path out_xparm =
                output_path(state_, "XPARM.XDS");
            try {
                const auto g = io::xparm_from_control(*this);
                io::write_xparm(out_xparm, g);
                std::cout << "  Wrote XPARM: " << out_xparm << '\n';
            } catch (const std::exception& ex) {
                std::cerr << " *** WARNING **   XPARM write failed: "
                          << ex.what() << '\n';
            }
        }
        return out;
    }

    if (state_.correct_pending && !state_.process_pending) {
        state_.correct_pending = false;
        const auto& rows = state_.last_integrated_reflections;
        if (rows.empty())
            throw std::runtime_error("CONTROL CORRECT: run PROCESS first");
        const bool tetragonal =
            std::fabs(state_.cell.a - state_.cell.b) /
                    std::max(state_.cell.a, state_.cell.b) < 0.02 &&
            std::fabs(state_.cell.alpha_deg - 90.0) < 2.0 &&
            std::fabs(state_.cell.beta_deg - 90.0) < 2.0 &&
            std::fabs(state_.cell.gamma_deg - 90.0) < 2.0;
        out.correction = diffraction::analyze_systematic_absences(rows, tetragonal);
        out.ran_correct = true;
        state_.correct_done = true;
        state_.done_run = true;
        const auto& a = out.correction->axes;
        std::cout << "\n SYSTEMATIC ABSENCE ANALYSIS (axial zones)\n"
                  << " Zone  Period  PeakHeight   SD  Probability  Nobs\n";
        for (const auto& z : a) {
            std::cout << "   " << z.axis << "      " << z.period << "       "
                      << z.peak_height << "   " << z.sd << "   "
                      << z.probability << "       " << z.observations << "\n";
        }
        std::cout << " Laue twofold checks: a CC=" << out.correction->twofold_a_cc
                  << " (" << out.correction->twofold_a_pairs << " pairs), b CC="
                  << out.correction->twofold_b_cc << " ("
                  << out.correction->twofold_b_pairs << " pairs)\n";
        if (out.correction->suggested_space_group != 0) {
            out.correction->applied_space_group = out.correction->suggested_space_group;
            state_.symmetry_number = out.correction->applied_space_group;
            state_.has_symmetry = true;
            state_.correct_applied = true;
            out.message = "axial absences suggest P 41 21 2 / P 43 21 2; "
                          "applying conventional enantiomorph P 41 21 2";
            std::cout << " Suggested space group: P 41 21 2 / P 43 21 2"
                      << " (applying P 41 21 2; enantiomorph unresolved)\n";
        } else {
            out.message = "axial absences analyzed; no supported tetragonal screw-axis suggestion";
        }
        crystal::CrystalMetadata corrected_crystal;
        corrected_crystal.cell = gemmi::UnitCell(
            state_.cell.a, state_.cell.b, state_.cell.c,
            state_.cell.alpha_deg, state_.cell.beta_deg, state_.cell.gamma_deg);
        corrected_crystal.spacegroup = crystal::SpaceGroupInfo::find_by_number(
            state_.symmetry_number);
        // Per-frame scale (CONTROL SCALE ON), after the space group is
        // settled so mates are grouped under the right symmetry, and before
        // the MTZ and the quality table so both see the same intensities.
        if (state_.scale_batches) {
            diffraction::BatchScalingSettings cfg;
            cfg.smoothness_lambda = state_.scale_smoothness;
            cfg.max_iterations = state_.scale_max_iterations;
            cfg.refine_decay = state_.scale_decay;
            const auto scales = diffraction::refine_batch_scales(
                corrected_crystal, state_.last_integrated_reflections, cfg
            );
            if (!scales.ok) {
                std::cout << "\n BATCH SCALING: not applied (" << scales.reason
                          << ")\n";
            } else {
                const std::size_t n_scaled = diffraction::apply_batch_scales(
                    corrected_crystal, state_.last_integrated_reflections,
                    scales
                );
                std::cout << "\n BATCH SCALING: " << scales.n_batches
                          << " frames from " << scales.n_groups_used
                          << " symmetry-mate groups ("
                          << scales.n_obs_used << " observations)\n"
                          << "   scale range " << scales.scale_min << " - "
                          << scales.scale_max << ", mean |K-1| = "
                          << scales.mean_abs_deviation << "\n"
                          << "   weighted residual " << scales.initial_residual
                          << " -> " << scales.final_residual << " in "
                          << scales.n_iterations << " iterations\n";
                // The log stream carries fixed precision from the tables
                // above, which rounds these away to 0.000. Format them
                // independently.
                const auto sci = [](double v) {
                    std::ostringstream o;
                    o << std::scientific << std::setprecision(2) << v;
                    return o.str();
                };
                const double tol =
                    diffraction::BatchScalingSettings{}.convergence_tol;
                if (scales.converged) {
                    std::cout << "   converged; last step "
                              << sci(scales.final_max_change) << "\n";
                } else {
                    std::cout << "   hit the " << state_.scale_max_iterations
                              << "-iteration limit; last step "
                              << sci(scales.final_max_change)
                              << " vs tolerance " << sci(tol) << "\n";
                }
                if (scales.decay_refined) {
                    std::cout << "   decay: relative B = "
                              << scales.decay_b_total
                              << " A^2 over the sweep\n";
                }
                std::cout << "   applied to " << n_scaled
                          << " observations, smoothness lambda "
                          << state_.scale_smoothness << "\n";
                if (scales.n_batches_interpolated > 0) {
                    std::cout << "   " << scales.n_batches_interpolated
                              << " frames had no usable observation; their"
                                 " scale came from the smoothness penalty\n";
                }
            }
        }

        // Symmetry-mate outlier rejection after optional scaling so |z| is
        // against a scaled group mean. FLAG bit 4 (Aimless rejects it; see
        // kIbadSymmetryOutlier); I/σ unchanged. Quality tables skip any
        // non-zero FLAG.
        //
        // Never run this on unscaled intensities. Leave-one-out |z| against
        // a dose-/absorption-drifted group mean flags real low-resolution
        // observations as misfits: on the 2026-12-06 xds-import thaumatin
        // pair, unscaled OUTLIER rejected 3.42% (49.7k) vs 0.30% after
        // SCALE, including 22.5% of the 6–3 Å shell — the whole Priority-0
        // low-res obs/Rmeas hole. Aimless then drops FLAG bit 4. Require
        // SCALE first; CONTROL OUTLIER ON alone is not enough.
        if (state_.reject_outliers && !state_.scale_batches) {
            std::cout << "\n OUTLIER REJECTION: skipped (SCALE is OFF; "
                         "|z| on unscaled mates falsely culls low-res "
                         "observations — set SCALE ON before OUTLIER)\n";
        } else if (state_.reject_outliers) {
            diffraction::OutlierRejectionSettings ocfg;
            ocfg.z_cut = state_.outlier_z_cut;
            const auto before_q = corrected_crystal.spacegroup != nullptr
                ? diffraction::compute_data_quality(
                      corrected_crystal, state_.last_integrated_reflections,
                      state_.dmax_A, state_.dmin_A
                  )
                : diffraction::DataQualityReport{};
            const auto orej = diffraction::reject_symmetry_outliers(
                corrected_crystal, state_.last_integrated_reflections, ocfg
            );
            if (!orej.ok) {
                std::cout << "\n OUTLIER REJECTION: not applied (" << orej.reason
                          << ")\n";
            } else {
                std::cout << "\n OUTLIER REJECTION: |z| > " << orej.z_cut
                          << " (leave-one-out) on " << orej.n_groups_used
                          << " groups; scored " << orej.n_scored
                          << ", rejected " << orej.n_rejected << " ("
                          << std::fixed << std::setprecision(2)
                          << (orej.n_input > 0
                                  ? 100.0 *
                                        static_cast<double>(orej.n_rejected) /
                                        static_cast<double>(orej.n_input)
                                  : 0.0)
                          << "% of " << orej.n_input << " observations)\n";
                if (orej.n_groups_pairs > 0) {
                    std::cout << "   multiplicity-2 groups "
                              << orej.n_groups_pairs
                              << " screened symmetrically; "
                              << orej.n_rejected_pairs << " observations ("
                              << orej.n_rejected_pairs / 2
                              << " pairs) flagged as irreconcilable\n";
                }
                if (orej.n_rejected > 0 && std::isfinite(orej.max_abs_z)) {
                    std::cout << "   max |z| rejected = " << std::setprecision(1)
                              << orej.max_abs_z << "\n";
                }
                if (corrected_crystal.spacegroup != nullptr) {
                    const auto after_q = diffraction::compute_data_quality(
                        corrected_crystal, state_.last_integrated_reflections,
                        state_.dmax_A, state_.dmin_A
                    );
                    std::cout << std::setprecision(1)
                              << "   before: R-meas " << before_q.total.rmeas_pct
                              << "%  I/sigma " << std::setprecision(2)
                              << before_q.total.mean_isigma << "  CC1/2 "
                              << std::setprecision(1)
                              << before_q.total.cc_half_pct << "%\n"
                              << "   after:  R-meas " << after_q.total.rmeas_pct
                              << "%  I/sigma " << std::setprecision(2)
                              << after_q.total.mean_isigma << "  CC1/2 "
                              << std::setprecision(1)
                              << after_q.total.cc_half_pct << "%  (nrej "
                              << after_q.n_rejected_misfits << ")\n";
                }
            }
        }

        // Two-parameter error model σ'² = a(σ² + b·I²) against symmetry-mate
        // scatter (after outliers are flagged). Rewrites SIGI for the MTZ.
        if (corrected_crystal.spacegroup != nullptr) {
            const auto em = diffraction::fit_error_model(
                corrected_crystal, state_.last_integrated_reflections
            );
            if (!em.ok) {
                std::cout << "\n ERROR MODEL: not applied (" << em.reason
                          << ")\n";
            } else {
                const std::size_t n_em = diffraction::apply_error_model(
                    state_.last_integrated_reflections, em,
                    diffraction::ErrorModelColumn::Summation,
                    &corrected_crystal
                );
                std::cout << "\n ERROR MODEL: σ'^2 = a(σ^2 + b·I^2)  a="
                          << std::scientific << std::setprecision(3) << em.a
                          << "  b=" << em.b << std::fixed
                          << "\n   from " << em.n_obs_used
                          << " observations in " << em.n_groups_used
                          << " groups; mean Chi^2 after fit = "
                          << std::setprecision(2) << em.mean_chi2
                          << "\n   applied to " << n_em << " SIGI values\n";
                if (!em.bin_a.empty()) {
                    std::cout << "   ERROR_MODEL_BINS columns=d_min_A,a,b,n\n";
                    for (std::size_t i = 0; i < em.bin_a.size(); ++i) {
                        std::cout << "     " << std::setw(7)
                                  << std::setprecision(2) << em.bin_dmin_A[i]
                                  << ' ' << std::scientific
                                  << std::setprecision(3) << em.bin_a[i] << ' '
                                  << em.bin_b[i] << std::fixed << ' '
                                  << em.bin_n[i] << '\n';
                    }
                }
            }
            // The profile column can have its own fit (ERRORMODEL PROFILE
            // ON). Profile σ is counting statistics only, so it misses
            // model inadequacy at low resolution and is too pessimistic at
            // high: χ²(IPR) ran 7.15 at 20-6 Å to 0.22 at 1.4-1.3 Å while
            // the corrected χ²(I) sat inside 0.54-1.30.
            //
            // Off by default even so. Fitting it brought χ²(IPR) inside
            // 0.53-0.98 and made Aimless's own refined correction sane for
            // the first time (SdFac 0.93, SdAdd +0.013, ISa 85.6, against
            // 0.68 and a *negative* -0.032 with ISa degenerate) -- and cost
            // 0.0008 of Rfree at 1.30 Å, paired on four free sets, because
            // the merge we ship lets Aimless refine its own σ model on top
            // and a resolution-dependent rescale distorts the weights of
            // its scale fit (COMPARISON_PLAN Stage 4 items 3 and 4).
            if (state_.error_model_profile) {
                diffraction::ErrorModelSettings ps;
                ps.column = diffraction::ErrorModelColumn::Profile;
                const auto emp = diffraction::fit_error_model(
                    corrected_crystal, state_.last_integrated_reflections, ps
                );
                if (!emp.ok) {
                    std::cout << " ERROR MODEL (IPR): not applied ("
                              << emp.reason << ")\n";
                } else {
                    const std::size_t n_p = diffraction::apply_error_model(
                        state_.last_integrated_reflections, emp,
                        diffraction::ErrorModelColumn::Profile,
                        &corrected_crystal
                    );
                    std::cout << " ERROR MODEL (IPR): a=" << std::scientific
                              << std::setprecision(3) << emp.a << "  b="
                              << emp.b << std::fixed << "  mean Chi^2 after = "
                              << std::setprecision(2) << emp.mean_chi2
                              << "; applied to " << n_p << " SIGIPR values\n";
                    if (!emp.bin_a.empty()) {
                        std::cout
                            << "   ERROR_MODEL_BINS (IPR) "
                               "columns=d_min_A,a,b,n\n";
                        for (std::size_t i = 0; i < emp.bin_a.size(); ++i) {
                            std::cout << "     " << std::setw(7)
                                      << std::setprecision(2)
                                      << emp.bin_dmin_A[i] << ' '
                                      << std::scientific
                                      << std::setprecision(3) << emp.bin_a[i]
                                      << ' ' << emp.bin_b[i] << std::fixed
                                      << ' ' << emp.bin_n[i] << '\n';
                        }
                    }
                }
            }
            if (em.ok) {
                const auto q = diffraction::compute_data_quality(
                    corrected_crystal, state_.last_integrated_reflections,
                    state_.dmax_A, state_.dmin_A
                );
                std::cout << " CHI2_BY_SHELL columns=d_limit_A,chi2,n,rmeas_pct,"
                             "r_exp_pct,mean_isigma\n";
                for (const auto& sh : q.shells) {
                    std::cout << "  " << std::setw(7) << std::setprecision(2)
                              << sh.d_limit_A << ' ' << std::setw(7)
                              << std::setprecision(2) << sh.chi2 << ' '
                              << std::setw(7) << sh.chi2_n << ' '
                              << std::setw(7) << std::setprecision(1)
                              << sh.rmeas_pct << ' ' << std::setw(7)
                              << sh.r_exp_pct << ' ' << std::setw(7)
                              << std::setprecision(2) << sh.mean_isigma << '\n';
                }
                std::cout << "  total  " << std::setw(7) << std::setprecision(2)
                          << q.total.chi2 << ' ' << std::setw(7) << q.total.chi2_n
                          << ' ' << std::setw(7) << std::setprecision(1)
                          << q.total.rmeas_pct << ' ' << std::setw(7)
                          << q.total.r_exp_pct << ' ' << std::setw(7)
                          << std::setprecision(2) << q.total.mean_isigma
                          << "\n CHI2_BY_SHELL_END\n";
            }
        }

        // Scaled cumulative R-meas vs image (post SCALE+OUTLIER), for
        // comparison with XDS CORRECT's flat ~14–15% DATA_RANGE curve.
        if (corrected_crystal.spacegroup != nullptr &&
            !state_.last_integrated_reflections.empty()) {
            const auto image_rmeas = diffraction::compute_image_rmeas(
                corrected_crystal, state_.last_integrated_reflections,
                state_.dmax_A, state_.dmin_A
            );
            double cum_num = 0.0;
            double cum_den = 0.0;
            int cum_acc = 0;
            int cum_cmp = 0;
            const auto old_flags = std::cout.flags();
            const auto old_precision = std::cout.precision();
            std::cout << "\nSCALED_CUMULATIVE_RMEAS columns=image,n_accepted,"
                         "n_compared,rmeas_pct,cum_rmeas_pct\n";
            std::cout << "# After BATCH SCALE + OUTLIER (+ error-model SIGI); "
                         "same filters as RESOLUTION_BINS; denominator=ΣI.\n";
            std::cout << std::fixed << std::setprecision(1);
            for (const auto& row : image_rmeas) {
                cum_num += row.numerator;
                cum_den += row.denominator;
                cum_acc += row.n_accepted;
                cum_cmp += row.n_compared;
                const double cum =
                    cum_den > 0.0 ? 100.0 * cum_num / cum_den : -99.9;
                std::cout << row.image << ',' << cum_acc << ',' << cum_cmp
                          << ',' << row.rmeas_pct << ',' << cum << '\n';
            }
            std::cout << "SCALED_CUMULATIVE_RMEAS_END\n";
            if (cum_den > 0.0) {
                std::cout << " SCALED_CUMULATIVE: final R-meas "
                          << std::setprecision(1) << (100.0 * cum_num / cum_den)
                          << "% over " << cum_acc << " accepted obs ("
                          << image_rmeas.size() << " images)\n";
            }
            std::cout.flags(old_flags);
            std::cout.precision(old_precision);
        }

        out.correction_mtz = output_path(state_, state_.correct_mtz);
        crystal::MtzAdapter::write_mosflm(
            out.correction_mtz, corrected_crystal,
            state_.last_integrated_reflections, state_.wavelength_A,
            state_.last_integrated_scans, state_.correct_applied);
        out.message += "; wrote " + out.correction_mtz.string();
        std::cout << " Wrote corrected MTZ: " << out.correction_mtz << '\n';

        // correct.log: the PROCESS resolution table, merged and screened for
        // absences in the corrected space group. Echoed to the main log too.
        if (corrected_crystal.spacegroup != nullptr) {
            out.correction_log = output_path(state_, state_.correct_log);
            std::ofstream log(out.correction_log);
            if (!log)
                throw std::runtime_error(
                    "CONTROL CORRECT: cannot write " + out.correction_log.string());
            std::ostringstream text;
            text << " CORRECT: data quality in space group "
                 << corrected_crystal.spacegroup->hm << " ("
                 << corrected_crystal.spacegroup->number << ")"
                 << (state_.correct_applied ? ", applied from axial absences"
                                            : ", unchanged from PROCESS")
                 << "\n Input: " << state_.last_integrated_reflections.size()
                 << " integrated observations; output MTZ: "
                 << out.correction_mtz.string() << '\n';
            const auto quality = diffraction::compute_data_quality(
                corrected_crystal, state_.last_integrated_reflections,
                state_.dmax_A, state_.dmin_A);
            diffraction::write_data_quality_table(text, quality);
            log << text.str();
            out.message += "; wrote " + out.correction_log.string();
            std::cout << "\n" << text.str()
                      << " Wrote corrected statistics: " << out.correction_log << '\n';
        }
        return out;
    }

    if (state_.strategy_pending && !state_.process_pending &&
        !state_.correct_pending) {
        // MOSFLM STRATEGY: the rotation recording the target completeness.
        state_.strategy_pending = false;
        run_strategy(image_override, out);
        state_.strategy_done = true;
        state_.done_run = true;
        out.ran_strategy = true;
        return out;
    }

    if (!state_.process_pending) {
        out.message = "GO with no pending PROCESS/FINDSPOTS/AUTOINDEX/CORRECT/STRATEGY";
        return out;
    }

    const int first = state_.process_first;
    int last = state_.process_last;
    if (first < 1) {
        throw std::runtime_error("CONTROL PROCESS: first image must be >= 1");
    }

    const auto path0 = resolve_image_path(image_override, first);
    out.image_used = path0;

    // Multi-frame SMV/CBF needs a TEMPLATE (or one IMAGE per GO). HDF5 masters
    // reuse the same path with a 1-based frame index.
    const bool hdf5 = path_looks_hdf5(path0) ||
                      (image_override && path_looks_hdf5(*image_override));
    if (hdf5) {
        const int nimg = image::num_diffraction_images(path0);
        if (nimg > 0 && last > nimg) {
            std::cerr << " *** WARNING **   CONTROL PROCESS: last image "
                      << last << " clamped to nimages=" << nimg << '\n';
            last = nimg;
        }
    }
    if (last < first) {
        throw std::runtime_error(
            "CONTROL PROCESS: last image < first after nimages clamp"
        );
    }
    out.process_first = first;
    out.process_last = last;

    // MOSFLM CELLFIX: project cell onto crystal-system metric before integrate.
    bool cellfix_changed = false;
    if (state_.cellfix_enabled && state_.has_symmetry) {
        const auto* sg =
            crystal::SpaceGroupInfo::find_by_number(state_.symmetry_number);
        if (sg != nullptr) {
            const auto chk =
                check_lattice_vs_spacegroup(state_.cell, sg, 2.0);
            std::cout << "  CELLFIX check: " << chk.message << '\n';
            const UnitCell fixed = cellfix_for_spacegroup(
                state_.cell, sg, state_.cellfix_softness
            );
            if (std::fabs(fixed.a - state_.cell.a) > 1e-4 ||
                std::fabs(fixed.b - state_.cell.b) > 1e-4 ||
                std::fabs(fixed.c - state_.cell.c) > 1e-4 ||
                std::fabs(fixed.alpha_deg - state_.cell.alpha_deg) > 1e-3 ||
                std::fabs(fixed.beta_deg - state_.cell.beta_deg) > 1e-3 ||
                std::fabs(fixed.gamma_deg - state_.cell.gamma_deg) > 1e-3) {
                std::cout << "  CELLFIX applied: " << state_.cell.describe()
                          << " → " << fixed.describe() << '\n';
                state_.cell = fixed;
                cellfix_changed = true;
            }
        }
    }

    const bool multi = last > first;
    if (multi && !hdf5 && state_.image_template.empty()) {
        throw std::runtime_error(
            "CONTROL PROCESS " + std::to_string(first) + " TO " +
            std::to_string(last) +
            ": multi-frame SMV/CBF requires TEMPLATE (HDF5 masters OK)"
        );
    }

    diffraction::ProcessPipeline pipe;
    diffraction::ProcessResult acc;
    crystal::CrystalMetadata crystal;
    std::size_t n_frames = 0;
    state_.mosaic_trace.clear();
    state_.mosaic_schedule.clear();
    state_.process_phi_covered_deg = 0.0;

    // XDS INTEGRATE-style batch size for log sections.
    constexpr int k_log_batch = 25;
    double sigmab =
        state_.has_divergence
            ? 0.5 * std::max(state_.divh_deg, state_.divv_deg)
            : 0.0;
    double sigmar = state_.mosaic_deg;

    // Peek first frame for osc metadata (reuse in the loop).
    const auto image0 = image::read_diffraction_image(path0, first);
    if (!state_.has_wavelength &&
        image0.metadata.wavelength_angstrom > 0.0) {
        state_.wavelength_A = image0.metadata.wavelength_angstrom;
        state_.has_wavelength = true;
    }
    // The matrix carries the cell too (A = λ·U·B): give it the constrained
    // cell, keeping the orientation, or predictions keep the unconstrained
    // indexing cell while the run reports the CELLFIX one.
    if (cellfix_changed && state_.has_matrix) {
        const auto ub = OrientationMatrix::from_mosflm_orientation_matrix(state_.amat, state_.wavelength_A)
                            .with_cell(state_.cell);
        state_.amat = cpp_ub_to_mosflm_amat(ub.ub(), state_.wavelength_A);
        std::cout << "  CELLFIX: orientation matrix rebuilt for the constrained cell\n";
    }
    double osc_log = state_.process_angle_deg;
    double start_log = state_.process_start_phi_deg;
    if (!state_.has_process_phi &&
        image0.metadata.oscillation_range_deg > 0.0) {
        osc_log = image0.metadata.oscillation_range_deg;
        start_log = image0.metadata.oscillation_start_deg;
    }
    state_.dmin_A = resolved_dmin_A(state_, image0.metadata);
    print_process_integrate_header(
        state_, first, last, path0, osc_log, start_log, image0.metadata
    );
    out.defpix = run_defpix_stage(image_override, image0, first, last, osc_log);
    if (out.defpix && go_observer_.step_done) {
        go_observer_.step_done(io::RunStep::DEFPIX, out, state_);
    }
    // φ range actually integrated (rocking mode drops reflections centred
    // outside it after partials summation).
    double scan_lo = std::numeric_limits<double>::infinity();
    double scan_hi = -std::numeric_limits<double>::infinity();

    // Owned here so the post-PROCESS write (after PARTIALS) can see it.
    std::unique_ptr<diffraction::ProfileShoeboxCollector> shoebox_collector;

    // The measurement box, the pooled profile and the per-chunk machinery
    // below are built for BOTH paths. PROFILE 3D used to be dispatched here,
    // above the measurement pre-pass, so it never reached it: spot_peak_half_px
    // and half_box_map stayed unset and the box fell back to min(5,
    // half-SEPARATION) = 3 px against the 2D arm's measured 5..9 px (section
    // 19.2). The dispatch now sits after the pre-pass instead.


    int batch_first = first;
    std::size_t batch_integrated = 0;
    // Strong-reflection 3D profile of the current batch (XDS-style log).
    diffraction::ProfileLog batch_profile;
    diffraction::EpsLog batch_eps;
    bool batch_header_printed = false;
    // Multi-frame: periodic postref on by default (period>0); POSTREFINE OFF
    // clears period. Single-frame: only when POSTREFINE explicitly set.
    const bool want_periodic_postref =
        (multi && state_.postrefine_period > 0) ||
        state_.enable_postrefinement;
    bool autosigma_done = false;

    util::apply_nproc(state_.nproc);
    const int nproc = std::max(1, state_.nproc);
    // Chunk size matches POSTREFINE period so AMAT/MOSAIC stay frozen inside
    // an OpenMP region; barriers stay serial.
    const int chunk_size =
        want_periodic_postref
            ? std::max(1, state_.postrefine_period)
            : (last - first + 1);
    if (multi && nproc > 1) {
        std::cout << "  NPROC: PROCESS OpenMP " << nproc
                  << " thread(s), chunk=" << chunk_size << '\n';
    }

    struct FrameOutcome {
        diffraction::ProcessResult result{};
        crystal::CrystalMetadata crystal{};
        ProcessImageStats stats{};
        std::string error;
        bool ok{false};
    };

    // Stratified peak-box capture (PROFILE SHOEBOX). With HOLDOUT ON, only
    // eval blocks contribute (leakage-free). With HOLDOUT OFF, all frames
    // contribute — for short non-holdout screens of a fitting change.
    if (state_.profile_shoebox) {
        diffraction::ProfileShoeboxCollector::Config scfg;
        scfg.target_total = state_.profile_shoebox_target;
        scfg.phi_margin = state_.profile_shoebox_margin;
        scfg.have_cell = state_.has_cell;
        if (state_.has_cell) {
            scfg.cell = state_.cell;
        }
        const double px = image0.metadata.pixel_size_x_mm > 0.0
                              ? image0.metadata.pixel_size_x_mm
                              : 0.075;
        const double py = image0.metadata.pixel_size_y_mm > 0.0
                              ? image0.metadata.pixel_size_y_mm
                              : 0.075;
        const double bx_mm = state_.has_beam ? state_.beam_x_mm
                                            : image0.metadata.beam_x_mm;
        const double by_mm = state_.has_beam ? state_.beam_y_mm
                                            : image0.metadata.beam_y_mm;
        scfg.beam_x_px = bx_mm / px;
        scfg.beam_y_px = by_mm / py;
        const int t = std::max(1, scfg.target_total);
        scfg.quota_low = (t * 18) / 30;
        scfg.quota_mid = (t * 8) / 30;
        scfg.quota_high = (t * 4) / 30;
        scfg.quota_other =
            std::max(0, t - scfg.quota_low - scfg.quota_mid - scfg.quota_high);
        shoebox_collector =
            std::make_unique<diffraction::ProfileShoeboxCollector>(scfg);
        std::cout << "  PROFILE SHOEBOX: target " << t
                  << " (low/mid/high/other "
                  << scfg.quota_low << '/' << scfg.quota_mid << '/'
                  << scfg.quota_high << '/' << scfg.quota_other
                  << "), φ margin ±" << scfg.phi_margin
                  << (state_.profile_holdout ? " [eval blocks only]"
                                             : " [all frames; screen mode]")
                  << '\n';
    }

    // Standard-profile learners pooled across every block so far (read-only
    // inside the OpenMP region), as MOSFLM / XDS average over a block of
    // images rather than one frame.
    //
    // Pooling only the previous ~25 frames starves the outer shells. On
    // thaumatin, at the learn_min_isigi = 3 this path sets, the learner rate
    // is 28.2 per frame at 4-3 Å but 4.93 at 1.80-1.65 Å, 1.57 at
    // 1.65-1.50 Å, 0.14 at 1.50-1.40 Å and 0.01 beyond. A 25-frame window
    // therefore yields 123, 39, 3.5 and 0.25 learners over the whole
    // detector annulus -- which the n_bins_x × n_bins_y tiling then splits
    // 25 ways, so no outer tile reaches the 32 a slot needs. Every
    // reflection beyond ~1.8 Å was fitted with the global profile, which
    // the 3-4 Å spots dominate, and ΣIPR/ΣI fell to 0.55 by 1.4 Å
    // (COMPARISON_PLAN Stage 4 step 1).
    std::shared_ptr<const diffraction::ProfileAccumulator> profile_prior;
    const auto pool_profiles = [&](const auto& outs) {
        auto acc = std::make_shared<diffraction::ProfileAccumulator>();
        for (const auto& o : outs) {
            if (o.ok) {
                acc->add(o.result.profile_learned);
            }
        }
        if (profile_prior) {
            acc->add(*profile_prior);
        }
        if (!acc->empty()) {
            profile_prior = std::move(acc);
        }
    };

    // Integrate frames [chunk0, chunk1] in parallel with frozen geometry
    // (state_ must not mutate inside the OpenMP region).
    const auto integrate_frames = [&](int chunk0, int chunk1, double chunk_sigmab,
                                      double chunk_sigmar,
                                      bool capture_shoebox = false,
                                      bool cancel_on_error = false) {
        const int n_chunk = chunk1 - chunk0 + 1;
        std::vector<FrameOutcome> outcomes(
            static_cast<std::size_t>(n_chunk)
        );
        // Lowest frame number that has thrown, for callers whose consumer
        // aborts the run on the first bad frame (PROCESS, REINTEGRATE).
        // Frames ABOVE it are skipped; frames below still run, so the
        // consumer reaches the real failure first and reports its message
        // unchanged. The probe and pre-passes tolerate bad frames with
        // `continue` and must not cancel: they pass cancel_on_error=false.
        util::FailureGate gate;
#if defined(PROCESSINGLAB_HAS_OPENMP) && PROCESSINGLAB_HAS_OPENMP
#pragma omp parallel for num_threads(nproc) schedule(dynamic, 1) \
    if (nproc > 1 && n_chunk > 1)
#endif
        for (int frame = chunk0; frame <= chunk1; ++frame) {
            const std::size_t i =
                static_cast<std::size_t>(frame - chunk0);
            FrameOutcome& outc = outcomes[i];
            if (cancel_on_error && gate.cancelled(frame)) {
                outc.ok = false;
                outc.error = "cancelled: an earlier frame failed";
                outc.stats.ier = -1;
                outc.stats.sigmab = chunk_sigmab;
                outc.stats.sigmar = chunk_sigmar;
                continue;
            }
            try {
                const auto img_path =
                    resolve_image_path(image_override, frame);
                // Frame `first` is reused from the pre-read, so it is not
                // timed: counting a cache hit as a read would flatter the
                // read column by one frame per chunk.
                const auto image =
                    (frame == first)
                        ? image0
                        : image::read_diffraction_image(img_path, frame);
                auto req = [&] {
                    const util::ScopedStage probe(util::Stage::Request);
                    return make_process_request(image, frame);
                }();
                req.profile.prior = profile_prior;
                if (capture_shoebox && shoebox_collector) {
                    req.profile.shoebox_collector = shoebox_collector.get();
                    req.profile.shoebox_batch = frame;
                }
                outc.crystal = req.crystal;
                diffraction::ProcessPipeline local_pipe;
                auto one = [&] {
                    const util::ScopedStage probe(util::Stage::Integrate);
                    return local_pipe.run(req);
                }();
                outc.stats =
                    make_process_image_stats(one, chunk_sigmab, chunk_sigmar);
                outc.result = std::move(one);
                outc.ok = true;
            } catch (const std::exception& ex) {
                outc.ok = false;
                outc.error = ex.what();
                outc.stats.ier = -1;
                outc.stats.sigmab = chunk_sigmab;
                outc.stats.sigmar = chunk_sigmar;
                gate.record_failure(frame);
            }
        }
        return outcomes;
    };

    // Positional refinement inputs gathered over each POSTREFINE period.
    std::vector<refinement::PositionalObservation> posref_obs;
    // Rocking mode: recent slices (rows) for summation before refinement;
    // the margin keeps reflections that straddle a period boundary.
    std::vector<crystal::MosflmReflection> window_rows;
    constexpr int k_window_margin = 40;
    // Observations pooled over the sweep for the cell (RefineScope::Sweep):
    // at most this many per block, refined every few blocks once they span
    // enough rotation to fix the cell's shape.
    std::vector<refinement::PositionalObservation> sweep_obs;
    constexpr std::size_t k_sweep_per_block = 400;
    constexpr int k_sweep_every_blocks = 4;
    constexpr double k_sweep_min_span_deg = 15.0;
    int blocks_refined = 0;

    // XDS IDXREF-style start: refine orientation, cell, distance, beam and
    // tilt/twist on the FINDSPOTS spots before any frame is integrated or
    // the measurement box is sized. Box centroids are pulled toward a
    // prediction that is a few pixels off, so refining on them alone
    // converges slowly (thaumatin: distance +0.07 mm per 25-frame block,
    // tilt/twist held at 0 for 100 frames) while early frames lose intensity
    // outside the box.
    // PROFILE 3D now reaches this too, and needs to: with the autoindex
    // geometry the pre-pass below found 296 strong spots instead of 1796,
    // too few to form the regional statistics, so half_box_max stayed unset
    // and the box fell back to the beam-centre mean. The pre-pass is
    // designed to run after this refinement.
    if (multi && want_periodic_postref) {
        const auto spt_name = !state_.autoindex.spot_file.empty() ? state_.autoindex.spot_file
                                                                   : state_.findspots.spot_file;
        const auto spt = spt_name.empty() ? spt_name : output_path(state_, spt_name);
        std::error_code ec;
        if (!spt.empty() && std::filesystem::exists(spt, ec)) {
            try {
                const auto spots = indexing::SpotList::read_spt(spt);
                // A second cycle re-indexes with the refined geometry, which
                // brings in the spots the starting geometry misplaced.
                for (int cycle = 1; cycle <= 2; ++cycle) {
                    const auto req = make_process_request(image0, first);
                    const auto& d = req.detector;
                    const double osc = req.scan.phi_end_deg - req.scan.phi_start_deg;
                    auto obs = spot_list_observations(
                        spots, state_, d.wavelength_A, d.distance_mm, req.integration.image_beam_x_mm,
                        req.integration.image_beam_y_mm, d.pixel_size_x_mm, d.pixel_size_y_mm, d.yscale,
                        std::max(osc, 0.05)
                    );
                    const double px = d.pixel_size_x_mm > 0.0 ? d.pixel_size_x_mm : 0.075;
                    const double py = d.pixel_size_y_mm > 0.0 ? d.pixel_size_y_mm : px;
                    obs = stratify_by_radius(
                        obs, req.integration.image_beam_x_mm / px,
                        req.integration.image_beam_y_mm / py
                    );
                    double phi_lo = std::numeric_limits<double>::infinity();
                    double phi_hi = -phi_lo;
                    for (const auto& o : obs) {
                        phi_lo = std::min(phi_lo, o.phi_deg);
                        phi_hi = std::max(phi_hi, o.phi_deg);
                    }
                    std::ostringstream label;
                    label << std::fixed << std::setprecision(1) << "spot range cycle " << cycle << ", "
                          << obs.size() << " of " << spots.spots.size() << " spots in "
                          << spt.filename().string() << " indexed, φ " << phi_lo << "–" << phi_hi << "°";
                    if (!refine_geometry_positional(
                            state_, obs, d, req.integration.image_beam_x_mm,
                            req.integration.image_beam_y_mm, label.str(), RefineScope::Global
                        )) {
                        break;
                    }
                }
            } catch (const std::exception& ex) {
                std::cerr << " *** WARNING **   SPOT-RANGE REFINE: " << ex.what() << '\n';
            }
        }
    }

    // Measurement box from the spots (MOSFLM raster / XDS spot size) unless
    // PEAKHALF is set: integrate the first chunk with the provisional box
    // and size the peak region from the average strong-spot profile, pooled
    // over the block so detector-corner σ (not just the beam-centre mean)
    // is represented.
    if (state_.peak_half_px < 1 && state_.spot_peak_half_px < 1) {
        const int probe_last =
            std::min(first + std::max(chunk_size, 10) - 1, last);
        const auto probe = integrate_frames(first, probe_last, sigmab, sigmar);
        diffraction::SpotExtentEstimator est;
        {
            // Bin strong spots by distance from the rotation axis (tails
            // lengthen with it) for the aperture correction.
            const DetectorGeometry gdet = process_limit_detector(state_, image0.metadata);
            double bx = 0.0;
            double by = 0.0;
            process_panel_beam(state_, image0.metadata, gdet, bx, by);
            // Detector omega 270 / 90: axis along the fast (column) direction.
            const double om = std::fmod(std::fabs(image0.metadata.rotation_axis_omega_deg), 180.0);
            est.set_axis({bx / std::max(gdet.pixel_size_x_mm, 1e-9), by / std::max(gdet.pixel_size_y_mm, 1e-9),
                          std::fabs(om - 90.0) < 45.0},
                         image0.metadata.width, image0.metadata.height);
            // 5×5 detector grid for regional σ (box size) and a 2D aperture
            // (3×3 was too coarse for corner vs centre variation on Eiger).
            est.set_grid(5, 5, image0.metadata.width, image0.metadata.height);
            // Spot width grows with 2θ, and one of those 25 tiles spans a
            // wide range of it, so also bin by distance from the beam
            // centre: that curve is what PROFILE WIDTHNORM rescales along.
            const double bcol = bx / std::max(gdet.pixel_size_x_mm, 1e-9);
            const double brow = by / std::max(gdet.pixel_size_y_mm, 1e-9);
            double rmax = 0.0;
            for (const double c : {0.0, static_cast<double>(image0.metadata.width)}) {
                for (const double r : {0.0, static_cast<double>(image0.metadata.height)}) {
                    rmax = std::max(rmax, std::hypot(c - bcol, r - brow));
                }
            }
            est.set_beam_radial(bcol, brow, 32, rmax);
            if (state_.divbox_gradient) {
                est.set_divergence_gradient(
                    gdet.distance_mm,
                    std::max(gdet.pixel_size_x_mm, 1e-9)
                );
            }
        }
        for (std::size_t k = 0; k < probe.size(); ++k) {
            if (!probe[k].ok) {
                continue;
            }
            std::vector<std::pair<double, double>> centres;
            std::vector<std::pair<double, double>> others;
            for (const auto& r : probe[k].result.mosflm_reflections) {
                // The slice on the frame holding the calculated φ is the
                // spot's centre. Not FRACTIONCALC ≥ 0.5: with a rocking curve
                // wider than two frames (MOSAIC 1.04° on 0.2° frames) no
                // slice reaches it, no spot was measured, and the box fell
                // back to half SEPARATION (3×3 px on a Pilatus).
                const bool centre = std::isfinite(r.phi_obs) && std::isfinite(r.rot)
                                        ? std::fabs(static_cast<double>(r.phi_obs) - r.rot) <= 0.5 * osc_log
                                        : r.fractioncalc >= 0.5f;
                (centre ? centres : others).emplace_back(r.xdet, r.ydet);
            }
            const int frame = first + static_cast<int>(k);
            if (frame == first) {
                est.add(image0, centres, &others);
            } else {
                est.add(
                    image::read_diffraction_image(resolve_image_path(image_override, frame), frame),
                    centres, &others
                );
            }
        }
        const auto ext = est.result();
        if (!ext) {
            std::cerr << " *** WARNING **   MEASUREMENT BOX: no strong spots measured on frames " << first << "–"
                      << probe_last << "; peak box ±" << sizing_fallback_half_px(state_, image0.metadata)
                      << " px from SEPARATION (set PEAKHALF if spots are larger)\n";
        }
        if (ext) {
            // Prefer the high-σ detector region (corners) when available so
            // the box is sized for integration-time extents, not the beam-
            // centre mean of the short pre-pass alone.
            const int half = std::clamp(
                ext->half_box_max > 0 ? ext->half_box_max : ext->half_box, 2, 14
            );
            state_.spot_peak_half_px = half;
            std::cout << std::fixed << std::setprecision(2)
                      << "  MEASUREMENT BOX: " << ext->n_spots << " strong spots on "
                      << probe.size() << " frame(s), sigma " << ext->sigma_x << " x "
                      << ext->sigma_y << " px";
            if (ext->half_box_max > ext->half_box) {
                std::cout << " (region max " << ext->sigma_max << " px)";
            }
            std::cout << " → peak ±(2σ̄ + 1) = " << 2 * half + 1 << "x"
                      << 2 * half + 1 << '\n';
            // Seed SIGMAB from the spot's angular width on the detector
            // (σ_px · pixel / distance). DIVH/DIVV are full-angles; the IMAGE
            // SIGMAB column prints half of that as the e.s.d.
            if (state_.auto_sigma_msd && !state_.has_divergence) {
                const DetectorGeometry gdet =
                    process_limit_detector(state_, image0.metadata);
                const double sigma_px =
                    0.5 * (ext->sigma_x + ext->sigma_y);
                const double px_mm = 0.5 * (gdet.pixel_size_x_mm +
                                           gdet.pixel_size_y_mm);
                const double dist =
                    std::max(state_.distance_mm, 1e-3);
                constexpr double kRad2Deg = 180.0 / 3.14159265358979323846;
                // Geometric σ_px→angle under-reads XDS SIGMAB (~0.025 vs
                // 0.015 on thaumatin); 1.6× brings it into the XDS band.
                constexpr double kSigmabGeomScale = 1.6;
                const double sigmab_esd = std::clamp(
                    kSigmabGeomScale * sigma_px * px_mm / dist * kRad2Deg,
                    0.010, 0.10
                );
                state_.divh_deg = 2.0 * sigmab_esd;
                state_.divv_deg = 2.0 * sigmab_esd;
                state_.has_divergence = true;
                sigmab = sigmab_esd;
                std::cout << std::setprecision(3)
                          << "  AUTOSIGMA: SIGMAB=" << sigmab_esd
                          << " deg from spot sigma " << std::setprecision(2)
                          << sigma_px << " px (DIVH=DIVV="
                          << std::setprecision(3) << state_.divh_deg
                          << ")\n";
            }
            if (const auto rs = est.sigma_radial()) {
                state_.radial_sigma = rs;
                if (state_.profile_width_norm) {
                    std::cout << "  RADIAL SIGMA: spot sigma by distance from"
                              << " the beam, reference " << std::setprecision(2)
                              << rs->sigma_overall << " px, gamma "
                              << state_.profile_width_gamma << ", "
                              << rs->n_measured << " of " << rs->sigma.size()
                              << " bins measured (rest extrapolated):\n   ";
                    for (std::size_t i = 0; i < rs->sigma.size(); ++i) {
                        if (rs->sigma[i] <= 0.0) {
                            continue;
                        }
                        std::cout << " " << std::setprecision(0)
                                  << (static_cast<double>(i) + 0.5) /
                                         static_cast<double>(rs->sigma.size()) *
                                         rs->r_max
                                  << "px=" << std::setprecision(2) << rs->sigma[i];
                    }
                    std::cout << "\n";
                }
            }
            if (const auto hb = est.half_box_map()) {
                state_.half_box_map = hb;
                std::cout << "  REGIONAL BOX: " << hb->n_bins_x << "x"
                          << hb->n_bins_y << " half-box map";
                int lo = hb->fallback;
                int hi = hb->fallback;
                for (int hbox : hb->half_box) {
                    lo = std::min(lo, hbox);
                    hi = std::max(hi, hbox);
                }
                std::cout << " [" << 2 * lo + 1 << ".." << 2 * hi + 1
                          << " px]";
                // Say which fill the unsampled tiles got, so a run is not
                // ambiguous about it.
                std::cout << (state_.divbox_gradient
                                  ? " (DIVBOX: unsampled tiles scaled along"
                                    " |r|^2/D)"
                                  : "")
                          << "\n";
            }
            const auto ap =
                state_.half_box_map
                    ? est.aperture(*state_.half_box_map)
                    : est.aperture(half);
            if (ap && state_.aperture_correction) {
                // Long spot tails fall outside a box sized for precision;
                // intensities are divided by the enclosed fraction.
                std::cout << "  APERTURE CORRECTION: the " << 2 * half + 1
                          << "x" << 2 * half + 1
                          << " box holds this fraction of a spot's flux";
                if (ap->n_bins_x > 1 && ap->n_bins_y > 1) {
                    std::cout << " on a " << ap->n_bins_x << "x" << ap->n_bins_y
                              << " detector grid (strong spots per cell):\n   ";
                } else {
                    std::cout << ", by distance from the rotation axis"
                              << " (strong spots per bin):\n   ";
                }
                for (std::size_t i = 0; i < ap->fraction.size(); ++i) {
                    std::cout << ' ' << std::setprecision(3) << ap->fraction[i]
                              << " (" << ap->n_spots[i] << ')';
                }
                std::cout << "; overall " << ap->overall << '\n';
                state_.aperture = ap;
            }
        }
    }

    if (state_.profile_3d) {
        run_process_profile_3d(
            *this,
            acc,
            crystal,
            n_frames,
            image_override,
            image0,
            path0,
            first,
            last,
            osc_log,
            sigmab,
            sigmar
        );
    } else {

    // MOSFLM-style pre-refinement: refine geometry on the first block (two
    // cycles) before any frame is kept, so early batches are not integrated
    // with the autoindex geometry.
    if (multi && want_periodic_postref) {
        const int pre1 = std::min(first + chunk_size - 1, last);
        for (int cycle = 1; cycle <= 2; ++cycle) {
            auto pre = integrate_frames(first, pre1, sigmab, sigmar);
            pool_profiles(pre);
            std::vector<refinement::PositionalObservation> obs;
            std::vector<crystal::MosflmReflection> slices;
            const FrameOutcome* any = nullptr;
            for (std::size_t k = 0; k < pre.size(); ++k) {
                const auto& o = pre[k];
                if (!o.ok) {
                    continue;
                }
                any = &o;
                if (state_.rocking_model) {
                    for (auto row : o.result.mosflm_reflections) {
                        row.batch = first + static_cast<int>(k);
                        slices.push_back(row);
                    }
                } else {
                    collect_positional_observations(o.result, obs);
                }
            }
            if (state_.rocking_model) {
                if (estimate_rocking_width(state_, slices, osc_log)) {
                    sigmar = state_.mosaic_deg;
                }
                sigmab = state_.has_divergence
                             ? 0.5 * std::max(state_.divh_deg, state_.divv_deg)
                             : 0.0;
                const auto summed = diffraction::sum_partial_slices(std::move(slices));
                collect_summed_observations(summed, osc_log, obs);
            }
            if (any != nullptr) {
                const auto& dpre = any->result.detector;
                const double px = dpre.pixel_size_x_mm > 0.0 ? dpre.pixel_size_x_mm : 0.075;
                const double py = dpre.pixel_size_y_mm > 0.0 ? dpre.pixel_size_y_mm : px;
                obs = stratify_by_radius(
                    obs, any->result.image_beam_x_mm / px,
                    any->result.image_beam_y_mm / py
                );
            }
            if (any == nullptr ||
                !refine_geometry_positional(
                    state_, obs, any->result.detector,
                    any->result.image_beam_x_mm, any->result.image_beam_y_mm,
                    "pre-refine cycle " + std::to_string(cycle)
                )) {
                break;
            }
        }
    }

    for (int chunk0 = first; chunk0 <= last; chunk0 += chunk_size) {
        const int chunk1 = std::min(chunk0 + chunk_size - 1, last);
        const int n_chunk = chunk1 - chunk0 + 1;
        // 1-based PROCESS block index for PROFILE HOLDOUT: odd = train
        // (learn+fit), even = evaluate (fit from frozen prior only).
        const int block_idx =
            (chunk0 - first) / std::max(1, chunk_size) + 1;
        const bool holdout_eval =
            state_.profile_holdout && (block_idx % 2 == 0);
        if (multi && n_chunk > 1) {
            std::cout << "  PROCESS: frames " << chunk0 << "-" << chunk1
                      << " (nproc=" << nproc << ")";
            if (state_.profile_holdout) {
                std::cout << (holdout_eval ? " [HOLDOUT eval]"
                                           : " [HOLDOUT train]");
            }
            std::cout << " …" << std::flush;
        }
        // HOLDOUT ON → eval only; HOLDOUT OFF → every frame (screen).
        const bool capture_shoebox =
            static_cast<bool>(shoebox_collector) &&
            (!state_.profile_holdout || holdout_eval);
        auto outcomes = integrate_frames(
            chunk0, chunk1, sigmab, sigmar, capture_shoebox,
            /*cancel_on_error=*/true
        );
        if (!holdout_eval) {
            pool_profiles(outcomes);
        }
        if (multi && n_chunk > 1) {
            std::cout << " done\n";
        }

        // Serial: logging, append, postrefine, AUTOSIGMA (frame order).
        // Timed as one region: everything here runs on one thread, so the
        // sum IS the wall time it costs, and it is the part NPROC cannot
        // shrink.
        const util::ScopedStage collect_probe(util::Stage::Collect);
        for (int frame = chunk0; frame <= chunk1; ++frame) {
            if (!batch_header_printed ||
                (frame - batch_first) >= k_log_batch) {
                if (batch_header_printed) {
                    diffraction::write_profile_log(std::cout, batch_profile);
                    batch_profile = {};
                    print_process_batch_footer(batch_integrated, state_);
                    print_batch_data_quality(
                        acc, crystal, state_, first, frame - 1, scan_lo,
                        scan_hi
                    );
                    if (!autosigma_done && state_.auto_sigma_msd &&
                        !state_.rocking_model) {
                        autosigma_done = auto_estimate_sigma_msd(
                            state_, acc, osc_log
                        );
                        sigmar = state_.mosaic_deg;
                        sigmab = state_.has_divergence
                                     ? 0.5 * std::max(
                                           state_.divh_deg, state_.divv_deg
                                       )
                                     : 0.0;
                    }
                    batch_integrated = 0;
                    batch_first = frame;
                }
                const int batch_last =
                    std::min(batch_first + k_log_batch - 1, last);
                print_process_batch_banner(
                    batch_first, batch_last,
                    /*print_symbols=*/!batch_header_printed,
                    util::openmp_enabled() ? nproc : 1
                );
                batch_header_printed = true;
            }

            const std::size_t i =
                static_cast<std::size_t>(frame - chunk0);
            FrameOutcome& outc = outcomes[i];
            if (!outc.ok) {
                print_process_image_row(frame, outc.stats);
                std::cout << " *** IER=-1: " << outc.error << "\n";
                throw std::runtime_error(outc.error);
            }
            batch_integrated += outc.stats.n_integrated;
            if (n_frames == 0) {
                crystal = outc.crystal;
            }
            state_.mosaic_trace_frame = frame;
            state_.mosaic_trace_newald = outc.stats.newald;
            if (want_periodic_postref) {
                const int period = std::max(1, state_.postrefine_period);
                const bool due =
                    state_.enable_postrefinement
                        ? ((frame - first) % period == 0)
                        : ((frame - first) % period == period - 1 ||
                           frame == last);
                if (state_.rocking_model) {
                    for (auto row : outc.result.mosflm_reflections) {
                        row.batch = frame;
                        window_rows.push_back(row);
                    }
                } else {
                    collect_positional_observations(outc.result, posref_obs);
                }
                if (due) {
                    if (state_.rocking_model) {
                        // Sum the slices seen so far; complete reflections
                        // give observed φ + centroid (and the rocking width).
                        if (estimate_rocking_width(state_, window_rows, osc_log)) {
                            sigmar = state_.mosaic_deg;
                        }
                        sigmab = state_.has_divergence
                                     ? 0.5 * std::max(
                                           state_.divh_deg, state_.divv_deg
                                       )
                                     : 0.0;
                        const auto summed =
                            diffraction::sum_partial_slices(window_rows);
                        collect_summed_observations(summed, osc_log, posref_obs);
                        const int keep_from = frame - period - k_window_margin;
                        std::erase_if(window_rows, [&](const auto& r) {
                            return r.batch <= keep_from;
                        });
                    }
                    refine_geometry_positional(
                        state_, posref_obs, outc.result.detector,
                        outc.result.image_beam_x_mm,
                        outc.result.image_beam_y_mm,
                        "frames " + std::to_string(frame - period + 1) + "-" +
                            std::to_string(frame),
                        RefineScope::Block
                    );
                    // Pool an even sample of the block for a post-PROCESS
                    // wide-φ cell refine (+ optional reintegrate). Live
                    // Sweep updates during streaming remain opt-in
                    // (``REFINE SWEEPLIVE``) — they mis-integrate.
                    {
                        const std::size_t stride =
                            posref_obs.size() / k_sweep_per_block + 1;
                        for (std::size_t j = 0; j < posref_obs.size();
                             j += stride) {
                            sweep_obs.push_back(posref_obs[j]);
                        }
                    }
                    posref_obs.clear();
                    const double span_deg = (frame - first + 1) * osc_log;
                    ++blocks_refined;
                    if (state_.refine_sweep_live && state_.refine_cell &&
                        blocks_refined % k_sweep_every_blocks == 0 &&
                        span_deg >= k_sweep_min_span_deg) {
                        refine_geometry_positional(
                            state_, sweep_obs, outc.result.detector,
                            outc.result.image_beam_x_mm,
                            outc.result.image_beam_y_mm,
                            "sweep, frames " + std::to_string(first) + "-" +
                                std::to_string(frame),
                            RefineScope::Sweep
                        );
                    }
                }
            }
            print_process_image_row(frame, outc.stats);
            scan_lo = std::min(scan_lo, outc.result.scan.phi_start_deg);
            scan_hi = std::max(scan_hi, outc.result.scan.phi_end_deg);
            state_.process_phi_covered_deg =
                std::max(0.0, scan_hi - scan_lo);
            batch_profile.add(outc.result.profile_log);
            batch_eps.add(outc.result.eps_log);
            append_process_result(
                acc, std::move(outc.result), frame, holdout_eval
            );
            ++n_frames;
        }
    }

    if (batch_header_printed) {
        diffraction::write_profile_log(std::cout, batch_profile);
        print_process_batch_footer(batch_integrated, state_);
    }
    // Sweep-cumulative, printed once: the outer 2theta bins would be empty
    // in a per-batch table (COMPARISON_PLAN records 0.01 learners/frame
    // beyond 1.4 A), and flatness is the whole measurement.
    diffraction::write_eps_log(std::cout, batch_eps);

    // Post-sweep wide-φ cell: refine once the full rotation is in hand.
    // Reintegrate only when the cell actually moves — on thaumatin block
    // refine already holds ~57.938 Å (XDS 57.929), so a no-op is expected.
    if (multi && state_.refine_cell && !state_.profile_3d &&
        !sweep_obs.empty() && (scan_hi - scan_lo) >= k_sweep_min_span_deg) {
        const UnitCell cell_before = state_.cell;
        const double dist_before = state_.distance_mm;
        // Use last frame's detector/beam from state (already updated).
        DetectorGeometry det_end = process_limit_detector(state_, image0.metadata);
        double bx = 0.0;
        double by = 0.0;
        process_panel_beam(state_, image0.metadata, det_end, bx, by);
        det_end.beam_x_mm = 0.0;
        det_end.beam_y_mm = 0.0;
        const bool swept = refine_geometry_positional(
            state_, sweep_obs, det_end, bx, by,
            "post-sweep cell, frames " + std::to_string(first) + "-" +
                std::to_string(last),
            RefineScope::Sweep
        );
        const double dcell =
            std::fabs(state_.cell.a - cell_before.a) +
            std::fabs(state_.cell.b - cell_before.b) +
            std::fabs(state_.cell.c - cell_before.c);
        if (!swept || dcell < 0.05) {
            std::cout << std::fixed << std::setprecision(3)
                      << "  REINTEGRATE: skipped (post-sweep |Δcell|="
                      << dcell << " Å; block cell already stable)\n";
        } else {
            std::cout << std::fixed << std::setprecision(3)
                      << "  REINTEGRATE: cell "
                      << cell_before.a << " " << cell_before.b << " "
                      << cell_before.c << " → " << state_.cell.a << " "
                      << state_.cell.b << " " << state_.cell.c
                      << " (|Δ|=" << dcell << " Å); re-running PROCESS\n";
            (void)dist_before;
            acc = {};
            n_frames = 0;
            batch_header_printed = false;
            batch_integrated = 0;
            batch_first = first;
            batch_profile = {};
            window_rows.clear();
            posref_obs.clear();
            scan_lo = 1e300;
            scan_hi = -1e300;
            state_.process_phi_covered_deg = 0.0;
            state_.mosaic_trace.clear();
            state_.mosaic_schedule.clear();
            // Drop first-pass learners so PROFILE HOLDOUT stays leakage-free.
            profile_prior.reset();
            // Fresh shoebox sample from the reintegrated eval fits.
            if (shoebox_collector) {
                shoebox_collector =
                    std::make_unique<diffraction::ProfileShoeboxCollector>(
                        shoebox_collector->config()
                    );
            }
            // Keep MOSAIC / divergence; geometry already updated.
            // Honor PROFILE HOLDOUT on reintegrate too (same odd/even split).
            for (int chunk0 = first; chunk0 <= last; chunk0 += chunk_size) {
                const int chunk1 = std::min(chunk0 + chunk_size - 1, last);
                const int n_chunk = chunk1 - chunk0 + 1;
                const int block_idx =
                    (chunk0 - first) / std::max(1, chunk_size) + 1;
                const bool holdout_eval =
                    state_.profile_holdout && (block_idx % 2 == 0);
                if (n_chunk > 1) {
                    std::cout << "  REINTEGRATE: frames " << chunk0 << "-"
                              << chunk1 << " (nproc=" << nproc << ")";
                    if (state_.profile_holdout) {
                        std::cout << (holdout_eval ? " [HOLDOUT eval]"
                                                   : " [HOLDOUT train]");
                    }
                    std::cout << " …" << std::flush;
                }
                const bool capture_shoebox =
                    static_cast<bool>(shoebox_collector) &&
                    (!state_.profile_holdout || holdout_eval);
                auto outcomes = integrate_frames(
                    chunk0, chunk1, sigmab, sigmar, capture_shoebox,
                    /*cancel_on_error=*/true
                );
                if (!holdout_eval) {
                    pool_profiles(outcomes);
                }
                if (n_chunk > 1) {
                    std::cout << " done\n";
                }
                for (int frame = chunk0; frame <= chunk1; ++frame) {
                    if (!batch_header_printed ||
                        (frame - batch_first) >= k_log_batch) {
                        if (batch_header_printed) {
                            diffraction::write_profile_log(
                                std::cout, batch_profile
                            );
                            batch_profile = {};
                            print_process_batch_footer(
                                batch_integrated, state_
                            );
                            batch_integrated = 0;
                            batch_first = frame;
                        }
                        const int batch_last =
                            std::min(batch_first + k_log_batch - 1, last);
                        print_process_batch_banner(
                            batch_first, batch_last,
                            /*print_symbols=*/!batch_header_printed,
                            util::openmp_enabled() ? nproc : 1
                        );
                        batch_header_printed = true;
                    }
                    const std::size_t i =
                        static_cast<std::size_t>(frame - chunk0);
                    FrameOutcome& outc = outcomes[i];
                    if (!outc.ok) {
                        throw std::runtime_error(outc.error);
                    }
                    batch_integrated += outc.stats.n_integrated;
                    if (n_frames == 0) {
                        crystal = outc.crystal;
                    }
                    print_process_image_row(frame, outc.stats);
                    scan_lo =
                        std::min(scan_lo, outc.result.scan.phi_start_deg);
                    scan_hi =
                        std::max(scan_hi, outc.result.scan.phi_end_deg);
                    batch_profile.add(outc.result.profile_log);
                    batch_eps.add(outc.result.eps_log);
                    append_process_result(
                        acc, std::move(outc.result), frame, holdout_eval
                    );
                    ++n_frames;
                }
            }
            if (batch_header_printed) {
                diffraction::write_profile_log(std::cout, batch_profile);
                print_process_batch_footer(batch_integrated, state_);
            }
            diffraction::write_eps_log(std::cout, batch_eps);
        }
    }
    }  // !profile_3d
    // Rocking mode: MOSFLM partials summation → one row per reflection.
    if (state_.rocking_model && !state_.profile_3d &&
        !acc.mosflm_reflections.empty()) {
        const std::size_t n_slices = acc.mosflm_reflections.size();
        std::size_t n_overlap_sum = 0;
        std::vector<crystal::MosflmReflection> dropped_overlap;
        acc.mosflm_reflections = diffraction::sum_partial_slices(
            std::move(acc.mosflm_reflections), {}, &n_overlap_sum,
            &dropped_overlap
        );
        acc.n_omit_overlap_sum += n_overlap_sum;
        acc.n_omitted += n_overlap_sum;
        for (const auto& r : dropped_overlap) {
            acc.omit_events.push_back(
                {r.xdet, r.ydet, r.batch, static_cast<std::uint8_t>(4)}
            );
        }
        // Sweeps: a reflection centred outside the integrated φ range with
        // less than half its rocking curve recorded reads far low (thaumatin:
        // median FRACTIONCALC 0.06). Single images keep all their partials.
        const std::size_t n_out =
            !multi ? 0
                   : std::erase_if(acc.mosflm_reflections, [&](const auto& r) {
                         return (r.rot < scan_lo || r.rot > scan_hi) &&
                                r.fractioncalc < 0.5f;
                     });
        acc.n_omitted += n_out;
        acc.n_omit_sweep_edge += n_out;
        acc.mtz_reflections.clear();
        acc.mtz_reflections.reserve(acc.mosflm_reflections.size());
        for (const auto& r : acc.mosflm_reflections) {
            acc.mtz_reflections.push_back({r.h, r.k, r.l, r.intensity, r.sigma});
        }
        std::cout << "  PARTIALS: summed " << n_slices << " slices into "
                  << acc.mosflm_reflections.size() << " reflections ("
                  << n_overlap_sum << " all-overlap dropped, " << n_out
                  << " mostly unrecorded, centred outside phi " << scan_lo << "-"
                  << scan_hi << " dropped)\n";
    }
    print_process_run_summary(
        acc, first, last, n_frames, crystal, state_.dmax_A, state_.dmin_A
    );
    // Stage 3 omit ledger: XY+frame of every dropped prediction/sum.
    {
        const auto path = output_path(state_, "process_omits.csv");
        std::ofstream ofs(path);
        if (ofs) {
            ofs << "batch,xdet,ydet,reason\n";
            for (const auto& e : acc.omit_events) {
                ofs << e.batch << ',' << e.xdet << ',' << e.ydet << ','
                    << static_cast<int>(e.reason) << '\n';
            }
            std::cout << "  OMIT ledger: " << acc.omit_events.size()
                      << " events → \"" << path.string() << "\"\n";
        }
    }
    // Per-observation profile-fit diagnostics (source slot, volumes, GOF).
    // Not part of the Aimless MTZ; side CSV for held-out I vs IPR analysis.
    {
        const auto path = output_path(state_, "profile_fit.csv");
        std::ofstream ofs(path);
        if (ofs) {
            const auto source_name =
                [](diffraction::ProfileSource s) -> const char* {
                using PS = diffraction::ProfileSource;
                switch (s) {
                    case PS::Seed:
                        return "seed";
                    case PS::Local:
                        return "local";
                    case PS::Ring:
                        return "ring";
                    case PS::NearestRing:
                        return "nearest_ring";
                    case PS::Global:
                        return "global";
                }
                return "global";
            };
            ofs << "batch,h,k,l,x_mm,y_mm,xobs_px,yobs_px,"
                   "I,SIGI,IPR,SIGIPR,profile_ok,source,nlearn,"
                   "pr3,p_valid,pr4_valid,gof,pkratio,"
                   "n_masked,n_overload,summation_invalid,holdout_eval\n";
            std::size_t n_rows = 0;
            for (const auto& po : acc.profile_observations) {
                if (!po.ok && !po.profile_ok) {
                    continue;
                }
                ofs << po.profile_batch << ',' << po.h << ',' << po.k << ','
                    << po.l << ',' << po.x_mm << ',' << po.y_mm << ','
                    << po.xobs_px << ',' << po.yobs_px << ','
                    << po.summation_intensity << ',' << po.summation_sigma
                    << ',' << po.profile_intensity << ',' << po.profile_sigma
                    << ',' << (po.profile_ok ? 1 : 0) << ','
                    << source_name(po.profile_source) << ','
                    << po.profile_nlearn << ',' << po.profile_pr3 << ','
                    << po.profile_p_valid << ',' << po.profile_pr4_valid << ','
                    << po.profile_gof << ',' << po.pkratio << ','
                    << po.n_masked << ',' << po.n_overload << ','
                    << (po.summation_invalid ? 1 : 0) << ','
                    << (po.profile_holdout_eval ? 1 : 0) << '\n';
                ++n_rows;
            }
            std::cout << "  PROFILE fit ledger: " << n_rows
                      << " rows → \"" << path.string() << "\"\n";
        }
    }
    // Held-out residual shoeboxes: expand ±φ margin, then write.
    if (shoebox_collector && !shoebox_collector->empty()) {
        const int margin = shoebox_collector->config().phi_margin;
        if (margin > 0) {
            diffraction::FrameCache cache(static_cast<std::size_t>(
                std::max(8, 2 * margin + 2)
            ));
            cache.put(
                resolve_image_path(image_override, first), first,
                image::DiffractionImage{image0}
            );
            const auto path_of = [&](int fr) {
                return resolve_image_path(image_override, fr);
            };
            for (auto& rec : shoebox_collector->records()) {
                const int half = rec.side / 2;
                const int nphi = 2 * margin + 1;
                const int npix = rec.side * rec.side;
                rec.D_stack.assign(
                    static_cast<std::size_t>(nphi * npix), 0.0f
                );
                rec.mask_stack.assign(
                    static_cast<std::size_t>(nphi * npix), 0
                );
                rec.nphi = nphi;
                const int centre = margin;
                for (int iphi = 0; iphi < nphi; ++iphi) {
                    const int frame = rec.peak_frame - margin + iphi;
                    if (frame < first || frame > last) {
                        continue;
                    }
                    std::shared_ptr<const image::DiffractionImage> img;
                    try {
                        img = cache.get(path_of(frame), frame);
                    } catch (const std::exception&) {
                        continue;
                    }
                    if (!img) {
                        continue;
                    }
                    const int w = img->metadata.width;
                    const int h = img->metadata.height;
                    for (int dr = -half; dr <= half; ++dr) {
                        for (int dc = -half; dc <= half; ++dc) {
                            const int col = rec.col0 + dc;
                            const int row = rec.row0 + dr;
                            const std::size_t j = static_cast<std::size_t>(
                                iphi * npix + (dr + half) * rec.side +
                                (dc + half)
                            );
                            if (col < 0 || row < 0 || col >= w || row >= h) {
                                continue;
                            }
                            const std::size_t src =
                                static_cast<std::size_t>(row) *
                                    static_cast<std::size_t>(w) +
                                static_cast<std::size_t>(col);
                            if (src >= img->pixels.size()) {
                                continue;
                            }
                            const auto raw = img->pixels[src];
                            rec.D_stack[j] = static_cast<float>(raw);
                            rec.mask_stack[j] = (raw >= 0) ? 1 : 0;
                        }
                    }
                    // Keep central D/mask consistent with the stack.
                    if (iphi == centre) {
                        for (int j = 0; j < npix; ++j) {
                            const std::size_t jj =
                                static_cast<std::size_t>(centre * npix + j);
                            rec.D[static_cast<std::size_t>(j)] =
                                rec.D_stack[jj];
                            rec.mask[static_cast<std::size_t>(j)] =
                                rec.mask_stack[jj];
                        }
                    }
                }
            }
        }
        const auto dir = output_path(state_, "profile_shoeboxes");
        shoebox_collector->write(dir);
    }
    // Mosaicity AUTOSIGMA trace (fit / EMA / applied / freeze).
    {
        const auto path = output_path(state_, "mosaic_trace.csv");
        std::ofstream ofs(path);
        if (ofs) {
            ofs << "phi,frame,fit_deg,ema_deg,applied_deg,frozen,n_ref,newald\n";
            for (const auto& r : state_.mosaic_trace) {
                ofs << r.phi_deg << ',' << r.frame << ',' << r.fit_deg << ','
                    << r.ema_deg << ',' << r.applied_deg << ',' << r.frozen
                    << ',' << r.n_ref << ',' << r.newald << '\n';
            }
            std::cout << "  MOSAIC trace: " << state_.mosaic_trace.size()
                      << " updates → \"" << path.string() << "\"\n";
        }
    }

    // MTZ cell = final (positionally refined, symmetry-constrained) cell.
    if (n_frames > 0) {
        crystal.cell = gemmi::UnitCell(
            state_.cell.a, state_.cell.b, state_.cell.c, state_.cell.alpha_deg,
            state_.cell.beta_deg, state_.cell.gamma_deg
        );
    }
    out.crystal = crystal;
    out.process = std::move(acc);
    state_.last_integrated_reflections = out.process.mosflm_reflections;
    state_.last_integrated_scans = out.process.batch_scans;

    std::string msg = "PROCESS complete frames " + std::to_string(first) +
                      "-" + std::to_string(last) + " (" +
                      std::to_string(n_frames) + " image(s))" +
                      "; integrated=" +
                      std::to_string(out.process.mtz_reflections.size());
    if (state_.profile_3d) {
        msg += "; PROFILE 3D NADD=" + std::to_string(
            diffraction::odd_nadd(state_.nadd <= 1 ? 5 : state_.nadd)
        );
    } else if (state_.nadd > 1 && !state_.image_template.empty() &&
               state_.enable_postrefinement) {
        msg += "; NADD=" + std::to_string(state_.nadd) +
               " reserved for joint refine";
    }
    out.message = std::move(msg);

    // CORRECT-lite: auto-write GXPARM.XDS after PROCESS (XDS GXPARM analogue).
    if (state_.auto_gxparm) {
        std::filesystem::path out_xparm = state_.xparm_out;
        if (out_xparm.empty()) {
            out_xparm = "GXPARM.XDS";
        }
        out_xparm = output_path(state_, out_xparm);
        try {
            const auto g = io::xparm_from_control(*this);
            io::write_xparm(out_xparm, g);
            state_.xparm_out = out_xparm;
            state_.has_xparm_out = true;
            std::cout << "  Wrote GXPARM: " << out_xparm << '\n';
        } catch (const std::exception& ex) {
            std::cerr << " *** WARNING **   GXPARM write failed: " << ex.what()
                      << '\n';
        }
    }

    if (state_.stage_timing) {
        using util::Stage;
        using util::StageAccount;
        const double wall = std::chrono::duration<double>(
                                std::chrono::steady_clock::now() -
                                stage_wall_t0
                            ).count();
        const auto sec = [](Stage st) {
            return static_cast<double>(StageAccount::get(st)) * 1e-9;
        };
        const double read = sec(Stage::Read);
        const double wait = sec(Stage::HdfLockWait);
        const double held = sec(Stage::HdfLocked);
        const double dec = sec(Stage::Decode);
        const double req = sec(Stage::Request);
        const double itg = sec(Stage::Integrate);
        const double col = sec(Stage::Collect);
        // Read is inclusive of wait+held+decode, so the parallel total
        // counts it once and leaves the three as its breakdown.
        const double par = read + req + itg;
        const double denom = par > 0.0 ? par : 1.0;
        const auto row = [&](const char* name, double v, bool part) {
            std::cout << "  " << (part ? "    " : "  ") << std::left
                      << std::setw(part ? 18 : 22) << name << std::right
                      << std::fixed << std::setprecision(2) << std::setw(10)
                      << v << std::setw(8) << std::setprecision(1)
                      << (100.0 * v / denom) << "%\n";
        };
        std::cout << "STAGETIME  (thread-summed CPU seconds; Read is"
                  << " inclusive of its three parts)\n";
        std::cout << "  stage                      seconds       %\n";
        row("read", read, false);
        row("hdf5 lock wait", wait, true);
        row("hdf5 locked", held, true);
        row("decode", dec, true);
        row("request", req, false);
        row("mask block (all)", sec(Stage::MaskBlock), true);
        row("  cache key", sec(Stage::MaskKey), true);
        row("  mask rebuild", sec(Stage::TrustedMask), true);
        row("integrate", itg, false);
        row("  postref probe", sec(Stage::PostRefProbe), true);
        row("  predict", sec(Stage::Predict), true);
        row("  box sizing", sec(Stage::BoxSize), true);
        row("  fit / measure", sec(Stage::Fit), true);
        row("  rows + metadata", sec(Stage::Rows), true);
        std::cout << "  --\n";
        using util::StageTally;
        using util::Tally;
        const auto cand = StageTally::get(Tally::PredCandidates);
        if (cand > 0) {
            auto tal = [&](const char* name, Tally t) {
                const auto n = StageTally::get(t);
                std::cout << "  " << std::left << std::setw(24) << name
                          << std::right << std::setw(14) << n
                          << std::setw(8) << std::fixed << std::setprecision(1)
                          << (100.0 * static_cast<double>(n) /
                              static_cast<double>(cand))
                          << "%\n";
            };
            std::cout << "  prediction candidates, and what survives each"
                         " filter\n";
            std::cout << "  " << std::left << std::setw(24)
                      << "  predict calls" << std::right << std::setw(14)
                      << StageTally::get(Tally::PredCalls) << "\n";
            tal("  h/k/l triples", Tally::PredCandidates);
            tal("  past resolution", Tally::PredPastResolution);
            tal("  past absences", Tally::PredPastAbsence);
            tal("  past cusp", Tally::PredPastCusp);
            tal("  Ewald phi roots", Tally::PredPhiRoots);
            tal("  emitted", Tally::PredAccepted);
            std::cout << "  --\n";
        }
        std::cout << "  parallel total          " << std::fixed
                  << std::setprecision(2) << std::setw(10) << par << "\n";
        std::cout << "  collect (serial)        " << std::setw(10) << col
                  << "\n";
        std::cout << "  wall                    " << std::setw(10) << wall
                  << "\n";
        if (wall > 0.0) {
            std::cout << std::setprecision(2)
                      << "  parallel speedup        " << std::setw(10)
                      << (par / wall) << "x over "
                      << std::max(1, state_.nproc) << " thread(s)"
                      << "\n";
        }
        std::cout << "STAGETIME_END\n";
    }

    out.ran_process = true;
    state_.process_pending = false;
    state_.done_run = true;
    return out;
}

std::vector<ControlGoResult> ControlSession::run_stream(
    std::istream& in,
    const std::optional<std::filesystem::path>& image_override,
    std::string_view prompt
) {
    std::vector<ControlGoResult> results;
    std::string line;
    const auto show_prompt = [&] {
        if (!prompt.empty()) {
            std::cout << prompt << std::flush;
        }
    };
    show_prompt();
    while (std::getline(in, line)) {
        // Prompt again after this line is handled (incl. skipped lines).
        struct PromptOnExit {
            const decltype(show_prompt)& fn;
            const ControlState& state;
            ~PromptOnExit() {
                if (!state.exit_requested && std::uncaught_exceptions() == 0) {
                    fn();
                }
            }
        } const reprompt{show_prompt, state_};
        const std::string stripped = strip_comment(line);
        if (stripped.empty()) {
            continue;
        }
        const auto tok = tokenize(stripped);
        if (tok.empty()) {
            continue;
        }
        const std::string key = upper(tok[0]);
        if (key == "GO" || key == "RUN") {
            if (matrix_needed_ > 0) {
                throw std::runtime_error("CONTROL: incomplete MATRIX before GO");
            }
            if (go_observer_.before) {
                go_observer_.before(state_);
            }
            results.push_back(go(image_override));
            if (go_observer_.after) {
                go_observer_.after(results.back(), state_);
            }
            continue;
        }
        parse_line(line);
        if (state_.exit_requested) {
            break;
        }
    }
    if (matrix_needed_ > 0) {
        throw std::runtime_error("CONTROL: incomplete MATRIX at EOF");
    }
    return results;
}

std::vector<ControlGoResult> ControlSession::run_script(
    const std::filesystem::path& script,
    const std::optional<std::filesystem::path>& image_override
) {
    std::ifstream in(script);
    if (!in) {
        throw std::runtime_error("CONTROL: cannot open " + script.string());
    }
    return run_stream(in, image_override);
}

}  // namespace mosflm::control
