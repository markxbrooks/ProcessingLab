#include "mosflm/diffraction/ProfileShoebox.hpp"

#include "mosflm/geometry/ReciprocalLattice.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace mosflm::diffraction {
namespace {

constexpr char kMagic[8] = {'P', 'L', 'S', 'H', 'B', 'X', '0', '1'};

struct BinHeader {
    char magic[8]{};
    std::uint32_t n_records{0};
    std::uint32_t reserved{0};
};

void write_f32(std::ostream& os, const std::vector<float>& v) {
    os.write(
        reinterpret_cast<const char*>(v.data()),
        static_cast<std::streamsize>(v.size() * sizeof(float))
    );
}

void write_u8(std::ostream& os, const std::vector<std::uint8_t>& v) {
    os.write(
        reinterpret_cast<const char*>(v.data()),
        static_cast<std::streamsize>(v.size())
    );
}

template <typename T>
bool read_pod(std::istream& is, T& v) {
    is.read(reinterpret_cast<char*>(&v), sizeof(T));
    return static_cast<bool>(is);
}

}  // namespace

ProfileShoeboxCollector::ProfileShoeboxCollector(Config cfg) : cfg_(std::move(cfg)) {
    left_low_ = std::max(0, cfg_.quota_low);
    left_mid_ = std::max(0, cfg_.quota_mid);
    left_high_ = std::max(0, cfg_.quota_high);
    left_other_ = std::max(0, cfg_.quota_other);
    const int sum =
        left_low_ + left_mid_ + left_high_ + left_other_;
    if (cfg_.target_total > 0 && sum > cfg_.target_total) {
        // Scale quotas down proportionally to the target.
        const double s = static_cast<double>(cfg_.target_total) /
                         static_cast<double>(sum);
        left_low_ = static_cast<int>(left_low_ * s);
        left_mid_ = static_cast<int>(left_mid_ * s);
        left_high_ = static_cast<int>(left_high_ * s);
        left_other_ = static_cast<int>(left_other_ * s);
    }
}

std::size_t ProfileShoeboxCollector::size() const {
    std::lock_guard lock(mutex_);
    return records_.size();
}

std::vector<ProfileShoeboxRecord>& ProfileShoeboxCollector::records() {
    return records_;
}

const std::vector<ProfileShoeboxRecord>& ProfileShoeboxCollector::records() const {
    return records_;
}

const char* ProfileShoeboxCollector::source_name(ProfileSource s) {
    switch (s) {
        case ProfileSource::Seed:
            return "seed";
        case ProfileSource::Local:
            return "local";
        case ProfileSource::Ring:
            return "ring";
        case ProfileSource::NearestRing:
            return "nearest_ring";
        case ProfileSource::Global:
            return "global";
    }
    return "global";
}

ProfileShoeboxCollector::Shell ProfileShoeboxCollector::shell_of(double d_A) const {
    if (d_A > 6.0) {
        return Shell::Low;
    }
    if (d_A > 2.0 && d_A <= 2.5) {
        return Shell::Mid;
    }
    if (d_A > 1.3 && d_A <= 1.5) {
        return Shell::High;
    }
    return Shell::Other;
}

int& ProfileShoeboxCollector::quota_left(Shell s) {
    switch (s) {
        case Shell::Low:
            return left_low_;
        case Shell::Mid:
            return left_mid_;
        case Shell::High:
            return left_high_;
        case Shell::Other:
            return left_other_;
    }
    return left_other_;
}

int ProfileShoeboxCollector::radius_bin(double xobs, double yobs) const {
    if (!(std::isfinite(xobs) && std::isfinite(yobs))) {
        return 3;
    }
    const double r = std::hypot(xobs - cfg_.beam_x_px, yobs - cfg_.beam_y_px);
    if (r < 400.0) {
        return 0;
    }
    if (r < 800.0) {
        return 1;
    }
    if (r < 1400.0) {
        return 2;
    }
    return 3;
}

bool ProfileShoeboxCollector::try_add(ProfileShoeboxRecord&& rec) {
    if (!rec.profile_ok || rec.side < 3 ||
        rec.D.size() != static_cast<std::size_t>(rec.side * rec.side) ||
        rec.P.size() != rec.D.size() || rec.mask.size() != rec.D.size()) {
        return false;
    }
    if (cfg_.have_cell && !(rec.d_A > 0.0)) {
        const auto rl = ReciprocalLattice::from_direct(cfg_.cell);
        rec.d_A = rl.d_spacing(rec.h, rec.k, rec.l);
    }
    const Shell sh = shell_of(rec.d_A);
    const int src = static_cast<int>(rec.source);
    std::lock_guard lock(mutex_);
    int& left = quota_left(sh);
    if (left <= 0) {
        return false;
    }
    // Soft balance: no single source may take >70% of a shell's original quota.
    const int shell_cap = [&] {
        switch (sh) {
            case Shell::Low:
                return cfg_.quota_low;
            case Shell::Mid:
                return cfg_.quota_mid;
            case Shell::High:
                return cfg_.quota_high;
            case Shell::Other:
                return cfg_.quota_other;
        }
        return cfg_.quota_other;
    }();
    const int src_cap = std::max(8, (shell_cap * 7) / 10);
    if (src >= 0 && src < 5 &&
        source_count_[static_cast<int>(sh)][src] >= src_cap) {
        return false;
    }
    (void)radius_bin(rec.xobs_px, rec.yobs_px);  // reserved for finer strata
    rec.id = next_id_++;
    rec.nphi = 1;
    rec.peak_frame = rec.batch;
    if (src >= 0 && src < 5) {
        ++source_count_[static_cast<int>(sh)][src];
    }
    --left;
    records_.push_back(std::move(rec));
    return true;
}

void ProfileShoeboxCollector::write(const std::filesystem::path& dir) const {
    std::lock_guard lock(mutex_);
    std::filesystem::create_directories(dir);
    const auto csv_path = dir / "index.csv";
    const auto bin_path = dir / "boxes.bin";
    std::ofstream csv(csv_path);
    std::ofstream bin(bin_path, std::ios::binary);
    if (!csv || !bin) {
        throw std::runtime_error(
            "PROFILE SHOEBOX: cannot write " + dir.string()
        );
    }
    csv << std::setprecision(17);
    csv << "id,h,k,l,batch,peak_frame,phi_deg,fraction,d_A,"
           "x_mm,y_mm,xobs_px,yobs_px,col0,row0,side,nphi,"
           "I,SIGI,IPR,SIGIPR,source,nlearn,gof,pkratio,"
           "bg_a,bg_b,bg_c,bg_rms,k_fit,volume,"
           "n_masked,n_overload,profile_ok,summation_invalid,"
           "byte_offset\n";

    BinHeader hdr{};
    std::memcpy(hdr.magic, kMagic, 8);
    hdr.n_records = static_cast<std::uint32_t>(records_.size());
    bin.write(reinterpret_cast<const char*>(&hdr), sizeof(hdr));

    for (const auto& r : records_) {
        const auto offset = static_cast<std::uint64_t>(bin.tellp());
        // Per-record preamble.
        const std::int32_t id = r.id;
        const std::int32_t side = r.side;
        const std::int32_t nphi = std::max(1, r.nphi);
        const std::int32_t npix = side * side;
        bin.write(reinterpret_cast<const char*>(&id), 4);
        bin.write(reinterpret_cast<const char*>(&side), 4);
        bin.write(reinterpret_cast<const char*>(&nphi), 4);
        write_f32(bin, r.D);
        write_u8(bin, r.mask);
        write_f32(bin, r.P);
        if (nphi > 1 &&
            r.D_stack.size() == static_cast<std::size_t>(nphi * npix) &&
            r.mask_stack.size() == r.D_stack.size()) {
            write_f32(bin, r.D_stack);
            write_u8(bin, r.mask_stack);
        } else {
            // nphi forced to 1 in index if stack missing.
        }
        csv << r.id << ',' << r.h << ',' << r.k << ',' << r.l << ','
            << r.batch << ',' << r.peak_frame << ',' << r.phi_deg << ','
            << r.fraction << ',' << r.d_A << ',' << r.x_mm << ',' << r.y_mm
            << ',' << r.xobs_px << ',' << r.yobs_px << ',' << r.col0 << ','
            << r.row0 << ',' << r.side << ','
            << ((nphi > 1 && r.D_stack.size() ==
                                 static_cast<std::size_t>(nphi * npix))
                    ? nphi
                    : 1)
            << ',' << r.I << ',' << r.SIGI << ',' << r.IPR << ',' << r.SIGIPR
            << ',' << source_name(r.source) << ',' << r.nlearn << ','
            << r.gof << ',' << r.pkratio << ',' << r.bg_a << ',' << r.bg_b
            << ',' << r.bg_c << ',' << r.bg_rms << ',' << r.k_fit << ','
            << r.volume << ',' << r.n_masked << ',' << r.n_overload << ','
            << (r.profile_ok ? 1 : 0) << ','
            << (r.summation_invalid ? 1 : 0) << ',' << offset << '\n';
    }
    std::cout << "  PROFILE SHOEBOX: " << records_.size()
              << " records → \"" << dir.string() << "\"\n";
}

std::vector<ProfileShoeboxRecord> read_profile_shoeboxes(
    const std::filesystem::path& dir
) {
    const auto csv_path = dir / "index.csv";
    const auto bin_path = dir / "boxes.bin";
    std::ifstream csv(csv_path);
    std::ifstream bin(bin_path, std::ios::binary);
    if (!csv || !bin) {
        return {};
    }
    BinHeader hdr{};
    if (!read_pod(bin, hdr) || std::memcmp(hdr.magic, kMagic, 8) != 0) {
        return {};
    }
    std::string header;
    std::getline(csv, header);
    std::vector<ProfileShoeboxRecord> out;
    out.reserve(hdr.n_records);
    std::string line;
    while (std::getline(csv, line)) {
        if (line.empty()) {
            continue;
        }
        // Minimal parse: rely on binary preamble; CSV fills metadata.
        ProfileShoeboxRecord r;
        // Parse CSV fields with a simple split.
        std::vector<std::string> f;
        f.reserve(40);
        std::size_t start = 0;
        while (true) {
            const auto comma = line.find(',', start);
            if (comma == std::string::npos) {
                f.push_back(line.substr(start));
                break;
            }
            f.push_back(line.substr(start, comma - start));
            start = comma + 1;
        }
        if (f.size() < 36) {
            continue;
        }
        auto as_i = [&](std::size_t i) { return std::stoi(f[i]); };
        auto as_d = [&](std::size_t i) { return std::stod(f[i]); };
        r.id = as_i(0);
        r.h = as_i(1);
        r.k = as_i(2);
        r.l = as_i(3);
        r.batch = as_i(4);
        r.peak_frame = as_i(5);
        r.phi_deg = as_d(6);
        r.fraction = as_d(7);
        r.d_A = as_d(8);
        r.x_mm = as_d(9);
        r.y_mm = as_d(10);
        r.xobs_px = as_d(11);
        r.yobs_px = as_d(12);
        r.col0 = as_i(13);
        r.row0 = as_i(14);
        r.side = as_i(15);
        r.nphi = as_i(16);
        r.I = as_d(17);
        r.SIGI = as_d(18);
        r.IPR = as_d(19);
        r.SIGIPR = as_d(20);
        const std::string& src = f[21];
        if (src == "seed") {
            r.source = ProfileSource::Seed;
        } else if (src == "local") {
            r.source = ProfileSource::Local;
        } else if (src == "ring") {
            r.source = ProfileSource::Ring;
        } else if (src == "nearest_ring") {
            r.source = ProfileSource::NearestRing;
        } else {
            r.source = ProfileSource::Global;
        }
        r.nlearn = as_i(22);
        r.gof = as_d(23);
        r.pkratio = as_d(24);
        r.bg_a = as_d(25);
        r.bg_b = as_d(26);
        r.bg_c = as_d(27);
        r.bg_rms = as_d(28);
        r.k_fit = as_d(29);
        r.volume = as_d(30);
        r.n_masked = as_i(31);
        r.n_overload = as_i(32);
        r.profile_ok = as_i(33) != 0;
        r.summation_invalid = as_i(34) != 0;
        const auto offset = static_cast<std::streamoff>(std::stoull(f[35]));
        bin.clear();
        bin.seekg(offset);
        std::int32_t id = 0;
        std::int32_t side = 0;
        std::int32_t nphi = 0;
        if (!read_pod(bin, id) || !read_pod(bin, side) || !read_pod(bin, nphi)) {
            continue;
        }
        const std::size_t npix = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        r.D.resize(npix);
        r.mask.resize(npix);
        r.P.resize(npix);
        bin.read(reinterpret_cast<char*>(r.D.data()), static_cast<std::streamsize>(npix * 4));
        bin.read(reinterpret_cast<char*>(r.mask.data()), static_cast<std::streamsize>(npix));
        bin.read(reinterpret_cast<char*>(r.P.data()), static_cast<std::streamsize>(npix * 4));
        if (nphi > 1) {
            const std::size_t nstack = npix * static_cast<std::size_t>(nphi);
            r.D_stack.resize(nstack);
            r.mask_stack.resize(nstack);
            bin.read(
                reinterpret_cast<char*>(r.D_stack.data()),
                static_cast<std::streamsize>(nstack * 4)
            );
            bin.read(
                reinterpret_cast<char*>(r.mask_stack.data()),
                static_cast<std::streamsize>(nstack)
            );
        }
        r.side = side;
        r.nphi = nphi;
        out.push_back(std::move(r));
    }
    return out;
}

}  // namespace mosflm::diffraction
