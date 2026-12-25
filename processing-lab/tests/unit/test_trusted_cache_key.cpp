/**
 * diffraction::trusted_mask_cache_key -- the key the trusted-region mask
 * cache in ControlSession is looked up by.
 *
 * The cache serves an 18 MB mask built per POSTREFINE block rather than per
 * frame, so a key collision does not crash: it silently integrates one
 * chunk's frames against another chunk's mask. Every input the key is
 * supposed to separate is therefore checked by changing exactly one field at
 * a time and requiring the key to move.
 *
 * The field that motivated extracting this function is defpix_generation.
 * The key used to identify the DEFPIX mask by the address of the shared_ptr
 * that owns it. run_defpix resets that pointer before building the next
 * mask, and nothing else holds a reference, so the allocator is free to
 * return the same address for a different mask -- after which the key is
 * unchanged and the cache serves the mask merged from the PREVIOUS DEFPIX
 * result. The counter replaces the address, and the test below pins the
 * exact sequence that aliases: generation 1 and generation 3, every other
 * input identical.
 */
#include "mosflm/diffraction/TrustedRegion.hpp"
#include "test_util.hpp"

#include <cmath>
#include <set>
#include <string>
#include <vector>

using mosflm::DetectorGeometry;
using mosflm::diffraction::TrustedRegionSettings;
using mosflm::diffraction::trusted_mask_cache_key;

namespace {

/// A plausible Eiger 16M geometry; the baseline every case perturbs.
DetectorGeometry base_detector() {
    DetectorGeometry d;
    d.pixel_size_x_mm = 0.075;
    d.pixel_size_y_mm = 0.075;
    d.distance_mm = 200.0;
    d.wavelength_A = 0.9795;
    d.beam_x_mm = 155.1;
    d.beam_y_mm = 166.2;
    return d;
}

TrustedRegionSettings base_settings() {
    TrustedRegionSettings t;
    t.trusted_radius_frac = 0.98;
    t.cover_panel = true;
    t.dmax_A = 50.0;
    t.dmin_A = 1.30;
    t.beam_x_mm = 155.1;
    t.beam_y_mm = 166.2;
    return t;
}

std::string key_of(
    int w,
    int h,
    const DetectorGeometry& d,
    const TrustedRegionSettings& t,
    std::uint64_t gen,
    int dpw
) {
    return trusted_mask_cache_key(w, h, d, t, gen, dpw);
}

}  // namespace

int main() {
    const DetectorGeometry d0 = base_detector();
    const TrustedRegionSettings t0 = base_settings();
    const int w0 = 4148;
    const int h0 = 4362;
    const std::string k0 = key_of(w0, h0, d0, t0, 2, w0);

    // 1. Determinism: the same inputs must give the same key, or the cache
    //    never hits and the whole point of it is lost.
    {
        CHECK(key_of(w0, h0, d0, t0, 2, w0) == k0);
        CHECK(key_of(w0, h0, base_detector(), base_settings(), 2, w0) == k0);
    }

    // 2. The DEFPIX generation separates masks -- the ABA case. Geometry,
    //    limits and defpix width are all identical, exactly as they would be
    //    when DEFPIX is re-run on the same images with different settings;
    //    only the generation differs, standing in for an address the
    //    allocator may well have reused.
    {
        const std::string k_gen1 = key_of(w0, h0, d0, t0, 1, w0);
        const std::string k_gen3 = key_of(w0, h0, d0, t0, 3, w0);
        CHECK(k_gen1 != k_gen3);
        CHECK(k_gen1 != k0);
        CHECK(k_gen3 != k0);
        // Generation 0 is "no DEFPIX mask yet" and must not collide with a
        // real one either.
        CHECK(key_of(w0, h0, d0, t0, 0, 0) != k0);
    }

    // 3. Every geometry and limit field moves the key. build_trusted_mask
    //    reads all of these, so any one left out of the key is a stale-mask
    //    path. Collected into a set so a duplicate between two fields fails
    //    too, not just a field that fails to move at all.
    {
        std::set<std::string> keys{k0};
        const std::size_t before = keys.size();
        std::size_t expected = before;

        {
            DetectorGeometry d = d0;
            d.pixel_size_x_mm = 0.172;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            DetectorGeometry d = d0;
            d.pixel_size_y_mm = 0.172;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            DetectorGeometry d = d0;
            d.distance_mm = 250.0;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            DetectorGeometry d = d0;
            d.wavelength_A = 1.5418;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            DetectorGeometry d = d0;
            d.beam_x_mm = 150.0;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            DetectorGeometry d = d0;
            d.beam_y_mm = 150.0;
            keys.insert(key_of(w0, h0, d, t0, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.trusted_radius_frac = 0.90;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.cover_panel = false;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.dmin_A = 1.50;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.dmax_A = 40.0;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.beam_x_mm = 150.0;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        {
            TrustedRegionSettings t = t0;
            t.beam_y_mm = 150.0;
            keys.insert(key_of(w0, h0, d0, t, 2, w0));
            ++expected;
        }
        keys.insert(key_of(1028, h0, d0, t0, 2, w0));
        ++expected;
        keys.insert(key_of(w0, 1062, d0, t0, 2, w0));
        ++expected;
        keys.insert(key_of(w0, h0, d0, t0, 2, 1028));
        ++expected;

        CHECK_EQ(keys.size(), expected);
    }

    // 4. Bit-exact, not rounded. The header promises the key is keyed on the
    //    exact bit pattern of each double; a key built from a formatted
    //    decimal would collapse these two distances into one entry and serve
    //    a mask built at the other.
    {
        DetectorGeometry d = d0;
        d.distance_mm = std::nextafter(d0.distance_mm, 1.0e9);
        CHECK(d.distance_mm != d0.distance_mm);
        CHECK(key_of(w0, h0, d, t0, 2, w0) != k0);
    }

    // 5. Both signed zeroes compare equal as doubles but are different bit
    //    patterns. Either answer is safe here -- a spurious miss only costs a
    //    rebuild -- so this pins the behaviour rather than demanding one.
    {
        TrustedRegionSettings t = t0;
        t.dmax_A = 0.0;
        TrustedRegionSettings tn = t0;
        tn.dmax_A = -0.0;
        CHECK(key_of(w0, h0, d0, t, 2, w0) != key_of(w0, h0, d0, tn, 2, w0));
    }

    return mosflm_test::finish("trusted_cache_key");
}
