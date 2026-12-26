#pragma once

#include <gemmi/symmetry.hpp>

#include <string>

namespace mosflm::crystal {

/// Thin helpers around Gemmi space-group tables.
struct SpaceGroupInfo {
    [[nodiscard]] static const gemmi::SpaceGroup* find_by_name(const char* name);

    [[nodiscard]] static const gemmi::SpaceGroup* find_by_number(int number);

    [[nodiscard]] static std::string hall(const gemmi::SpaceGroup* sg);

    [[nodiscard]] static int number(const gemmi::SpaceGroup* sg);

    /// True when the group provably has no systematically absent
    /// reflections, so a per-reflection absence test can be skipped.
    ///
    /// `gemmi::GroupOps::is_systematically_absent(hkl)` reports an absence
    /// only when some centring vector, or some operation's translation
    /// combined with a centring vector, gives a non-integral phase for an
    /// hkl that operation leaves fixed. A primitive group whose operations
    /// all carry a zero translation can therefore never report one: every
    /// phase shift is exactly zero. P1 and P4 are such groups.
    ///
    /// The condition is sufficient, not necessary -- a group it rejects may
    /// still happen to have no absences. Callers must fall back to the
    /// per-reflection test when it returns false, which is always correct.
    [[nodiscard]] static bool has_no_systematic_absences(
        const gemmi::GroupOps& gops
    );
};

}  // namespace mosflm::crystal
