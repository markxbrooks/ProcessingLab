#include "mosflm/crystal/SpaceGroupInfo.hpp"

namespace mosflm::crystal {

const gemmi::SpaceGroup* SpaceGroupInfo::find_by_name(const char* name) {
    return gemmi::find_spacegroup_by_name(name);
}

const gemmi::SpaceGroup* SpaceGroupInfo::find_by_number(int number) {
    return gemmi::find_spacegroup_by_number(number);
}

std::string SpaceGroupInfo::hall(const gemmi::SpaceGroup* sg) {
    if (sg == nullptr) {
        return {};
    }
    return std::string(sg->hall);
}

int SpaceGroupInfo::number(const gemmi::SpaceGroup* sg) {
    if (sg == nullptr) {
        return 0;
    }
    return sg->number;
}

bool SpaceGroupInfo::has_no_systematic_absences(const gemmi::GroupOps& gops) {
    // Centring: a non-zero centring vector gives a non-integral phase for
    // some hkl, which is exactly an absence.
    for (const auto& c : gops.cen_ops) {
        if (c[0] != 0 || c[1] != 0 || c[2] != 0) {
            return false;
        }
    }
    // Screw axes and glide planes: an operation carrying a translation
    // produces an absence among the hkl its rotation part leaves fixed.
    for (const auto& op : gops.sym_ops) {
        if (op.tran[0] != 0 || op.tran[1] != 0 || op.tran[2] != 0) {
            return false;
        }
    }
    return true;
}

}  // namespace mosflm::crystal
