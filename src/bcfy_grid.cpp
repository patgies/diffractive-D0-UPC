#include "bcfy_grid.hpp"
#include "lhapdf_grid.hpp"
#include <cstdlib>

namespace {
const char* DefaultGridPath() { return "input/BCFY_EKO/bcfy_eko_0000.dat"; }
const int kCharmPid = 4;
}

std::unique_ptr<Interpolator> MakeBCFYInterpolator(const std::function<double(double)>& Q_of_z)
{
    // BCFY_EKO_FILE: other grid
    const char* path = std::getenv("BCFY_EKO_FILE");
    return MakeLHAPDFGridInterpolator(path ? path : DefaultGridPath(), kCharmPid, Q_of_z);
}
