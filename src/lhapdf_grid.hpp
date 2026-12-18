#ifndef LHAPDF_GRID_HPP
#define LHAPDF_GRID_HPP

#include <functional>
#include <memory>
#include <string>
#include "interpolation.hpp"


std::unique_ptr<Interpolator> MakeLHAPDFGridInterpolator(
    const std::string& member_file, int pdg_flavor, double Q);

// D(z) with a scale that depends on z
std::unique_ptr<Interpolator> MakeLHAPDFGridInterpolator(
    const std::string& member_file, int pdg_flavor, const std::function<double(double)>& Q_of_z);

#endif
