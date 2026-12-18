#ifndef BCFY_GRID_HPP
#define BCFY_GRID_HPP

#include <functional>
#include <memory>
#include "interpolation.hpp"

// BCFY c -> D0 fragmentation D(z_h, Q(z_h)), DGLAP-evolved

std::unique_ptr<Interpolator> MakeBCFYInterpolator(const std::function<double(double)>& Q_of_z);

#endif
