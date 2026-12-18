#ifndef KK_GRID_HPP
#define KK_GRID_HPP

#include <functional>
#include <memory>
#include "interpolation.hpp"

// Kniehl-Kramer c -> D0 fragmentation D(z_h, Q(z_h)), DGLAP-evolved

std::unique_ptr<Interpolator> MakeKniehlKramerInterpolator(const std::function<double(double)>& Q_of_z);

#endif
