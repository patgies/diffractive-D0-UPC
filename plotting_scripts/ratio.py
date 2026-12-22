import glob
import math
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator

from D0 import (
    read_rapidity, read_data_file, group_by_pt, integrate_over_b_d,
    load_results, _summed_results, alphae, e_c, Nc, GEVSQR_TO_MB, NUCLEUS, CHANNEL, CENTRAL_DIR,
    SIGMA0_MB, A_NUCLEUS, WOODS_SAXON, HBARC,
)

# (diffractive+exclusive)/inclusive D0 in the (y, pT) plane, FRAG_TYPE (default BCFY).
# Inclusive: ../input/inclusiveD0/, from inclusive-D0-UPC, with the edge of the nucleus as there:
# A_edge * proton, proton runs in ../input/inclusiveD0/proton_baseline/<FRAG>/. INCLUSIVE_EDGE=0 leaves it out.

INCLUSIVE_FACTOR_A = alphae * e_c**2 * Nc / (2 * math.pi) ** 4   # prefactor of inclusive-D0-UPC
INCLUSIVE_EDGE = os.environ.get("INCLUSIVE_EDGE", "1") == "1"

PT_MAX_PLOT = 8.0
# Not shown below PT_MIN_PLOT: the LO inclusive is less accurate than the qqg diffractive there.
PT_MIN_PLOT = float(os.environ.get("PT_MIN_PLOT", 1.0))
INCLUSIVE_DIR = os.environ.get("INCLUSIVE_DIR", "../input/inclusiveD0")   # other folder with the same files


def nucleons_beyond(b_max):
    """Nucleons of the Woods-Saxon nucleus at b > b_max [GeV^-1] (inclusive-D0-UPC's A_edge)."""
    radius, diffuseness = WOODS_SAXON[NUCLEUS]
    b = np.linspace(0.0, 25.0, 2501)
    z = np.linspace(-40.0, 40.0, 4001)
    thickness = np.array([np.trapz(1 / (1 + np.exp((np.sqrt(z**2 + bi**2) - radius) / diffuseness)), z) for bi in b])
    weight = 2 * math.pi * b * thickness
    inside = b <= b_max * HBARC
    return A_NUCLEUS[NUCLEUS] * (1 - np.trapz(weight[inside], b[inside]) / np.trapz(weight, b))


def load_inclusive_proton(frag):
    """Proton runs (pD0, dsigma) of inclusive-D0-UPC, in mb/GeV."""
    results = {}
    for filename in sorted(glob.glob(f"{INCLUSIVE_DIR}/proton_baseline/{frag}/D0_proton_baseline_incl_{frag}_{CHANNEL}_y*.dat")):
        data = np.loadtxt(filename, comments="#", ndmin=2)
        results[read_rapidity(filename)] = {pt: raw * INCLUSIVE_FACTOR_A * SIGMA0_MB * (2*math.pi) * pt
                                            for pt, raw in data}
    return results


def load_inclusive_results(frag="HymnD"):
    """Inclusive file, with inclusive-D0-UPC's normalization and edge of the nucleus."""
    pattern = f"{INCLUSIVE_DIR}/D0_incl_{frag}_{CHANNEL}_{NUCLEUS}_y*.dat"
    results = {}
    b_max = 0.0
    for filename in sorted(glob.glob(pattern)):
        y = read_rapidity(filename)
        b_d_list, pt_list, dsigma_list = read_data_file(filename)
        b_max = max(b_max, max(b_d_list))
        pt_groups = group_by_pt(b_d_list, pt_list, dsigma_list)

        points = []
        for pt, pairs in sorted(pt_groups.items()):
            b_d_integral = integrate_over_b_d(pairs)
            cross_section = (2*math.pi) * b_d_integral * INCLUSIVE_FACTOR_A \
                            * (2*math.pi) * pt * GEVSQR_TO_MB
            points.append((pt, cross_section))
        if points:
            results[y] = points

    if INCLUSIVE_EDGE and results:
        a_edge = nucleons_beyond(b_max)
        proton = load_inclusive_proton(frag)
        for y, points in results.items():
            missing = [pt for pt, _ in points if pt not in proton.get(y, {})]
            if missing:
                sys.exit(f"No inclusive proton result for y = {y:g}, pT = {missing[0]:g} in "
                         f"{INCLUSIVE_DIR}/proton_baseline/{frag}/ (or INCLUSIVE_EDGE=0).")
            results[y] = [(pt, value + a_edge * proton[y][pt]) for pt, value in points]
    return results


def compute_ratio_grid(process_results, incl_results, y_values, pt_grid):
    """process/inclusive on pt_grid, shape (len(pt_grid), len(y_values))."""
    ratio_grid = np.full((len(pt_grid), len(y_values)), np.nan)
    for iy, y in enumerate(y_values):
        proc_points = dict(process_results[y])
        incl_points = dict(incl_results[y])
        incl_pt = np.array(sorted(incl_points))
        # cubic interpolation of ln(dsigma/d^2p), linear gives a sawtooth
        incl_spline = PchipInterpolator(incl_pt, np.log(np.array([incl_points[pt] for pt in incl_pt]) / incl_pt))

        for ipt, pt in enumerate(pt_grid):
            if pt not in proc_points:
                continue
            incl_xs = pt * math.exp(float(incl_spline(pt)))
            ratio_grid[ipt, iy] = proc_points[pt] / incl_xs

    return ratio_grid


def label_positions(y_values, pt_grid, ratio_grid, levels):
    """Contour label positions along the diagonal."""
    interpolate = RegularGridInterpolator((np.array(pt_grid), np.array(y_values)), ratio_grid)
    t = np.linspace(0.0, 1.0, 400)
    y_line = (y_values[0] + 0.25) + t * ((y_values[-1] - 0.9) - (y_values[0] + 0.25))
    pt_line = (pt_grid[-1] - 0.4) + t * ((pt_grid[0] + 0.35) - (pt_grid[-1] - 0.4))
    values = interpolate(np.column_stack([pt_line, y_line]))
    positions = []
    for level in levels:
        crossings = np.where(np.diff(np.sign(values - level)) != 0)[0]
        if len(crossings):
            positions.append((y_line[crossings[0]], pt_line[crossings[0]]))
    return positions


def plot_ratio_panel(ax, y_values, pt_grid, ratio_grid, label):
    Y, PT = np.meshgrid(y_values, pt_grid)

    contourf = ax.contourf(Y, PT, ratio_grid, levels=20, cmap="Blues")
    line_levels = [0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.35]
    contour_lines = ax.contour(Y, PT, ratio_grid, levels=line_levels, colors="navy",
                                linestyles="-", linewidths=0.6, alpha=0.4)
    contour_labels = ax.clabel(contour_lines, inline=True, fontsize=14, colors="black",
                               fmt=lambda v: r"\textbf{%.2f}" % v,
                               manual=label_positions(y_values, pt_grid, ratio_grid, line_levels))
    for contour_label in contour_labels:
        contour_label.set_rotation(0)
        contour_label.set_alpha(1.0)
        contour_label.set_color("black")

    colorbar = plt.colorbar(contourf, ax=ax)
    ticks = colorbar.get_ticks()
    colorbar.set_ticks(ticks)
    colorbar.ax.set_yticklabels(["0" if abs(tick) < 1e-9 else f"{tick:.2f}" for tick in ticks])
    colorbar.ax.tick_params(which="both", color="black", labelsize=21)
    ax.tick_params(which="both", color="black")

    ax.set_xlabel(r"$y$", fontsize=26)
    ax.set_ylabel(r"$p_{D\perp}$ [GeV]", fontsize=26, labelpad=10)
    ax.set_title(label, pad=12, fontsize=28, linespacing=1.5)
    ax.tick_params(axis="both", labelsize=23)
    ax.tick_params(axis="y", pad=9)
    plt.setp(ax.get_xticklabels(), fontweight="normal")
    plt.setp(ax.get_yticklabels(), fontweight="normal")
    ax.set_xlim(-3, 3)
    ax.set_xticks([-3, -2, -1, 0, 1, 2, 3])


def load_process_results(process, frag):
    """process: "diffractive", "exclusive" or "sum"."""
    if process == "sum":
        return _summed_results(CENTRAL_DIR, frag)
    return load_results(process, frag)


def main():
    frag = os.environ.get("FRAG_TYPE", "BCFY")
    process = os.environ.get("PROCESS", "sum")

    proc_results = load_process_results(process, frag)
    incl_results = load_inclusive_results(frag)

    y_values = sorted(set(proc_results) & set(incl_results))
    if not y_values:
        sys.exit(f"No overlapping rapidities across {process}/inclusive data for {frag} -- "
                  f"check {CENTRAL_DIR} and {INCLUSIVE_DIR}/.")
    y_range = (y_values[0], y_values[-1], len(y_values))

    pt_grid = sorted({pt for pt, _ in proc_results[y_values[0]] if PT_MIN_PLOT <= pt <= PT_MAX_PLOT})
    ratio = compute_ratio_grid(proc_results, incl_results, y_values, pt_grid)

    fig, ax = plt.subplots(figsize=(8, 6.5))
    numerator = {"sum": r"\rm diffractive", "diffractive": r"\rm diffractive,\,TMD", "exclusive": r"\rm exclusive"}
    title = rf"$\sigma^{{{numerator[process]}}}/\sigma^{{\rm inclusive}}$"
    plot_ratio_panel(ax, y_values, pt_grid, ratio, title)

    plt.tight_layout()
    suffix = "" if process == "sum" else f"_{process}"
    outname = f"../plots/ratio_{CHANNEL}_{NUCLEUS}{NUCLEUS}_{frag}{suffix}.pdf"
    plt.savefig(outname)
    print(f"Saved: {outname}")
    print(f"y range used: {y_range[0]:g} to {y_range[1]:g} ({y_range[2]} points)")


if __name__ == "__main__":
    main()
