import os
import sys

# Pb+Pb D0 cross section in pT and y bins, for three fragmentation functions.
# FLUX_MODEL=STARLIGHT for the STARlight flux.
from D0 import (load_results, _summed_results, _scale_combos, scale_run_dir, NUCLEUS, CHANNEL, CENTRAL_DIR,
                OUTPUT_BASE, FLUX_TAG, FLUX_MODEL)
from pPb_bins import bin_averages, draw_panels, FRAG_SCHEMES, PROCESS, PANEL_PROCESS_LABELS

FLUX_LABELS = {"STARLIGHT": "STARlight"}
SCALE_BASE = os.environ.get("SCALE_BASE", f"{OUTPUT_BASE}/{CHANNEL}/scale_variation")


def get_results(frag, mu_f=1.0, mu_r=1.0):
    """{y: [(pt, cross_section), ...]} for one fragmentation function and scale point."""
    diff_dir = scale_run_dir(CENTRAL_DIR, f"{SCALE_BASE}/{frag}", mu_f, mu_r)
    excl_dir = scale_run_dir(CENTRAL_DIR, f"{SCALE_BASE}/{frag}", mu_f, mu_r, "exclusive")
    if PROCESS == "sum":
        return _summed_results(diff_dir, frag, mu_r_factor=mu_r, excl_dir=excl_dir)
    data_dir = diff_dir if PROCESS == "diffractive" else excl_dir
    return load_results(PROCESS, frag, data_dir=data_dir, mu_r_factor=mu_r) if data_dir else {}


def scale_band(frag):
    """Min and max of the bin averages over the 7 scale points. {} if no data."""
    if not all(os.path.isdir(f"{SCALE_BASE}/{frag}/factor_{f}") for f in (0.5, 2.0)):
        return {}
    all_values = [bin_averages(get_results(frag, mu_f, mu_r)) for mu_f, mu_r in _scale_combos()]
    if not all(all_values):
        return {}
    keys = set(all_values[0]).intersection(*all_values[1:])
    return {key: (min(v[key] for v in all_values), max(v[key] for v in all_values)) for key in keys}


def main():
    averages = {frag: bin_averages(get_results(frag)) for frag, _, _, _ in FRAG_SCHEMES}
    bands = {frag: scale_band(frag) for frag, _, _, _ in FRAG_SCHEMES}
    if not any(averages.values()):
        sys.exit(f"No data found in {CENTRAL_DIR}.")

    suffix = "" if PROCESS == "sum" else f"_{PROCESS}"
    draw_panels(averages, bands, f"../plots/D0_bins_y_{CHANNEL}_{NUCLEUS}{NUCLEUS}{FLUX_TAG}{suffix}.pdf", ylabel_x=0.023,
                left=0.035,
                second_panel_text=f"{PANEL_PROCESS_LABELS[PROCESS]} {NUCLEUS}--{NUCLEUS}",
                flux_text=CHANNEL if FLUX_MODEL == "EFF" else f"{FLUX_LABELS.get(FLUX_MODEL, FLUX_MODEL)} {CHANNEL}")


if __name__ == "__main__":
    main()
