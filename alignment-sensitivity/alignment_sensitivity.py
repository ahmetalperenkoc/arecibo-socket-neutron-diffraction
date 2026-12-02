#!/usr/bin/env python3
"""Fig. S3: gauge-volume alignment sensitivity (run 4646, wire F).

At four cross-sections of wire F, the gauge volume was centred on the wire and then shifted by
1 mm in +y, -y, +z and -z. Each map shows the strain of the shifted points relative to the centred
point, interpolated linearly between the five measured points. The red square marks the 150 um
alignment accuracy; the light-blue point and value give the largest |strain| inside that square.
Panel titles give the distance of each cross-section from the tip of wire F.

Input : fitted_values.csv (this folder)
Output: FigS3_alignment_sensitivity.svg and .png (this folder); the figure is also shown.
Style : same as the published Fig. S3 (Arial 8 pt, viridis, panel labels A-D, black bold value
        labels without an outline, corner values outside the diamond, true minus signs).

Run from the repository root:
    python alignment-sensitivity/alignment_sensitivity.py
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter, MaxNLocator
from scipy.interpolate import griddata

HERE = Path(__file__).resolve().parent
RECTANGLE_HALF_WIDTH_MM = 0.15
# Tolerance for the +-0.15 mm test: np.arange stores the grid value +0.15 as
# 0.15000000000000102, which fails "<= 0.15" without a tolerance.
TOLERANCE_MM = 1e-9
# Stage position (vx) of the tip of wire F: the first point of run 4633
# (instrument_position_mm in axial-residual-strain/fitted_values.csv).
TIP_POSITION_MM = 15.68
MINUS = "\u2212"   # true minus sign for negative numbers

# Typography and line widths of the published figure (minimum 8 pt).
FONT_SIZE = 8
AXIS_LINEWIDTH = 0.6
TICK_WIDTH = 0.6
OVERLAY_LINEWIDTH = 0.8
MARKER_SIZE = 30
MARKER_EDGE_WIDTH = 0.6

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": FONT_SIZE,
    "axes.labelsize": FONT_SIZE,
    "axes.titlesize": FONT_SIZE,
    "axes.linewidth": AXIS_LINEWIDTH,
    "axes.labelpad": 3,
    "axes.titlepad": 4,
    "axes.facecolor": "white",
    "xtick.labelsize": FONT_SIZE,
    "ytick.labelsize": FONT_SIZE,
    "xtick.major.width": TICK_WIDTH,
    "ytick.major.width": TICK_WIDTH,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def load_locations() -> list[dict[str, object]]:
    """Read the 20 measurements and group them into the four cross-sections."""
    with (HERE / "fitted_values.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    locations = []
    for number in range(1, 5):
        block = [r for r in rows if r["location"] == f"Location {number}"]
        if len(block) != 5:
            raise ValueError(f"Location {number} must contain five shift measurements.")
        d = np.array([float(r["d_spacing_angstrom"]) for r in block])
        reference = d[[r["shift_direction"] for r in block].index("reference")]
        locations.append({
            "x": float(block[-1]["measurement_position_mm"]),
            "y": np.array([float(r["relative_y_mm"]) for r in block]),
            "z": np.array([float(r["relative_z_mm"]) for r in block]),
            "strain": (d - reference) / reference * 1e6,   # microstrain
        })
    return locations


def rounded_color_limits(array: np.ndarray) -> tuple[float, float]:
    raw_min, raw_max = float(np.nanmin(array)), float(np.nanmax(array))
    tolerance = max(abs(raw_min), abs(raw_max), 1.0) * 1e-12
    raw_min = 0.0 if abs(raw_min) < tolerance else raw_min
    raw_max = 0.0 if abs(raw_max) < tolerance else raw_max
    span = raw_max - raw_min
    step = 10 if span <= 100 else 25 if span <= 300 else 50 if span <= 800 else 100
    vmin = math.floor(raw_min / step) * step
    vmax = math.ceil(raw_max / step) * step
    if vmin == vmax:
        vmax = vmin + step
    return float(vmin), float(vmax)


def label_position(z: float, y: float) -> tuple[float, float, str, str]:
    """Label positions. The corner values sit outside the diamond (on white): top and bottom
    corners to the right of the marker, left and right corners above it. The centre label sits
    at the top left of the marker, inside the red square."""
    if np.isclose(z, 0.0) and np.isclose(y, 0.0):
        return -0.02, 0.02, "right", "bottom"
    if abs(y) >= 0.9:                       # top or bottom corner
        return z + 0.08, y, "left", "center"
    if z <= -0.9:                           # left corner
        return -1.17, y + 0.11, "left", "bottom"
    if z >= 0.9:                            # right corner
        return 1.17, y + 0.11, "right", "bottom"
    return z + 0.06, y + 0.05, "left", "bottom"


def signed(value: float) -> str:
    """Integer label with a true minus sign."""
    return f"{int(round(value))}".replace("-", MINUS)


def create_figure(locations: list[dict[str, object]]) -> plt.Figure:
    grid = np.arange(-1.0, 1.05, 0.05)
    z_grid, y_grid = np.meshgrid(grid, grid)
    central_mask = ((np.abs(z_grid) <= RECTANGLE_HALF_WIDTH_MM + TOLERANCE_MM)
                    & (np.abs(y_grid) <= RECTANGLE_HALF_WIDTH_MM + TOLERANCE_MM))

    # 7.0 in wide so that the figure with panel labels stays within 7.24 in (18.4 cm)
    figure, axes = plt.subplots(2, 2, figsize=(7.0, 6.5), facecolor="white")
    for axis, location in zip(axes.flat, locations):
        points = np.column_stack((location["z"], location["y"]))
        field = griddata(points, location["strain"], (z_grid, y_grid), method="linear")

        vmin, vmax = rounded_color_limits(field)
        contour = axis.contourf(z_grid, y_grid, field, levels=np.linspace(vmin, vmax, 101),
                                cmap="viridis", norm=Normalize(vmin=vmin, vmax=vmax), zorder=1)
        ticks = MaxNLocator(nbins=6, integer=True, steps=[1, 2, 2.5, 5, 10]).tick_values(vmin, vmax)
        colorbar = figure.colorbar(contour, ax=axis, orientation="vertical", pad=0.025,
                                   fraction=0.05, ticks=ticks[(ticks >= vmin) & (ticks <= vmax)])
        colorbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: signed(value)))
        colorbar.ax.tick_params(labelsize=FONT_SIZE, width=TICK_WIDTH, length=3, direction="out")
        colorbar.set_label("Strain relative to center (\u00b5\u03b5)", fontsize=FONT_SIZE,
                           labelpad=4)
        colorbar.outline.set_linewidth(AXIS_LINEWIDTH)

        axis.set_xlabel("Relative Z position (mm)")
        axis.set_ylabel("Relative Y position (mm)")
        axis.set_title(f"{abs(location['x'] - TIP_POSITION_MM):.0f} mm from the tip")
        axis.tick_params(axis="both", which="major", labelsize=FONT_SIZE, width=TICK_WIDTH,
                         length=3, direction="out")
        for spine in axis.spines.values():
            spine.set_linewidth(AXIS_LINEWIDTH)

        # Measured points and their strains
        axis.scatter(location["z"], location["y"], c="red", s=MARKER_SIZE, edgecolors="black",
                     linewidths=MARKER_EDGE_WIDTH, zorder=10)
        for z, y, value in zip(location["z"], location["y"], location["strain"]):
            tz, ty, ha, va = label_position(z, y)
            axis.text(tz, ty, signed(value), fontsize=FONT_SIZE, color="black",
                      fontweight="bold", horizontalalignment=ha, verticalalignment=va,
                      clip_on=False, zorder=20)

        # 150 um alignment accuracy and the largest |strain| inside it
        axis.add_patch(Rectangle((-RECTANGLE_HALF_WIDTH_MM, -RECTANGLE_HALF_WIDTH_MM),
                                 2 * RECTANGLE_HALF_WIDTH_MM, 2 * RECTANGLE_HALF_WIDTH_MM,
                                 edgecolor="red", facecolor="none", linewidth=OVERLAY_LINEWIDTH,
                                 zorder=5))
        values = field[central_mask]
        k = np.nanargmax(np.abs(values))
        z_max, y_max = z_grid[central_mask][k], y_grid[central_mask][k]
        axis.scatter(z_max, y_max, c="lightblue", s=MARKER_SIZE, edgecolors="black",
                     linewidths=MARKER_EDGE_WIDTH, zorder=12)
        # Value placed outside the square, on the side of the marker
        right, up = z_max >= 0, y_max >= 0
        axis.text(z_max + (0.07 if right else -0.07), y_max + (0.025 if up else -0.025),
                  f"{int(round(abs(values[k])))}", fontsize=FONT_SIZE, color="black",
                  fontweight="bold", horizontalalignment="left" if right else "right",
                  verticalalignment="bottom" if up else "top", clip_on=False, zorder=15)
        location["max_abs"] = abs(values[k])

        axis.set_xlim(-1.2, 1.2)
        axis.set_ylim(-1.2, 1.2)
        axis.set_aspect("equal", adjustable="box")

    figure.tight_layout(pad=0.8, w_pad=0.8, h_pad=0.9)
    # Panel labels (Science: uppercase, 10 pt bold, upper left)
    for axis, label in zip(axes.flat, "ABCD"):
        axis.text(-0.22, 1.06, label, transform=axis.transAxes, fontsize=10, fontweight="bold",
                  ha="left", va="bottom")
    return figure


def main() -> None:
    locations = load_locations()
    figure = create_figure(locations)
    maxima = np.array([location["max_abs"] for location in locations])
    for location in locations:
        distance = abs(location["x"] - TIP_POSITION_MM)
        print(f"{distance:4.0f} mm from the tip (stage x = {location['x']:7.2f} mm): "
              f"largest |strain| within +-150 um = {location['max_abs']:.0f} microstrain")
    print(f"mean {maxima.mean():.0f}, standard deviation {maxima.std():.0f} microstrain (n = 4)")
    for suffix, options in ((".svg", {}), (".png", {"dpi": 300})):
        figure.savefig(HERE / f"FigS3_alignment_sensitivity{suffix}", bbox_inches="tight",
                       pad_inches=0.08, facecolor="white", **options)
    plt.show()


if __name__ == "__main__":
    main()
