"""Shared Wes Anderson colors for every figure (from the wesanderson R package palettes).

Categorical order validated for color-vision deficiency and lightness (dataviz validator):
Darjeeling2 blue, Darjeeling1 orange, teal and red, Zissou1 gold, GrandBudapest1 pink.
Ordered values use ORDERED (validated for neighboring-level contrast). Gray marks reference settings.
"""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_hex

WES = ["#046C9A", "#F98400", "#00A08A", "#F21A00", "#E1AF00", "#FD6467"]
# Ordered ramp (cool → warm → dark) built from Wes Anderson colors so that neighboring
# levels stay distinguishable (validated): Darjeeling2 blue, Darjeeling1 teal, Zissou1 gold,
# GrandBudapest1 pink, FantasticFox1 red; GrandBudapest1 brown closes a sixth level.
ORDERED = ["#046C9A", "#00A08A", "#E1AF00", "#FD6467", "#B40F20", "#5B1A18"]
ORDERED_CMAP = LinearSegmentedColormap.from_list("wes_ordered", ORDERED)
TEXT, TEXT2, GRID, GRAY = "#191919", "#666666", "#e5e5e5", "#b9b9b9"


def zissou(k):
    """k distinguishable ordered colors (low → high). Up to six levels use the validated
    colors directly; more levels interpolate between them."""
    if k <= 5:
        idx = np.round(np.linspace(0, 4, k)).astype(int) if k > 1 else [0]
        return [ORDERED[i] for i in idx]
    if k == 6:
        return list(ORDERED)
    print(f"palette: {k} ordered levels exceed six; interpolating")
    return [to_hex(ORDERED_CMAP(x)) for x in np.linspace(0, 1, k)]
