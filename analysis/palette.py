"""Shared Wes Anderson colours for every figure (from the wesanderson R package palettes).

Categorical order validated for colour-vision deficiency and lightness (dataviz validator):
Darjeeling2 blue, Darjeeling1 orange, teal and red, Zissou1 gold, GrandBudapest1 pink.
Ordered values use the Zissou1 continuous ramp. Grey marks reference settings.
"""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_hex

WES = ["#046C9A", "#F98400", "#00A08A", "#F21A00", "#E1AF00", "#FD6467"]
ZISSOU1 = ["#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00"]
ZISSOU_CMAP = LinearSegmentedColormap.from_list("Zissou1", ZISSOU1)
TEXT, TEXT2, GRID, GREY = "#191919", "#666666", "#e5e5e5", "#b9b9b9"


def zissou(k):
    """k colours evenly spaced along the Zissou1 ramp (low → high)."""
    return [to_hex(ZISSOU_CMAP(x)) for x in np.linspace(0, 1, k)]
