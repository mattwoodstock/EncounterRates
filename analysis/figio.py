"""Figure export for Ecology Letters (Wiley): 600 dpi PNG and LZW-compressed TIFF, plus vector PDF.

Sizes follow Wiley guidance (80–180 mm wide): single column 82 mm, double column 173 mm.
Text is set at 6–8 pt at final size; save() raises any smaller text to MIN_PT.
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.text import Text
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DPI = 600
MIN_PT = 6.0                                # smallest text size at final print size
MM = 1 / 25.4
SINGLE, DOUBLE = 82 * MM, 173 * MM          # figure widths in inches

PRINT_RC = {"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "legend.title_fontsize": 6.5,
            "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
            "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 1.2,
            "lines.markersize": 3.5, "savefig.dpi": DPI, "savefig.bbox": "tight",
            "savefig.pad_inches": 0.03, "pdf.fonttype": 42}


def save(fig, stem, sub=None):
    """Write figures/<stem>.png, figures/tiff/<stem>.tiff and figures/pdf/<stem>.pdf, or the same
    under figures/<sub>/ when sub is given (used for the large Appendix S4 set, whose TIFF and
    PDF copies are not tracked in git and are rebuilt by analysis/relationships.py)."""
    base = FIG / sub if sub else FIG
    (base / "tiff").mkdir(parents=True, exist_ok=True)
    (base / "pdf").mkdir(parents=True, exist_ok=True)
    small = 0
    for t in fig.findobj(Text):              # enforce the minimum text size
        if t.get_text() and t.get_fontsize() < MIN_PT:
            t.set_fontsize(MIN_PT); small += 1
    png = base / f"{stem}.png"
    fig.savefig(png, dpi=DPI)
    fig.savefig(base / "pdf" / f"{stem}.pdf", dpi=300)
    im = Image.open(png).convert("RGB")
    im.save(base / "tiff" / f"{stem}.tiff", compression="tiff_lzw", dpi=(DPI, DPI))
    w_mm = im.width / DPI * 25.4
    flag = "" if 75 <= w_mm <= 180 else "  <-- outside 80–180 mm"
    print(f"{stem}: {w_mm:.0f} × {im.height / DPI * 25.4:.0f} mm at {DPI} dpi{flag}"
          + (f"  ({small} text items raised to {MIN_PT:g} pt)" if small else ""))
    plt.close(fig)
