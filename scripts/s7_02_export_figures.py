"""
s7_02_export_figures.py  --  Stage 7, step 2: the manuscript's figures as TIFF
files, the bitmap format ASME asks for at production.

It reads the figure names from paper/journal/jep_manuscript.tex (so it always
exports exactly the figures the manuscript uses), converts each PNG to a TIFF
with lossless LZW compression and a resolution tag of 300 dpi, numbered in the
order they appear (Fig1.tif, Fig2.tif, ...), and writes them to
paper/journal/figures_tiff/. Check C6 of checks/check_stage7.py has already
made sure each one is sharp enough to print at 300 dpi.

How to run (from the project folder):
    python scripts/s7_02_export_figures.py
Run time: a few seconds. Needs Pillow (installed with matplotlib).
"""

import re
from pathlib import Path

from PIL import Image

PROJECT_DIR = Path(__file__).resolve().parent.parent
MANUSCRIPT = PROJECT_DIR / "paper" / "journal" / "jep_manuscript.tex"
FIGURES = PROJECT_DIR / "paper" / "figures"
OUT = PROJECT_DIR / "paper" / "journal" / "figures_tiff"


def main():
    tex = MANUSCRIPT.read_text()
    # every \includegraphics{...} inside a figure, in the order of the manuscript
    names = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex)
    OUT.mkdir(parents=True, exist_ok=True)
    for number, name in enumerate(names, start=1):
        image = Image.open(FIGURES / name).convert("RGB")      # TIFF without the transparency channel
        target = OUT / f"Fig{number}.tif"
        image.save(target, compression="tiff_lzw", dpi=(300, 300))
        print(f"Fig{number}.tif  <-  {name}  ({image.width} x {image.height} pixels)")
    print(f"{len(names)} figures written to {OUT}")


if __name__ == "__main__":
    main()
