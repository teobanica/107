"""Approximate reading of Fig. 2(b) in arXiv:1510.00621v3, PDF page 8.

Usage: python3 reading.py /path/to/1510.00621v3.pdf
This optional step uses PyMuPDF and NumPy. It never writes the figure.
"""

import argparse
import numpy as np
import pymupdf

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("pdf", help="Local PDF of arXiv:1510.00621v3")
args = parser.parse_args()
with pymupdf.open(args.pdf) as doc:
    matches = [i[0] for i in doc[7].get_images() if i[2:4] == (1120, 1160)]
    if len(matches) != 1:
        raise ValueError(
            "Check PDF version and page size. Need the v3 raster at 1120 x 1160."
        )
    pix = pymupdf.Pixmap(doc, matches[0])
    rgb = (
        np.frombuffer(pix.samples, dtype=np.uint8)
        .reshape((pix.height, pix.width, pix.n))[:, :, :3]
        .astype(int)
    )

# Zero-based coordinates, origin at the upper left of the embedded figure.
# Main axes only. Approximate tick positions from the published plot.
red, green, blue = rgb.transpose(2, 0, 1)
mask = (blue > 170) & (blue - red > 120) & (blue - green > 120)
mask[:285] = False
mask[476:] = False
cols = np.flatnonzero(mask.any(axis=0))
if len(cols) < 40 or cols.min() < 490 or cols.max() > 580:
    raise ValueError(
        "Unexpected blue trace. Check the original PDF and tick locations."
    )
rows = np.array([np.median(np.flatnonzero(mask[:, j])) for j in cols])
position = (cols - 585) * (20 / 152)
density = (475 - rows) * (80 / 190)
middle = (position >= -8) & (position <= -4)
print("Approximate graphical readings in atoms per micrometer (arXiv:1510.00621v3)")
for label, w in [
    ("entire blue segment", density),
    ("from -8 to -4 micrometers", density[middle]),
]:
    print(
        f"  {label} ({len(w)} columns): min {w.min():.2f}, mean {w.mean():.2f}, max {w.max():.2f}"
    )
