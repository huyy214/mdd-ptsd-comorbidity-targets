"""Crop the white margins of the PyMOL renders and centre the content on a white canvas of the
board-slot size (600 dpi).  usage: python F3_crop.py"""
import os
import numpy as np
from PIL import Image

R = os.environ.get("F3_RENDER_DIR", "render")   # folder with the PyMOL renders; set F3_RENDER_DIR


def fit(src, dst, w_mm, h_mm, dpi=600, margin=0.03):
    im = Image.open(src).convert("RGB")
    a = np.asarray(im)
    ys, xs = np.where((a < 245).any(axis=2))
    c = im.crop((int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1))
    W, H = int(round(w_mm / 25.4 * dpi)), int(round(h_mm / 25.4 * dpi))
    k = min((1 - 2 * margin) * W / c.size[0], (1 - 2 * margin) * H / c.size[1])
    c = c.resize((max(1, int(round(c.size[0] * k))), max(1, int(round(c.size[1] * k)))), Image.LANCZOS)
    canvas = Image.new("RGB", (W, H), "white")
    canvas.paste(c, ((W - c.size[0]) // 2, (H - c.size[1]) // 2))
    canvas.save(dst, dpi=(dpi, dpi))
    print("%s: content %s px, scale %.2f, canvas %s px" % (os.path.basename(dst), c.size, k, canvas.size))


fit(os.path.join(R, "F3_pocket.png"), os.path.join(R, "Fig5_H_site_56x24.png"), 56.3, 24.0)
import os as _os
if _os.path.exists(_os.path.join(R, "lim_pocket.png")):
    fit(_os.path.join(R, "lim_pocket.png"), _os.path.join(R, "Fig5_K_site_56x24.png"), 56.3, 24.0)
fit(os.path.join(R, "F3_overview.png"), os.path.join(R, "F3_overview_4x3.png"), 120.0, 90.0)
