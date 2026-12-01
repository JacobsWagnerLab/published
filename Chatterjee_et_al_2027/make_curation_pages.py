"""Step 2b - build the self-contained HTML pages of the manual curation tool (experiment 1, CJWBb770).

One page per field: phase image (left, clean) and an overlay pane (right) with the Omnipose masks, plus the
fluorescence channels. In the browser you Keep a mask, Join pieces of one cell, Erase, or Draw a mask for an unmasked
cell, then export a JSON file (these JSON files are the 'decisions' used by step 3).

Embedded per page (DATA object): label image as a PNG with label id = 256*R + G (exact), per-label properties
[area_px, major_axis_um, min_row, min_col, max_row, max_col], phase JPEG (full res) and mCherry/GFP JPEGs (half res).
NOTE: the display contrast of the images (percentile stretch, magenta/green) is for viewing only and is approximate;
it does not affect any measurement. All measurements use the raw 16-bit data (step 3).

Usage: python make_curation_pages.py <fov_dir> <masks_dir> <outdir>      (needs curation_page_template.html beside it)
"""
import sys, os, glob, json, io, base64
import numpy as np, tifffile
from PIL import Image
from skimage.measure import regionprops

PX = 0.0656
CONDS = [('PBSonly', 'PBS only', 0), ('0point1TritoninPBS', '0.1% Triton', 1), ('0pointzero1DDMinPBS', '0.01% DDM', 2), ('0point1_DDM_inPBS', '0.1% DDM', 3)]
def cond_of(field):
    for key, name, k in CONDS:
        if key in field: return name, k
    raise ValueError(field)

def uri(arr, fmt, **kw):
    b = io.BytesIO(); Image.fromarray(arr).save(b, fmt, **kw)
    return f"data:image/{fmt.lower()};base64," + base64.b64encode(b.getvalue()).decode()

def stretch(x, lo, hi):
    a, b = np.percentile(x, [lo, hi]); return (np.clip((x - a) / (b - a + 1e-9), 0, 1) * 255).astype(np.uint8)

def main(fov_dir, masks_dir, outdir):
    os.makedirs(outdir, exist_ok=True)
    tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "curation_page_template.html"), encoding="utf8").read()
    fields = sorted((os.path.basename(f)[:-4] for f in glob.glob(os.path.join(fov_dir, "*.npz"))),
                    key=lambda f: (cond_of(f)[1], f.rsplit("_xy", 1)[0], int(f.rsplit("_xy", 1)[1])))
    for n, field in enumerate(fields):
        img = np.load(os.path.join(fov_dir, field + ".npz"))["img"]; H, W = img.shape[1:]
        mask = tifffile.imread(os.path.join(masks_dir, field + "_bactphase_masks.tif")).astype(np.uint32)
        lab = np.zeros((H, W, 3), np.uint8); lab[..., 0] = mask >> 8; lab[..., 1] = mask & 255
        props = {str(r.label): [int(r.area), round(r.axis_major_length * PX, 2), *map(int, r.bbox)] for r in regionprops(mask)}
        half = lambda x: x.astype(np.float32).reshape(H // 2, 2, W // 2, 2).mean((1, 3))
        def tint(x, rgb):
            g = stretch(half(x), 50, 100).astype(np.float32) / 255
            return np.stack([g * c for c in rgb], -1).astype(np.uint8)
        D = dict(field=field, exp="e1", cond=cond_of(field)[0], W=W, H=H,
                 imgs={"Phase": uri(stretch(img[0], 0.5, 99.5), "JPEG", quality=92),
                       "mCherry": uri(tint(img[1], (1, 0, 1)), "JPEG", quality=85),
                       "GFP": uri(tint(img[2], (0, 1, 0)), "JPEG", quality=85)},
                 labels=uri(lab, "PNG"), props=props,
                 prev=(fields[n - 1] + ".html") if n else "", next=(fields[n + 1] + ".html") if n + 1 < len(fields) else "",
                 idx=n + 1, total=len(fields), expname="CJWBb770 (OspA1-28-mRFP1 + cytoplasmic GFP)")
        open(os.path.join(outdir, field + ".html"), "w", encoding="utf8").write(tpl.replace("@@DATA@@", json.dumps(D)))
    print(len(fields), "pages written to", outdir)

if __name__ == "__main__":
    main(*sys.argv[1:4])
