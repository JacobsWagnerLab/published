"""Step 3 - turn the manual curation decisions into curated cell masks and quantify fluorescence.

Inputs
  fov_dir        : step-1 .npz files (img = Trans, mCherry, GFP)
  masks_dir      : step-2 Omnipose masks
  decisions.json : the curation tool's JSON export(s) - one list (or single dict) of per-field records:
                   {field, condition, mask_file, keep:[ids], groups:[[ids],...], drawn:[{points:[[x,y],..], width}]}
  outdir         : results

Curated cell types
  single : an Omnipose mask that was marked "keep"
  joined : several Omnipose pieces of one cell merged into one object. Each piece is dilated 3 iterations with
           a 4-connected structuring element; background pixels covered by >= 2 dilated pieces bridge the gaps
           (gaps up to ~6 px), so the pieces are unioned into one connected object.
  drawn  : a cell without a mask, outlined by hand as a polyline widened to a band (default 6 px wide:
           pixels within width/2 of the line, excluding pixels already belonging to another selected or previously drawn cell).
Only these cells are quantified; no further automatic filtering.

Per-cell value: mean of the RAW uint16 counts of each fluorescence channel over the cell mask (no background
subtraction). Pixel size 0.0656 um.

Usage: python 03_apply_curation_and_quantify.py <fov_dir> <masks_dir> <decisions.json> <outdir>
"""
import sys, os, json
import numpy as np, pandas as pd, tifffile
import scipy.ndimage as ndi
from skimage.draw import line
from skimage.measure import regionprops, label

PX = 0.0656                                 # um per pixel
CROSS = ndi.generate_binary_structure(2, 1)  # 4-connected structuring element

def build_objects(mask, rec):
    H, W = mask.shape
    objs = []
    for i in rec["keep"]:
        objs.append(("single", [i], mask == i))
    for g in rec["groups"]:
        pieces = [mask == i for i in g]
        cnt = sum(ndi.binary_dilation(p, structure=CROSS, iterations=3).astype(int) for p in pieces)
        objs.append(("joined", list(g), np.isin(mask, g) | ((cnt >= 2) & (mask == 0))))
    taken = np.zeros((H, W), bool)
    for _, _, m in objs: taken |= m
    for dr in rec.get("drawn", []) or []:
        P = np.round(np.array(dr["points"])).astype(int); ln = np.zeros((H, W), bool)
        for (x0, y0), (x1, y1) in zip(P[:-1], P[1:]):
            rr, cc = line(y0, x0, y1, x1); k = (rr >= 0) & (rr < H) & (cc >= 0) & (cc < W); ln[rr[k], cc[k]] = True
        m = (ndi.distance_transform_edt(~ln) <= dr["width"] / 2) & ~taken
        objs.append(("drawn", [], m)); taken |= m          # later drawn cells do not overlap earlier ones
    return objs

def main(fov_dir, masks_dir, decisions, outdir):
    os.makedirs(os.path.join(outdir, "masks"), exist_ok=True)
    d = json.load(open(decisions)); d = d if isinstance(d, list) else [d]
    recs = {}
    for r in d: recs[r["field"]] = r             # later records override earlier ones
    rows = []
    for field, rec in sorted(recs.items()):
        mask = tifffile.imread(os.path.join(masks_dir, rec["mask_file"]))
        img = np.load(os.path.join(fov_dir, field + ".npz"))["img"]
        cur = np.zeros(mask.shape, np.uint16); n = 0
        file_, xy = field.rsplit("_xy", 1)
        for typ, ids, m in build_objects(mask, rec):
            if m.sum() == 0: continue
            n += 1; cur[m & (cur == 0)] = n
            rp = regionprops(m.astype(np.uint8))[0]
            minr, minc, maxr, maxc = rp.bbox
            row = dict(condition=rec["condition"], file=file_, xy=int(xy), curated_cell=n, type=typ,
                       source_ids="+".join(map(str, ids)), n_pieces=len(ids), area_px=int(m.sum()),
                       area_um2=m.sum() * PX ** 2, major_um=rp.axis_major_length * PX, minor_um=rp.axis_minor_length * PX,
                       aspect=rp.axis_major_length / max(rp.axis_minor_length, 1e-9), solidity=rp.solidity,
                       touches_border=int(minr == 0 or minc == 0 or maxr == mask.shape[0] or maxc == mask.shape[1]))
            for ch, k in (("mCherry", 1), ("GFP", 2)):
                v = img[k][m]
                row[f"mean_{ch}_raw"] = float(v.mean()); row[f"sat_frac_{ch}"] = float((v >= 65535).mean())
            rows.append(row)
        tifffile.imwrite(os.path.join(outdir, "masks", field.replace("_xy", "_xy") + "_curated_masks.tif"), cur, compression="zlib")
    df = pd.DataFrame(rows)
    cols = ["condition","file","xy","curated_cell","type","source_ids","n_pieces","area_px","area_um2","major_um","minor_um",
            "aspect","solidity","touches_border","mean_mCherry_raw","sat_frac_mCherry","mean_GFP_raw","sat_frac_GFP"]
    df[cols].to_csv(os.path.join(outdir, "per_cell_fluorescence_bact_phase_omni_CURATED.csv"), index=False)
    print(df.groupby("condition").size())

if __name__ == "__main__":
    main(*sys.argv[1:5])
