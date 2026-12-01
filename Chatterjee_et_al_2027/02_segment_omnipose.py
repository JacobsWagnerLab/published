"""Step 2 - segment the phase-contrast channel with Omnipose (pretrained bact_phase_omni).

Omnipose 1.1.4 (package cellpose_omni), CPU. Settings: channels=[0,0] (phase only), diameter=None,
rescale=None (native pixel size), mask_threshold=0, flow_threshold=0, omni=True, cluster=False,
resample=True, tile=True, min_size=15.

Output: <outdir>/<field>_bactphase_masks.tif   (uint16 label image, 0 = background)
Resumable: fields whose mask already exists are skipped.

Usage:  python 02_segment_omnipose.py <fov_dir_from_step1> <outdir>
"""
import sys, os, glob
import numpy as np, tifffile
from cellpose_omni import models

def main(fov_dir, outdir):
    os.makedirs(outdir, exist_ok=True)
    model = models.CellposeModel(gpu=False, model_type="bact_phase_omni")
    for f in sorted(glob.glob(os.path.join(fov_dir, "*.npz"))):
        field = os.path.basename(f)[:-4]
        out = os.path.join(outdir, f"{field}_bactphase_masks.tif")
        if os.path.exists(out): continue
        phase = np.load(f)["img"][0].astype(np.float32)
        masks, flows, styles = model.eval(phase, channels=[0, 0], diameter=None, rescale=None,
                                          mask_threshold=0, flow_threshold=0, omni=True, cluster=False,
                                          resample=True, tile=True, min_size=15)
        tifffile.imwrite(out, masks.astype(np.uint16), compression="zlib")
        print(field, int(masks.max()), "objects", flush=True)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
