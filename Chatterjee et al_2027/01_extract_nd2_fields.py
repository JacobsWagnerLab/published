"""Step 1 - split the Nikon .nd2 files of experiment 1 (CJWBb770) into one array per field of view.

Each output file  <outdir>/<nd2 name>_xy<N>.npz  holds
    img : uint16 array (3, 2048, 2048) = channels [Trans (phase), mCherry, GFP]
(pixel size 0.0656 um).

Usage:  python 01_extract_nd2_fields.py <folder_with_nd2> <outdir>
"""
import sys, os, glob
import numpy as np
import nd2

def main(nd2_dir, outdir):
    os.makedirs(outdir, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(nd2_dir, "*.nd2"))):
        stem = os.path.splitext(os.path.basename(f))[0]
        with nd2.ND2File(f) as n:
            names = [c.channel.name for c in n.metadata.channels]
            assert names == ["Trans", "mCherry", "GFP"], names
            a = n.asarray()                       # (P, C, Y, X) or (C, Y, X)
        if a.ndim == 3: a = a[None]
        for p in range(a.shape[0]):
            np.savez_compressed(os.path.join(outdir, f"{stem}_xy{p+1}.npz"), img=a[p])
        print(stem, a.shape[0], "fields")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
