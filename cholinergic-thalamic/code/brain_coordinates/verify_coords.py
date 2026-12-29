#!/usr/bin/env python3
"""verify_coords.py - check registry coordinates against their source atlas.

    python3 brain_coordinates/verify_coords.py

Reads the coordinate registry (coordinates_public.csv + coordinates_restricted.csv)
and, for every coordinate whose atlas has a label file we can locate, computes the
label's weighted centre of mass in MNI mm and reports the distance to the stored
coordinate. No dependencies beyond numpy (parses NIfTI-1 directly).

Currently wired for the Bianciardi BrainstemNavigator (LDTg, PPT). Add more atlases
by extending ATLAS_FILES. This is the automated node-integrity gate: a coordinate
that drifts from its atlas COM by > TOL_MM is flagged.
"""
import csv, gzip, os, struct, sys
import numpy as np

TOL_MM = 6.0
HERE = os.path.dirname(os.path.abspath(__file__))
BSN = "/path/to/Downloads/BrainstemNavigatorv1.0 2/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35"

# (set, label, hemi) -> atlas label file
ATLAS_FILES = {
    ("cholthal", "LDTg", "L"): os.path.join(BSN, "LDTg_CGPn_l.nii.gz"),
    ("cholthal", "LDTg", "R"): os.path.join(BSN, "LDTg_CGPn_r.nii.gz"),
    ("cholthal", "PPT",  "L"): os.path.join(BSN, "PTg_l.nii.gz"),
    ("cholthal", "PPT",  "R"): os.path.join(BSN, "PTg_r.nii.gz"),
}
_DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32,
       64: np.float64, 256: np.int8, 512: np.uint16, 768: np.uint32}


def com_mm(path):
    with gzip.open(path, "rb") as f:
        raw = f.read()
    hdr = raw[:348]
    dim = struct.unpack_from("<8h", hdr, 40)
    nx, ny, nz = dim[1], dim[2], dim[3]
    datatype = struct.unpack_from("<h", hdr, 70)[0]
    vox_off = int(struct.unpack_from("<f", hdr, 108)[0])
    M = np.array([struct.unpack_from("<4f", hdr, o) for o in (280, 296, 312)] + [[0, 0, 0, 1]])
    dt = _DT[datatype]
    n = nx * ny * nz * np.dtype(dt).itemsize
    data = np.frombuffer(raw[vox_off:vox_off + n], dtype=dt).reshape((nz, ny, nx)).transpose(2, 1, 0)
    ijk = np.array(np.nonzero(data > 0), dtype=float)
    w = data[data > 0].astype(float)
    c = (ijk * w).sum(1) / w.sum()
    return (M @ np.array([c[0], c[1], c[2], 1.0]))[:3]


def rows():
    for fn in ("coordinates_public.csv", "coordinates_restricted.csv"):
        p = os.path.join(HERE, fn)
        if not os.path.exists(p):
            continue
        with open(p) as f:
            for row in csv.DictReader(f):
                yield row


def main():
    checked = fails = 0
    print(f"{'set/label/hemi':22} {'stored xyz':>22} {'atlas COM':>22} {'dist':>7}")
    for row in rows():
        key = (row["set"], row["label"], row["hemi"])
        atlas = ATLAS_FILES.get(key)
        if not atlas:
            continue
        if not os.path.exists(atlas):
            print(f"{'/'.join(key):22} ATLAS FILE MISSING: {atlas}")
            fails += 1
            continue
        stored = np.array([float(row["x"]), float(row["y"]), float(row["z"])])
        mm = com_mm(atlas)
        d = float(np.linalg.norm(mm - stored))
        flag = "" if d <= TOL_MM else "  <-- DRIFT"
        if d > TOL_MM:
            fails += 1
        checked += 1
        print(f"{'/'.join(key):22} ({stored[0]:+6.1f},{stored[1]:+6.1f},{stored[2]:+6.1f}) "
              f"({mm[0]:+6.1f},{mm[1]:+6.1f},{mm[2]:+6.1f}) {d:6.2f}mm{flag}")
    print(f"\n{checked} coordinate(s) checked, {fails} flagged (tol {TOL_MM} mm).")
    print("Not checked here: Neuromorphometrics-sourced coords (add its atlas + label index to ATLAS_FILES).")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
