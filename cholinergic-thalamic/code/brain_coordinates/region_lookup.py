#!/usr/bin/env python3
"""region_lookup.py - type a region name, get its MNI coordinates.

    python3 brain_coordinates/region_lookup.py hippocampus
    python3 brain_coordinates/region_lookup.py LDTg
    python3 brain_coordinates/region_lookup.py "anterior insula"

Searches two atlases and returns each match's weighted centre of mass in MNI mm:
  - Neuromorphometrics (SPM tpm)         ~140 cortical/subcortical regions (by XML name)
  - BrainstemNavigator (Bianciardi)      ~80 brainstem nuclei (by file name)
Case-insensitive substring match. numpy only (parses NIfTI-1 directly).
"""
import gzip, os, re, struct, sys
import numpy as np

NMM_NII = "/path/to/datasets/spm/tpm/labels_Neuromorphometrics.nii"
NMM_XML = "/path/to/datasets/spm/tpm/labels_Neuromorphometrics.xml"
BSN = "/path/to/Downloads/BrainstemNavigatorv1.0 2/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35"
_DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32,
       64: np.float64, 256: np.int8, 512: np.uint16, 768: np.uint32}


def _read_nii(path):
    raw = gzip.open(path, "rb").read() if path.endswith(".gz") else open(path, "rb").read()
    hdr = raw[:348]
    dim = struct.unpack_from("<8h", hdr, 40)
    nx, ny, nz = dim[1], dim[2], dim[3]
    dt = _DT[struct.unpack_from("<h", hdr, 70)[0]]
    vox = int(struct.unpack_from("<f", hdr, 108)[0])
    M = np.array([struct.unpack_from("<4f", hdr, o) for o in (280, 296, 312)] + [[0, 0, 0, 1]])
    n = nx * ny * nz * np.dtype(dt).itemsize
    data = np.frombuffer(raw[vox:vox + n], dtype=dt).reshape((nz, ny, nx)).transpose(2, 1, 0)
    return data, M


def _com(mask, M):
    ijk = np.array(np.nonzero(mask), dtype=float)
    if ijk.shape[1] == 0:
        return None, 0
    c = ijk.mean(1)
    return (M @ np.array([c[0], c[1], c[2], 1.0]))[:3], int(mask.sum())


# generic anatomical words dropped from the query so full phrases still match
STOP = {"cortex", "area", "gyrus", "region", "nucleus", "the", "of", "proper",
        "left", "right", "l", "r"}


def _match(name, toks):
    nl = name.lower()
    return all(t in nl for t in toks)


def search(query):
    toks = [t for t in re.findall(r"[a-z0-9]+", query.lower()) if t not in STOP]
    if not toks:
        toks = [query.lower()]           # query was all stop-words; fall back to raw
    hits = []
    # --- Neuromorphometrics: index -> name from xml, COM of voxels==index ---
    if os.path.exists(NMM_NII) and os.path.exists(NMM_XML):
        xml = open(NMM_XML).read()
        idx2name = {int(i): n for i, n in re.findall(r"<index>(\d+)</index>\s*<name>([^<]+)</name>", xml)}
        data, M = _read_nii(NMM_NII)
        for idx, name in idx2name.items():
            if _match(name, toks):
                mm, nv = _com(data == idx, M)
                if mm is not None:
                    hits.append((name, "Neuromorphometrics", mm, nv))
    # --- BrainstemNavigator: match file names ---
    if os.path.isdir(BSN):
        for fn in sorted(os.listdir(BSN)):
            if not fn.endswith(".nii.gz"):
                continue
            base = fn[:-7]
            if _match(base, toks):
                data, M = _read_nii(os.path.join(BSN, fn))
                mm, nv = _com(data > 0, M)
                if mm is not None:
                    hits.append((base, "BrainstemNavigator", mm, nv))
    return hits


def main():
    if len(sys.argv) < 2:
        print("usage: python3 region_lookup.py <region name>"); sys.exit(2)
    query = " ".join(sys.argv[1:])
    hits = search(query)
    if not hits:
        print(f'no region matching "{query}" in either atlas.'); sys.exit(1)
    print(f'{"region":40} {"atlas":20} {"x":>6} {"y":>6} {"z":>6} {"nvox":>7}')
    for name, atlas, mm, nv in hits:
        print(f"{name[:40]:40} {atlas:20} {mm[0]:+6.1f} {mm[1]:+6.1f} {mm[2]:+6.1f} {nv:7d}")
    print(f"\n{len(hits)} match(es). MNI mm, weighted centre of mass.")


if __name__ == "__main__":
    main()
