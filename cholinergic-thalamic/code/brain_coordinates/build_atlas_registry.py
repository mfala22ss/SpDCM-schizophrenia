#!/usr/bin/env python3
"""build_atlas_registry.py - generate the full-brain coordinate registry.

    python3 brain_coordinates/build_atlas_registry.py

Emits every region's centre of mass, with its ORIGINAL atlas name and label, from:
  - Neuromorphometrics (SPM tpm)              whole brain + cerebellum + coarse brainstem  -> PUBLIC
  - BrainstemNavigator 2a (brainstem nuclei)  detailed brainstem                            -> RESTRICTED
  - BrainstemNavigator 2b (diencephalic)      thalamic subnuclei, geniculates              -> RESTRICTED

Writes:
  coordinates_atlas_public.csv       (Neuromorphometrics; nc)
  coordinates_atlas_restricted.csv   (BrainstemNavigator; Bianciardi, gitignored)

Columns: atlas, original_name, original_label, hemi, x, y, z, radius_mm, space,
         redistributable, nvox
radius_mm is left blank (these are reference COMs, not chosen DCM nodes). numpy only.
"""
import csv, glob, gzip, os, re, struct
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NMM_NII = "/path/to/datasets/spm/tpm/labels_Neuromorphometrics.nii"
NMM_XML = "/path/to/datasets/spm/tpm/labels_Neuromorphometrics.xml"
BSN_ROOT = "/path/to/Downloads/BrainstemNavigatorv1.0 2/1.0"
BSN_DIRS = {
    "BrainstemNavigator-Brainstem":  "2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35",
    "BrainstemNavigator-Diencephalic": "2b.DiencephalicNucleiAtlas_MNI/labels_thresholded_binary_0.35",
}
_DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32,
       64: np.float64, 256: np.int8, 512: np.uint16, 768: np.uint32}

# Abbreviation -> full name, from the atlas's own Documentation/ListofNuclei.pdf.
NUCLEUS_NAMES = {
    "CLi_RLi": "Caudal-rostral linear raphe", "CnF": "Cuneiform nucleus",
    "DR": "Dorsal raphe", "IC": "Inferior colliculus",
    "iMRt": "Inferior medullary reticular formation",
    "iMRtl": "Inferior medullary reticular formation, lateral part",
    "iMRtm": "Inferior medullary reticular formation, medial part",
    "ION": "Inferior olivary nucleus", "isRt": "Isthmic reticular formation",
    "LC": "Locus coeruleus",
    "LDTg_CGPn": "Laterodorsal tegmental nucleus - central gray of the rhomboencephalon",
    "LPB": "Lateral parabrachial nucleus",
    "MiTg_PBG": "Microcellular tegmental nucleus - parabigeminal nucleus",
    "MnR": "Median raphe", "MPB": "Medial parabrachial nucleus",
    "mRt": "Mesencephalic reticular formation",
    "mRta": "Mesencephalic reticular formation, anterior part",
    "mRtd": "Mesencephalic reticular formation, dorsal part",
    "mRtl": "Mesencephalic reticular formation, lateral part",
    "PAG": "Periaqueductal gray", "PCRtA": "Parvicellular reticular nucleus, alpha part",
    "PMnR": "Paramedian nucleus",
    "PnO_PnC": "Pontine reticular nucleus, oral and caudal parts",
    "PTg": "Pedunculotegmental (pedunculopontine) nucleus",
    "RMg": "Raphe magnus", "RN": "Red nucleus",
    "RN1": "Red nucleus, subregion 1", "RN2": "Red nucleus, subregion 2",
    "ROb": "Raphe obscurus", "RPa": "Raphe pallidus", "SC": "Superior colliculus",
    "sMRt": "Superior medullary reticular formation",
    "sMRtl": "Superior medullary reticular formation, lateral part",
    "sMRtm": "Superior medullary reticular formation, medial part",
    "SN": "Substantia nigra",
    "SN1": "Substantia nigra, subregion 1 (reticulata)",
    "SN2": "Substantia nigra, subregion 2 (compacta)",
    "SOC": "Superior olivary complex", "SubC": "Subcoeruleus nucleus",
    "Ve": "Vestibular nuclei complex", "VSM": "Viscero-sensory-motor nuclei complex",
    "VTA_PBP": "Ventral tegmental area - parabrachial pigmented nucleus complex",
    "LG": "Lateral geniculate nucleus", "MG": "Medial geniculate nucleus",
    "STh": "Subthalamic nucleus", "STh1": "Subthalamic nucleus, subregion 1",
    "STh2": "Subthalamic nucleus, subregion 2",
}


def full_name_of(base):
    key = re.sub(r"_(l|r)$", "", base)          # strip hemisphere suffix
    return NUCLEUS_NAMES.get(key, base)


def _read(path):
    raw = gzip.open(path, "rb").read() if path.endswith(".gz") else open(path, "rb").read()
    h = raw[:348]
    d = struct.unpack_from("<8h", h, 40)
    dt = _DT[struct.unpack_from("<h", h, 70)[0]]
    vox = int(struct.unpack_from("<f", h, 108)[0])
    M = np.array([struct.unpack_from("<4f", h, o) for o in (280, 296, 312)] + [[0, 0, 0, 1]])
    n = d[1] * d[2] * d[3] * np.dtype(dt).itemsize
    data = np.frombuffer(raw[vox:vox + n], dtype=dt).reshape((d[3], d[2], d[1])).transpose(2, 1, 0)
    return data, M


def _com(mask, M):
    ijk = np.array(np.nonzero(mask), dtype=float)
    if ijk.shape[1] == 0:
        return None, 0
    c = ijk.mean(1)
    return (M @ np.array([c[0], c[1], c[2], 1.0]))[:3], int(mask.sum())


def hemi_from(name):
    n = name.lower()
    if n.startswith("right") or n.endswith("_r") or "_r" == n[-2:]:
        return "R"
    if n.startswith("left") or n.endswith("_l"):
        return "L"
    return "M"


def neuromorphometrics():
    rows = []
    if not (os.path.exists(NMM_NII) and os.path.exists(NMM_XML)):
        return rows
    xml = open(NMM_XML).read()
    idx2name = {int(i): n for i, n in re.findall(r"<index>(\d+)</index>\s*<name>([^<]+)</name>", xml)}
    data, M = _read(NMM_NII)
    for idx, name in sorted(idx2name.items()):
        mm, nv = _com(data == idx, M)
        if mm is None:
            continue
        rows.append(["Neuromorphometrics", name, name, str(idx), hemi_from(name),
                     f"{mm[0]:.1f}", f"{mm[1]:.1f}", f"{mm[2]:.1f}", "", "MNI152", "nc", nv])
    return rows


def brainstem_navigator():
    rows = []
    for atlas, sub in BSN_DIRS.items():
        d = os.path.join(BSN_ROOT, sub)
        if not os.path.isdir(d):
            continue
        for f in sorted(glob.glob(os.path.join(d, "*.nii.gz"))):
            base = os.path.basename(f)[:-7]
            data, M = _read(f)
            mm, nv = _com(data > 0, M)
            if mm is None:
                continue
            rows.append([atlas, base, full_name_of(base), base, hemi_from(base),
                         f"{mm[0]:.1f}", f"{mm[1]:.1f}", f"{mm[2]:.1f}", "", "MNI152-2009b", "no", nv])
    return rows


HDR = ["atlas", "original_name", "full_name", "original_label", "hemi", "x", "y", "z",
       "radius_mm", "space", "redistributable", "nvox"]


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(HDR)
        w.writerows(rows)
    print(f"  wrote {len(rows):4d} regions -> {os.path.basename(path)}")


def main():
    pub = neuromorphometrics()
    res = brainstem_navigator()
    print("Full-brain coordinate registry:")
    write(os.path.join(HERE, "coordinates_atlas_public.csv"), pub)
    write(os.path.join(HERE, "coordinates_atlas_restricted.csv"), res)
    print(f"total: {len(pub) + len(res)} regions "
          f"({len(pub)} Neuromorphometrics + {len(res)} BrainstemNavigator).")


if __name__ == "__main__":
    main()
