"""Reproducible loader and verifier for 8 independent real public multi-view benchmarks."""
from __future__ import annotations

import io
import struct
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import zipfile
import zlib

import numpy as np
from scipy.io import loadmat
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.feature_extraction.text import TfidfTransformer


DATASETS: List[str] = [
    "UCI-HAR",
    "UCI-mfeat",
    "Caltech101-7",
    "BBC4view",
    "Prokaryotic",
    "MSRC-v1",
    "3Sources",
    "Yale",
]

STRESS_DATASETS: List[str] = ["BBC4view", "MSRC-v1", "3Sources", "Yale"]
PHASE_DATASETS: List[str] = ["BBC4view", "MSRC-v1"]

DATASET_SPECS: Dict[str, Dict[str, object]] = {
    "UCI-HAR": {
        "domain": "Wearable IMU",
        "urls": ["https://archive.ics.uci.edu/static/public/240/human+activity+recognition+using+smartphones.zip"],
        "filename": "uci_har.zip",
        "view_names": ["Time-Acc", "Time-Gyro", "Freq-IMU"],
    },
    "UCI-mfeat": {
        "domain": "Handwritten Digits",
        "urls": [
            "https://archive.ics.uci.edu/static/public/72/multiple+features.zip",
            "https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/Handwritten.mat",
        ],
        "filename": "uci_mfeat.zip",
        "view_names": ["fou", "fac", "kar", "pix", "zer", "mor"],
    },
    "Caltech101-7": {
        "domain": "Object Images",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/Caltech101-7.mat"],
        "filename": "Caltech101-7.mat",
        "view_names": ["Gabor", "WM", "CENTRIST", "HOG", "GIST", "LBP"],
    },
    "BBC4view": {
        "domain": "News Text Segments",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/BBC4view.mat"],
        "filename": "BBC4view.mat",
        "view_names": ["Seg1", "Seg2", "Seg3", "Seg4"],
    },
    "Prokaryotic": {
        "domain": "Microbial Genomics",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/Prokaryotic.mat"],
        "filename": "Prokaryotic.mat",
        "view_names": ["Proteome", "Genome", "Text"],
    },
    "MSRC-v1": {
        "domain": "Scene Images",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/MSRC-v5.mat"],
        "filename": "MSRC-v5.mat",
        "view_names": ["CM", "HOG", "GIST", "LBP", "CENTRIST"],
    },
    "3Sources": {
        "domain": "Multi-Source News",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/3Sources.mat"],
        "filename": "3Sources.mat",
        "view_names": ["BBC", "Reuters", "Guardian"],
    },
    "Yale": {
        "domain": "Face Illumination",
        "urls": ["https://raw.githubusercontent.com/ChuanbinZhang/Multi-view-datasets/master/Yale.mat"],
        "filename": "Yale.mat",
        "view_names": ["Intensity", "LBP", "Gabor"],
    },
}


def _download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(
        ["curl", "-fL", "--retry", "4", "--retry-delay", "2", "--max-time", "120", "-o", str(tmp), url],
        check=True,
    )
    if not tmp.exists() or tmp.stat().st_size < 1024:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Download produced empty/small file from {url}")
    tmp.replace(dest)
    return dest


def _to_dense_float(mat_obj: object) -> np.ndarray:
    while isinstance(mat_obj, np.ndarray) and mat_obj.dtype == object and mat_obj.size == 1:
        mat_obj = mat_obj.item()
    if sp.issparse(mat_obj):
        arr = mat_obj.tocsc().toarray()
    else:
        arr = np.asarray(mat_obj)
    return np.asarray(arr, dtype=np.float32)


def _extract_labels(mat: Dict[str, object]) -> np.ndarray:
    candidates = ["Y", "y", "truelabel", "truth", "gt", "labels", "label", "gnd"]
    raw = None
    for key in candidates:
        if key in mat:
            raw = mat[key]
            break
    if raw is None:
        raise KeyError(f"Could not find label key in .mat keys: {list(mat.keys())}")
    while isinstance(raw, np.ndarray) and raw.dtype == object:
        raw = raw.flat[0]
    y = np.asarray(raw).ravel()
    _, y_int = np.unique(y, return_inverse=True)
    return y_int.astype(np.int64)


def _safe_loadmat(mat_path: Path) -> Dict[str, object]:
    """Load MATLAB v5 .mat file, handling unpadded miCOMPRESSED tag streams cleanly."""
    try:
        return loadmat(str(mat_path))
    except TypeError:
        raw = mat_path.read_bytes()
        buf = bytearray(raw[:128])
        pos = 128
        while pos + 8 <= len(raw):
            dtype, dlen = struct.unpack("<II", raw[pos : pos + 8])
            if dtype == 15 and pos + 8 + dlen <= len(raw):
                decompressed = zlib.decompress(raw[pos + 8 : pos + 8 + dlen])
                buf.extend(decompressed)
                if len(decompressed) % 8:
                    buf.extend(b"\x00" * (8 - (len(decompressed) % 8)))
                pos += 8 + dlen
            elif 1 <= dtype <= 18 and pos + 8 + dlen <= len(raw):
                chunk = raw[pos : pos + 8 + dlen]
                buf.extend(chunk)
                if len(chunk) % 8:
                    buf.extend(b"\x00" * (8 - (len(chunk) % 8)))
                pos += 8 + dlen
                if pos % 8 != 0:
                    pos += 8 - (pos % 8)
            else:
                break
        return loadmat(io.BytesIO(bytes(buf)))


def _extract_mat_views(mat: Dict[str, object], n_samples: int) -> List[np.ndarray]:
    if "X" in mat:
        x_obj = mat["X"]
    elif "data" in mat:
        x_obj = mat["data"]
    elif "fea" in mat:
        x_obj = mat["fea"]
    else:
        raise KeyError(f"Could not find view container key in .mat keys: {list(mat.keys())}")

    if isinstance(x_obj, np.ndarray) and x_obj.dtype == object:
        raw_views = [_to_dense_float(x_obj.flat[i]) for i in range(x_obj.size)]
    else:
        raise ValueError(f"Unexpected non-cell view container type: {type(x_obj)}")

    aligned: List[np.ndarray] = []
    for arr in raw_views:
        if arr.ndim != 2:
            arr = arr.reshape(arr.shape[0], -1)
        if arr.shape[0] == n_samples:
            aligned.append(arr)
        elif arr.shape[1] == n_samples:
            aligned.append(arr.T.copy())
        else:
            raise ValueError(f"View shape {arr.shape} incompatible with n_samples={n_samples}")
    return aligned


def clean_and_cap_views(
    views: List[np.ndarray], max_features: int = 2000
) -> Tuple[List[np.ndarray], List[int], List[int]]:
    """Filter non-finite/zero-variance columns, apply LSA on sparse BoW text, and cap huge views."""
    cleaned: List[np.ndarray] = []
    raw_dims: List[int] = []
    final_dims: List[int] = []
    for v in views:
        arr = np.asarray(v, dtype=np.float32)
        raw_dims.append(int(arr.shape[1]))
        arr = np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)
        stds = arr.std(axis=0)
        keep = stds > 1e-8
        if not np.any(keep):
            raise ValueError("View has zero non-constant columns after filtering")
        arr = arr[:, keep]
        if float(arr.min()) >= 0.0 and float((arr == 0).mean()) > 0.90 and arr.shape[1] > 2000:
            n_comp = min(64, max(24, arr.shape[0] // 7), arr.shape[1] - 1, arr.shape[0] - 1)
            tfidf = TfidfTransformer().fit_transform(arr)
            arr = TruncatedSVD(n_components=n_comp, random_state=42).fit_transform(tfidf).astype(np.float32)
        elif max_features > 0 and arr.shape[1] > max_features:
            vars_col = arr.var(axis=0)
            top_idx = np.sort(np.argsort(vars_col)[-max_features:])
            arr = arr[:, top_idx]
        cleaned.append(np.ascontiguousarray(arr, dtype=np.float32))
        final_dims.append(int(arr.shape[1]))
    return cleaned, raw_dims, final_dims


def _load_uci_har(data_dir: Path) -> Tuple[List[np.ndarray], np.ndarray, List[str]]:
    zip_path = _download_file(str(DATASET_SPECS["UCI-HAR"]["urls"][0]), data_dir / "uci_har.zip")
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
        nested = [n for n in names if n.lower().endswith("uci har dataset.zip")]
        if nested:
            inner_bytes = io.BytesIO(zf.read(nested[0]))
            inner_zf = zipfile.ZipFile(inner_bytes, "r")
        else:
            inner_zf = zf
        try:
            inames = inner_zf.namelist()
            feat_mem = next(n for n in inames if n.endswith("features.txt") and "info" not in n.lower())
            x_mem = next(n for n in inames if n.endswith("test/X_test.txt"))
            y_mem = next(n for n in inames if n.endswith("test/y_test.txt"))

            feat_lines = inner_zf.read(feat_mem).decode("utf-8").splitlines()
            feat_names = [line.strip().split(maxsplit=1)[1] for line in feat_lines if line.strip()]
            X = np.loadtxt(io.BytesIO(inner_zf.read(x_mem)), dtype=np.float32)
            y_raw = np.loadtxt(io.BytesIO(inner_zf.read(y_mem)), dtype=np.int64).ravel()
        finally:
            if inner_zf is not zf:
                inner_zf.close()

    assert X.shape[1] == len(feat_names) == 561, f"Unexpected UCI-HAR shape {X.shape}, {len(feat_names)}"
    idx_tacc, idx_tgyro, idx_freq = [], [], []
    for i, fname in enumerate(feat_names):
        if fname.startswith("f"):
            idx_freq.append(i)
        elif fname.startswith("t") and "Gyro" in fname:
            idx_tgyro.append(i)
        elif fname.startswith("t") and "Acc" in fname:
            idx_tacc.append(i)
        elif "Gyro" in fname:
            idx_tgyro.append(i)
        else:
            idx_tacc.append(i)
    assert len(idx_tacc) >= 10 and len(idx_tgyro) >= 10 and len(idx_freq) >= 10
    assert len(idx_tacc) + len(idx_tgyro) + len(idx_freq) == 561
    _, y_int = np.unique(y_raw, return_inverse=True)
    views = [X[:, idx_tacc], X[:, idx_tgyro], X[:, idx_freq]]
    return views, y_int.astype(np.int64), ["Time-Acc", "Time-Gyro", "Freq-IMU"]


def _load_uci_mfeat(data_dir: Path) -> Tuple[List[np.ndarray], np.ndarray, List[str]]:
    urls = list(DATASET_SPECS["UCI-mfeat"]["urls"])
    zip_path = data_dir / "uci_mfeat.zip"
    try:
        _download_file(urls[0], zip_path)
        view_files = ["mfeat-fou", "mfeat-fac", "mfeat-kar", "mfeat-pix", "mfeat-zer", "mfeat-mor"]
        views: List[np.ndarray] = []
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            for vf in view_files:
                mem = next(n for n in names if n.endswith("/" + vf) or n == vf)
                arr = np.loadtxt(io.BytesIO(zf.read(mem)), dtype=np.float32)
                views.append(arr)
        y = np.repeat(np.arange(10, dtype=np.int64), 200)
        assert all(v.shape[0] == 2000 for v in views)
        return views, y, ["fou", "fac", "kar", "pix", "zer", "mor"]
    except Exception:
        mat_path = _download_file(urls[1], data_dir / "Handwritten.mat")
        mat = _safe_loadmat(mat_path)
        y = _extract_labels(mat)
        views = _extract_mat_views(mat, len(y))
        vnames = [f"View{i + 1}" for i in range(len(views))]
        return views, y, vnames


def load_multiview_dataset(
    name: str, data_dir: Path, max_features: int = 2000
) -> Tuple[List[np.ndarray], np.ndarray, Dict[str, object]]:
    """Download, verify, clean, and return (views, labels_int, metadata) for one benchmark."""
    if name not in DATASET_SPECS:
        raise KeyError(f"Unknown dataset {name!r}; expected one of {DATASETS}")
    spec = DATASET_SPECS[name]
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)

    if name == "UCI-HAR":
        raw_views, y, view_names = _load_uci_har(data_dir)
    elif name == "UCI-mfeat":
        raw_views, y, view_names = _load_uci_mfeat(data_dir)
    else:
        url = str(spec["urls"][0])
        mat_path = _download_file(url, data_dir / str(spec["filename"]))
        mat = _safe_loadmat(mat_path)
        y = _extract_labels(mat)
        raw_views = _extract_mat_views(mat, len(y))
        cfg_names = list(spec["view_names"])
        view_names = cfg_names if len(cfg_names) == len(raw_views) else [f"View{i + 1}" for i in range(len(raw_views))]

    views, raw_dims, final_dims = clean_and_cap_views(raw_views, max_features=max_features)
    n_samples = len(y)
    n_classes = int(len(np.unique(y)))
    assert len(views) >= 3, f"{name} has fewer than 3 views: {len(views)}"
    assert all(v.shape[0] == n_samples and np.all(np.isfinite(v)) for v in views)
    assert np.array_equal(np.unique(y), np.arange(n_classes)), f"{name} labels not 0..c-1"

    meta: Dict[str, object] = {
        "dataset": name,
        "domain": str(spec["domain"]),
        "n_samples": int(n_samples),
        "n_classes": int(n_classes),
        "n_views": int(len(views)),
        "view_names": "|".join(view_names),
        "view_dims": ",".join(str(d) for d in final_dims),
        "raw_view_dims": ",".join(str(d) for d in raw_dims),
        "min_dim": int(min(final_dims)),
        "max_dim": int(max(final_dims)),
        "dim_ratio": round(float(max(final_dims)) / max(1.0, float(min(final_dims))), 2),
    }
    return views, y, meta


def load_all_multiview_datasets(
    data_dir: Path, max_features: int = 2000
) -> Dict[str, Tuple[List[np.ndarray], np.ndarray, Dict[str, object]]]:
    """Load and validate all 8 independent multi-view benchmarks."""
    return {name: load_multiview_dataset(name, data_dir, max_features=max_features) for name in DATASETS}


if __name__ == "__main__":
    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    loaded = load_all_multiview_datasets(root / "multiview_benchmark_data", max_features=2000)
    df = pd.DataFrame([v[2] for v in loaded.values()])
    print(df.to_string(index=False))
    print(f"Total samples across 8 datasets: {df['n_samples'].sum():,}")
