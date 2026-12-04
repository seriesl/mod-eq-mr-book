"""Post-processing tools for the 1D experiments (linear advection and Burgers).

- read the solutions saved by ``linear_advection`` / ``burgers_os`` (samurai h5 files, possibly gzipped),
- reconstruct an adaptive solution at the finest level with the multiresolution
  prediction operator (Eq. (10) of the paper, s = 1),
- project a fine uniform solution (quasi-exact reference) onto coarser levels,
- compute L1 errors (normalised as in the paper) and compression rates.
"""
from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Leaves:
    level: np.ndarray   # level of each leaf
    x: np.ndarray       # centre of each leaf
    u: np.ndarray       # value of each leaf
    max_level: int
    left: float
    right: float
    time: float         # time of the solution (HDF5 attribute "time" written by the programs)

    @property
    def min_level(self) -> int:
        return int(self.level.min())

    @property
    def n_leaves(self) -> int:
        return self.u.size

    @property
    def compression(self) -> float:
        return 1.0 - self.n_leaves / 2.0**self.max_level


def read_leaves(path: str | Path, max_level: int | None = None) -> Leaves:
    """Read a solution saved with samurai::save (fields 'u' and 'level'), as read_frame of the
    original notebooks, and the time t (HDF5 attribute "time"). The maximum level of the mesh is
    taken from the file name ('..._level_<min>_<max>_...' or 'L<max>...') unless it is given."""
    import h5py

    path = Path(path)
    data = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    with h5py.File(io.BytesIO(data), "r") as f:
        mesh = f["mesh"]
        points = mesh["points"][:, 0]
        conn = mesh["connectivity"][:]
        u = mesh["fields"]["u"][:]
        level = mesh["fields"]["level"][:].astype(int)
        time = float(f.attrs["time"]) if "time" in f.attrs else float("nan")
    x = 0.5 * (points[conn[:, 0]] + points[conn[:, 1]])
    if max_level is None:
        m = re.search(r"level_(\d+)_(\d+)", path.name) or re.match(r"L(\d+)", path.name)
        max_level = int(m.groups()[-1])
    order = np.lexsort((x, level))
    return Leaves(level[order], x[order], u[order], max_level, float(points.min()), float(points.max()), time)


def _cell_index(x, left, right, level):
    dx = (right - left) / 2**level
    return np.rint((x - left) / dx - 0.5).astype(int) % 2**level


def reconstruct(leaves: Leaves, s: int = 1) -> np.ndarray:
    """Reconstruct the solution at the finest level (periodic domain).

    1. bottom-up: projection (average of the two children) to get the values of
       every cell of the tree above the leaves,
    2. top-down: prediction (Eq. (10)) for every cell below a leaf
       (i.e. inverse multiresolution transform with zero details).
    """
    omegas = {0: [], 1: [-1.0 / 8.0], 2: [-11.0 / 64.0, 3.0 / 128.0]}[s]
    lmin, lmax = leaves.min_level, leaves.max_level
    vals = {l: np.full(2**l, np.nan) for l in range(lmin, lmax + 1)}
    for l in range(lmin, lmax + 1):
        m = leaves.level == l
        k = _cell_index(leaves.x[m], leaves.left, leaves.right, l)
        vals[l][k] = leaves.u[m]

    for l in range(lmax - 1, lmin - 1, -1):
        child = vals[l + 1]
        proj = 0.5 * (child[0::2] + child[1::2])
        unknown = np.isnan(vals[l])
        vals[l][unknown] = proj[unknown]
    if np.isnan(vals[lmin]).any():
        raise RuntimeError("Invalid tree: the coarsest level is not fully covered")

    for l in range(lmin, lmax):
        w = vals[l]
        q = np.zeros_like(w)
        for g, om in enumerate(omegas, start=1):
            q += om * (np.roll(w, -g) - np.roll(w, g))
        pred = np.empty(2 ** (l + 1))
        pred[0::2] = w + q
        pred[1::2] = w - q
        unknown = np.isnan(vals[l + 1])
        vals[l + 1][unknown] = pred[unknown]
    return vals[lmax]


def leaves_levels_at_finest(leaves: Leaves) -> np.ndarray:
    """Level of the leaf covering each cell of the finest level."""
    lmax = leaves.max_level
    out = np.empty(2**lmax, dtype=int)
    for l, x in zip(leaves.level, leaves.x):
        k = _cell_index(np.array([x]), leaves.left, leaves.right, l)[0]
        r = 2 ** (lmax - l)
        out[k * r:(k + 1) * r] = l
    return out


def coarsen(u: np.ndarray) -> np.ndarray:
    """Transfer a periodic uniform solution (point values at the cell centres) from level l+1 to
    level l: 4th-order interpolation at the coarse cell centre (-1/16, 9/16, 9/16, -1/16), as in
    the original notebooks.
    """
    um1 = np.roll(u, 1)[0::2]   # u_{2i-1}
    u0 = u[0::2]                # u_{2i}
    u1 = u[1::2]                # u_{2i+1}
    u2 = np.roll(u, -1)[1::2]   # u_{2i+2}
    return -um1 / 16 + 9 * u0 / 16 + 9 * u1 / 16 - u2 / 16


def coarsen_to(u: np.ndarray, level: int) -> np.ndarray:
    while u.size > 2**level:
        u = coarsen(u)
    return u


def cell_centers(left: float, right: float, level: int) -> np.ndarray:
    dx = (right - left) / 2**level
    return left + dx * (np.arange(2**level) + 0.5)


def l1_error(a: np.ndarray, b: np.ndarray) -> float:
    """L1 error normalised as in the paper: sum_k 2^{-l} |a_k - b_k|."""
    return float(np.abs(a - b).sum() / a.size)


def build_reference(case_dir: str | Path, levels=range(7, 13), frame_level: int = 12):
    """Project the quasi-exact solution stored in <case_dir>/reference_raw (h5 files L<ref>.h5.gz and
    L<ref>_ite_<k>.h5.gz) onto the levels ``levels`` (final time) and onto ``frame_level`` (every frame),
    write <case_dir>/reference.npz, then remove reference_raw."""
    import shutil

    case_dir = Path(case_dir)
    raw = case_dir / "reference_raw"
    final_file = next(f for f in raw.glob("L*.h5.gz") if "_ite_" not in f.name)
    ref_level = int(re.findall(r"L(\d+)", final_file.name)[0])
    u = reconstruct(read_leaves(final_file))
    out = {f"final_L{l}": coarsen_to(u, l) for l in levels}
    frames = sorted(raw.glob(f"L{ref_level}_ite_*.h5.gz"), key=lambda f: int(re.findall(r"ite_(\d+)", f.name)[0]))
    for k, f in enumerate(frames):
        out[f"frame{k}_L{frame_level}"] = coarsen_to(reconstruct(read_leaves(f)), frame_level)
    out["times"] = np.array([read_leaves(f).time for f in frames])
    out["ref_level"] = np.array(ref_level)
    np.savez_compressed(case_dir / "reference.npz", **out)
    shutil.rmtree(raw)


if __name__ == "__main__":
    # python mrpost.py reference <case_dir>   (called by the run_*.sh scripts)
    import sys

    if len(sys.argv) == 3 and sys.argv[1] == "reference":
        build_reference(sys.argv[2])
        print("written", Path(sys.argv[2]) / "reference.npz")
    else:
        sys.exit("usage: python mrpost.py reference <case_dir>")
