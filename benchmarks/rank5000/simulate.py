"""Generate 100 independent 10,000-scan chromatograms one injection at a time.

The local EI library supplies distinct reference spectra. Only the CDFs and
independent PSF standard are supplied to the fitter. No library search is used.
"""

import csv
import hashlib
import json
import mmap
import os
from pathlib import Path
import shutil
import sqlite3
import argparse

import numpy as np
from scipy import sparse
from scipy.io import netcdf_file
from scipy.special import log_ndtr
from scipy.optimize import minimize_scalar, brentq

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("directory", type=Path, help="prepared benchmark directory")
parser.add_argument("library", type=Path, help="local spectralLibrary SQLite import")
parser.add_argument("template", type=Path, help="sample_001.cdf from the 16-sample benchmark")
args = parser.parse_args()
target = args.directory.resolve()
library_file = args.library
template_file = args.template
PREVALENCE = 10
key = target / "scoring"
key.mkdir(parents=True, exist_ok=True)
inputs = target / "input"
inputs.mkdir(exist_ok=True)
N, M, K, NS = 10000, 550, 5000, 100
rng = np.random.default_rng(28112026)


def make_library():
    con = sqlite3.connect(library_file.resolve().as_uri() + "?mode=ro", uri=True)
    high = con.execute("select max(id) from spectra").fetchone()[0]
    indices = rng.permutation(np.arange(1, high + 1))
    compounds, signatures, result, ids = set(), set(), [], []
    for group in range(0, len(indices), 800):
        batch = indices[group : group + 800].tolist()
        query = (
            "select id, inchikey, cas, mass, intensity from spectra where id in ("
            + ",".join("?" for _ in batch)
            + ")"
        )
        records = {r[0]: r[1:] for r in con.execute(query, batch)}
        for idx in batch:
            if idx not in records:
                continue
            inchikey, cas, mb, ib = records[idx]
            identity = inchikey or cas
            if not identity or identity in compounds:
                continue
            mz = np.rint(np.frombuffer(mb, "<f8")).astype(int) - 30
            abundance = np.frombuffer(ib, "<f8")
            mask = (mz >= 0) & (mz < M) & (abundance > 0)
            if not mask.any():
                continue
            p = np.bincount(mz[mask], weights=abundance[mask], minlength=M)
            p /= p.sum()
            signature = hashlib.sha256(np.round(p, 12).tobytes()).digest()
            if signature in signatures:
                continue
            compounds.add(identity)
            signatures.add(signature)
            result.append(p)
            ids.append(idx)
            if len(ids) == K:
                con.close()
                return np.stack(result), np.asarray(ids)
    raise ValueError("Not enough distinct records")


if not (key / "generating.npz").exists():
    spectra, source_id = make_library()
    present = np.zeros((NS, K), bool)
    presence_rng = np.random.default_rng(28112027)
    for j in range(K):
        present[presence_rng.permutation(NS)[:PREVALENCE], j] = True
    with (target / "background.csv").open() as f:
        template = next(csv.DictReader(f))
    area, phi = float(template["area"]), float(template["dispersion"])
    area_rng = np.random.default_rng(28112028)
    areas = area * np.exp(area_rng.normal(0, 0.5, K) + area_rng.normal(0, 0.65, (NS, K))) * present
    centers = np.linspace(30, N - 35, K)
    centers[9] = centers[8] + 5
    acid = np.zeros(K, bool)
    acid[np.round(np.linspace(0.25 * K, 0.8 * K, 50)).astype(int) - 1] = True
    assert np.all(present.sum(axis=0) == PREVALENCE) and acid.sum() == 50
    np.savez(
        key / "generating.npz",
        P=spectra,
        source_id=source_id,
        present=present,
        areas=areas,
        centers=centers,
        acid=acid,
        area=area,
        phi=phi,
    )
z = np.load(key / "generating.npz")
assert np.all(z["present"].sum(axis=0) == PREVALENCE) and z["present"].sum() == K * PREVALENCE
P = sparse.csr_matrix(z["P"])
centers, acid, areas = z["centers"], z["acid"], z["areas"]
phi, area = z["phi"].item(), z["area"].item()
bg = np.fromfile(target / "background.bin", "<f8").reshape(-1, M)


# The 1%-height leading-edge correction of a unit-sigma EMG depends only on
# tau/sigma. Tabulate it densely and check the interpolation error on held-out
# midpoints. Every elution profile is integrated on eight points per scan.
def emg(t, sig, tau):
    return np.exp(-np.log(tau) - t / tau + 0.5 * (sig / tau) ** 2 + log_ndtr(t / sig - sig / tau))


def onset(r):
    mode = minimize_scalar(lambda x: -emg(x, 1, r), bounds=(-3, 3 + r), method="bounded").x
    return brentq(lambda x: emg(x, 1, r) - 0.01 * emg(mode, 1, r), -12, mode)


ratios = np.linspace(0.2, 3.5, 1201)
knots = np.array([onset(r) for r in ratios])
test = (ratios[:-1] + ratios[1:])[::42] / 2
assert max(abs(np.interp(test, ratios, knots) - [onset(r) for r in test])) < 1e-5
base_s = 1.8 * (1 + 0.5 * centers / N)
base_t = 0.8 * (1 + centers / N)
leading = centers + base_s * np.interp(base_t / base_s, ratios, knots)
with netcdf_file(template_file, "r", mmap=True) as src:
    base = src._mm_buf.__array_interface__["data"][0]
    layout = {
        name: (
            v.data.shape,
            v.data.dtype,
            v.data.strides,
            v.data.__array_interface__["data"][0] - base,
        )
        for name, v in src.variables.items()
    }
    header_size = min(info[3] for info in layout.values())
    template_stamp = src.experiment_date_time_stamp
    assert src.sample_comments == b"sample_001" and layout["intensity_values"][0] == (N * M,)
from datetime import datetime, timedelta


def emit(number, signal, time):
    final = inputs / f"sample_{number + 1:03d}.cdf"
    tmp = final.with_suffix(".partial")
    # The original ANDI template interleaves 5.5 million pairs of mass and
    # intensity values. A typed strided view writes them in a single pass.
    shutil.copyfile(template_file, tmp)
    stamp = (
        (datetime(2026, 11, 1, 8) + timedelta(hours=number)).strftime("%Y%m%d%H%M%S+0000").encode()
    )
    update = {
        "intensity_values": signal.ravel(),
        "scan_acquisition_time": time * 0.3,
        "scan_duration": np.r_[np.diff(time), np.diff(time)[-1]] * 0.3,
        "total_intensity": signal.sum(axis=1),
    }
    with tmp.open("r+b") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_WRITE) as buf:
        header = buf[:header_size]
        assert len(stamp) == len(template_stamp) and header.count(template_stamp) == 1
        buf[:header_size] = header.replace(template_stamp, stamp).replace(
            b"sample_001", final.stem.encode()
        )
        for name, values in update.items():
            shape, dtype, strides, offset = layout[name]
            np.ndarray(shape, dtype, buf, offset, strides)[:] = values
    os.replace(tmp, final)


first_written = True
for si in range(NS):
    filename = inputs / f"sample_{si + 1:03d}.cdf"
    if filename.exists() and (key / f"{si:03d}.npz").exists():
        continue
    rg = np.random.default_rng(190221 + si)
    e = rg.uniform(0.98, 1.02, N)
    e *= N / e.sum()
    edges = np.r_[0, np.cumsum(e)]
    u = (edges[1:] + edges[:-1]) / 2
    # Preserve the original full benchmark's modest total batch drift.
    warped = edges + 0.5 * 15 * si / (NS - 1) * (1 + 0.3 * np.sin(2 * np.pi * edges / N))
    time = (warped[1:] + warped[:-1]) / 2
    ids = np.flatnonzero(areas[si] > 0)
    large = np.log1p(areas[si, ids] / area)
    sig = base_s[ids] * (1 + 0.45 * large)
    tau = base_t[ids] * (1 + 1.5 * large)
    assert (tau / sig).min() >= ratios[0] and (tau / sig).max() <= ratios[-1]
    center = leading[ids] - sig * np.interp(tau / sig, ratios, knots)
    # Keep tails through at least 35 e-foldings. Use sparse profile assembly.
    lows = np.maximum(
        0, np.searchsorted(edges, np.where(acid[ids], centers[ids] - 22, center - 13 * sig)) - 1
    )
    widths = 22 * (1 + 0.45 * large)
    tails = 0.8 * (1 + 1.5 * large)
    highs = np.minimum(
        N,
        np.searchsorted(
            edges,
            np.where(
                acid[ids], centers[ids] - 22 + widths + 8 * tails, center + 13 * sig + 35 * tau
            ),
        )
        + 1,
    )
    ptr = np.r_[0, np.cumsum(highs - lows)]
    r = np.arange(ptr[-1]) - np.repeat(ptr[:-1] - lows, highs - lows)
    j = np.repeat(np.arange(len(ids)), highs - lows)
    values = np.zeros(len(r))
    is_acid = acid[ids[j]]
    for q in (np.arange(8) + 0.5) / 8:
        t = edges[r] + q * e[r]
        h = emg(t - center[j], sig[j], tau[j])
        ii = is_acid
        elapsed = t[ii] - (centers[ids[j[ii]]] - 22)
        h[ii] = np.where(
            (elapsed >= 0) & (elapsed <= widths[j[ii]] + 8 * tails[j[ii]]),
            np.clip(elapsed / widths[j[ii]], 0, 1)
            * np.exp(-np.maximum(elapsed - widths[j[ii]], 0) / tails[j[ii]]),
            0,
        )
        values += h * e[r] / 8
    norm = np.bincount(j, weights=values, minlength=len(ids))
    assert np.all(norm > 0)
    values *= areas[si, ids[j]] / norm[j]
    H = sparse.csc_matrix((values, r, ptr), shape=(N, len(ids)))
    apex = np.array([r[ptr[i] + np.argmax(values[ptr[i] : ptr[i + 1]])] for i in range(len(ids))])
    mu = (H @ P[ids]).toarray()
    for c in range(M):
        mu[:, c] += e * np.interp(u, np.linspace(0, N, len(bg)), bg[:, c])
    Y = phi * rg.poisson(mu / phi)
    np.savez(
        key / f"{si:03d}.npz", id=ids, apex=apex, time=time * 0.3 / 60, reference_time=u * 0.3 / 60
    )
    emit(si, Y, time)
    if first_written or si == NS - 1:
        with netcdf_file(filename, "r", mmap=True) as reread:
            assert np.array_equal(reread.variables["intensity_values"].data.reshape(N, M), Y)
            assert np.array_equal(reread.variables["scan_acquisition_time"].data, time * 0.3)
            assert np.array_equal(reread.variables["total_intensity"].data, Y.sum(axis=1))
            assert np.all(reread.variables["mass_values"].data.reshape(N, M) == np.arange(30, 580))
            assert reread.sample_comments == filename.stem.encode()
        first_written = False
    print(f"{si + 1}/{NS}: {len(ids)} present", flush=True)
assert len(list(inputs.glob("*.cdf"))) == NS
counts = z["present"].sum(axis=1)
with (target / "design.json").open("w") as f:
    json.dump(
        dict(
            samples=NS,
            scans=N,
            ions=M,
            compounds=K,
            appearances_per_compound=PREVALENCE,
            total_occurrences=int(counts.sum()),
            min_per_sample=int(counts.min()),
            max_per_sample=int(counts.max()),
            acid_compounds=int(acid.sum()),
            acid_occurrences=int(z["present"][:, acid].sum()),
            shared_spectra_sha256=hashlib.sha256(z["P"].tobytes()).hexdigest(),
        ),
        f,
        indent=2,
    )
