#!/usr/bin/env python3
"""Check and upgrade plasma-state files (FORMAT.md). Needs numpy and h5py.

    plasma_state_tool.py check   FILE
    plasma_state_tool.py upgrade OLD NEW --sampling cellAverage|point --charge-state-model perCell|perSpecies
                                 [--element NAME=SYMBOL ...] [--polarization-direction Z X Y]

check:   exit status 0 = valid version 1 file, 1 = errors. Data are read in slabs along the first axis.
upgrade: copies a plasma-state file as VLPL 1.3 reads it and adds the attributes of version 1; data unchanged.
"""
import argparse
import re
import shutil
import sys

import h5py
import numpy as np

KNOWN = {"obliqueIncidence"}        # features (sections 5, 6) this tool understands
RESERVED = {"e", "electrons", "hot_e", "T", "velocity"}
AXES = (["z", "r"], ["z", "x"], ["z", "x", "y"], ["z"])
K_PER_EV = 11604.518      # unitSI of a temperature stored in eV
DIM = {"density": (-3, 0, 0, 0, 0, 0, 0), "charge": (0,) * 7, "T": (0, 0, 0, 0, 1, 0, 0), "velocity": (1, 0, -1, 0, 0, 0, 0),
       "heat": (0, 1, -3, 0, 0, 0, 0)}


def text(v):
    v = v[()] if isinstance(v, np.ndarray) and v.shape == () else v
    return v.decode() if isinstance(v, bytes) else str(v)


def names(v):
    return [s.strip() for s in text(v).split(",") if s.strip()]


class Report:
    def __init__(self):
        self.errors, self.warnings = [], []

    def need(self, ok, msg):
        if not ok:
            self.errors.append(msg)
        return bool(ok)

    def want(self, ok, msg):
        if not ok:
            self.warnings.append(msg)


def axis_data(f, path, n, R, what):
    """The 1D data set at path with n increasing values, or None."""
    d = f.get(path)
    if not R.need(isinstance(d, h5py.Dataset), f"{what}: data set {path} missing"):
        return None
    c = d[()].astype(float)
    ok = c.shape == (n,) and np.all(np.isfinite(c)) and np.all(np.diff(c) > 0)
    return c if R.need(ok, f"{what}: must be {n} increasing values") else None


def grid_of(f, rec, comp, R, name, sampling):
    """(labels, points in m, cell faces in m) of a record, or None."""
    for a in ("axisLabels", "gridSpacing", "gridGlobalOffset", "gridUnitSI", "geometry"):
        if not R.need(a in rec.attrs, f"{name}: attribute {a} missing"):
            return None
    lab = [text(x) for x in rec.attrs["axisLabels"]]
    order = text(rec.attrs.get("dataOrder", "C"))
    if not R.need(order == "C", f"{name}: dataOrder {order}; this tool reads C"):
        return None
    if not R.need(lab in AXES, f"{name}: axisLabels {lab}, allowed (z, r), (z, x), (z, x, y), (z)"):
        return None
    if not R.need(len(comp.shape) == len(lab), f"{name}: {len(comp.shape)} dimensions, {len(lab)} axis labels"):
        return None
    want = "cylindrical" if "r" in lab else "cartesian"
    R.need(text(rec.attrs["geometry"]) == want, f"{name}: geometry {text(rec.attrs['geometry'])!r}, must be {want!r}")
    h, off = (np.atleast_1d(rec.attrs[a]).astype(float) for a in ("gridSpacing", "gridGlobalOffset"))
    pos = np.atleast_1d(comp.attrs.get("position", np.zeros(len(lab)))).astype(float)
    gc, gf = ([text(x) for x in rec.attrs[a]] if a in rec.attrs else [""] * len(lab) for a in ("gridCoordinates", "gridFaces"))
    if not R.need(len(h) == len(off) == len(pos) == len(gc) == len(gf) == len(lab), f"{name}: grid attributes need one entry per axis"):
        return None
    x, faces = [], []
    u = float(rec.attrs["gridUnitSI"])
    for k, n in enumerate(comp.shape):
        if not R.need(n >= 2 and h[k] > 0, f"{name}: fewer than 2 points or gridSpacing <= 0 along {lab[k]}"):
            return None
        c = axis_data(f, gc[k], n, R, f"{name}: gridCoordinates along {lab[k]}") if gc[k] else (np.arange(n) + pos[k]) * h[k]
        if c is None:
            return None
        if gf[k]:
            e = axis_data(f, gf[k], n + 1, R, f"{name}: gridFaces along {lab[k]}")
            if e is None or not R.need(np.all(e[:-1] <= c) and np.all(c <= e[1:]), f"{name}: a point along {lab[k]} lies outside its cell"):
                return None
        else:
            if not R.need(not (gc[k] and sampling == "cellAverage"), f"{name}: cell averages on a non-uniform grid need gridFaces along {lab[k]}"):
                return None
            e = np.concatenate([[1.5 * c[0] - 0.5 * c[1]], 0.5 * (c[1:] + c[:-1]), [1.5 * c[-1] - 0.5 * c[-2]]])
        c, e = (off[k] + c) * u, (off[k] + e) * u
        if lab[k] == "r":
            R.need(sampling != "cellAverage" or abs(e[0]) < 1e-6 * (e[1] - e[0]), f"{name}: the first cell must start at the axis r = 0")
            R.need(c[0] >= 0, f"{name}: r < 0")
        x.append(c)
        faces.append(e)
    return lab, x, faces


def widths(lab, faces):
    """Cell sizes per axis (r: ring area)."""
    return [np.pi * np.diff(np.maximum(e, 0.0) ** 2) if l == "r" else np.diff(e) for l, e in zip(lab, faces)]


def check(path):
    R = Report()
    with h5py.File(path, "r") as f:
        ver = text(f.attrs.get("plasmaStateVersion", ""))
        R.need(re.fullmatch(r"1\.\d+", ver), f"plasmaStateVersion {ver!r}, this tool reads 1.x")
        req = names(f.attrs.get("plasmaStateRequires", ""))
        if R.need("plasmaStateRequires" in f.attrs, "plasmaStateRequires missing (empty string if nothing is required)"):
            bad = [n for n in req if n not in KNOWN]
            R.need(not bad, f"the file requires features unknown here: {', '.join(bad)}")
        R.need(text(f.attrs.get("openPMD", "")).startswith("1."), "attribute openPMD (1.x) missing")
        its = list(f["data"]) if "data" in f else []
        if not R.need(len(its) == 1, f"{len(its)} iterations, must be 1"):
            return R, {}
        it = f["data"][its[0]]
        A = it.attrs
        for a in ("time", "dt", "timeUnitSI", "species"):
            R.need(a in A, f"iteration attribute {a} missing")
        for a, ok in (("sampling", ("cellAverage", "point")), ("chargeStateModel", ("perSpecies", "perCell"))):
            R.need(text(A.get(a, "")) in ok, f"iteration attribute {a} = {text(A.get(a, ''))!r}, must be {' or '.join(ok)}")
        for a in ("laserWavelength", "timeToPeak"):
            R.want(a in A, f"iteration attribute {a} missing")
        if not R.need("meshes" in it, "no group meshes"):
            return R, {}
        m, sp = it["meshes"], names(A.get("species", ""))
        R.need(sp and len(set(sp)) == len(sp), "species: empty or repeated names")
        first, rec = None, {}

        def use(name, kind, parent=None):
            nonlocal first
            c = (parent if parent is not None else m).get(name)
            label = f"{parent.name.split('/')[-1]}/{name}" if parent is not None else name
            if not R.need(isinstance(c, h5py.Dataset), f"record {label} missing"):
                return
            holder = parent if parent is not None else c
            R.need("unitSI" in c.attrs, f"{label}: unitSI missing")
            ud = tuple(np.atleast_1d(holder.attrs.get("unitDimension", [])).astype(float).tolist())
            R.need(ud == tuple(map(float, DIM[kind])), f"{label}: unitDimension {ud}, must be {DIM[kind]}")
            g = grid_of(f, holder, c, R, label, text(A.get("sampling", "")))
            if g is None:
                return
            if first is None:
                first = g
            same = g[0] == first[0] and all(len(a) == len(b) and np.allclose(a, b, rtol=0, atol=1e-6 * (b[1] - b[0]))
                                            for a, b in zip(g[1] + g[2], first[1] + first[2]))
            if kind == "T":
                u = float(c.attrs.get("unitSI", 0))
                R.need(abs(u / K_PER_EV - 1) < 1e-5, f"{label}: unitSI {u:g}, must be {K_PER_EV} (temperatures are stored in eV)")
            if R.need(same, f"{label}: not on the grid of the other records"):
                rec[label] = (c, float(c.attrs.get("unitSI", 1.0)))

        for s in sp:
            R.need(re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", s) and s not in RESERVED, f"species name {s!r} not allowed")
            for a in ("element", "atomicMass", "nuclearCharge"):
                R.need(f"{s}_{a}" in A, f"iteration attribute {s}_{a} missing")
            use(f"{s}_density", "density")
            use(f"{s}_charge_state", "charge")
            if isinstance(m.get(f"{s}_density"), h5py.Dataset):
                at = m[f"{s}_density"].attrs
                R.need(text(at.get("element", "")) == text(A.get(f"{s}_element", "?")), f"{s}_density: attribute element missing or different")
                R.need("speciesType" in at, f"{s}_density: speciesType missing")
        use("T_e", "T")
        use("T_i", "T")
        if "e_density" in m:
            use("e_density", "density")
        else:
            R.want(False, "e_density missing: neutrality cannot be checked")
        if isinstance(m.get("velocity"), h5py.Group):
            if first:
                R.need(sorted(m["velocity"]) == sorted(first[0]), f"velocity components {sorted(m['velocity'])}, axes {first[0]}")
            for c in m["velocity"]:
                use(c, "velocity", m["velocity"])
        else:
            R.want(False, "velocity missing: plasma at rest")
        if isinstance(m.get("e_heat_flux"), h5py.Group):
            for c in m["e_heat_flux"]:
                use(c, "heat", m["e_heat_flux"])
            if first:
                R.need(sorted(m["e_heat_flux"]) == sorted(first[0]), f"e_heat_flux components {sorted(m['e_heat_flux'])}, axes {first[0]}")
        if "e_heat_flux_ratio" in m:
            use("e_heat_flux_ratio", "charge")
        laser(it, R, first[0] if first else None, req)
        return R, (data(rec, sp, A, first, R) if first else {})


def laser(it, R, lab, req):
    if "laserHistory" not in it:
        return R.want(False, "laserHistory missing: the PIC code needs its own laser")
    g = it["laserHistory"]
    for a in ("peakIntensity", "wavelength", "timeToPeak", "focus", "direction", "beamType", "polarization"):
        R.need(a in g.attrs, f"laserHistory: attribute {a} missing")
    if text(g.attrs.get("beamType", "")) == "gaussian":
        R.need("waist" in g.attrs, "laserHistory: waist missing (Gaussian beam)")
    pol = text(g.attrs.get("polarization", "linear"))
    R.need(pol in ("linear", "circular"), "laserHistory: polarization must be linear or circular")
    R.want("coverage" in g.attrs, "laserHistory: coverage missing")

    def vector(a, unit):
        v = np.atleast_1d(g.attrs[a]).astype(float)
        ok = R.need(v.shape == (3,) and np.all(np.isfinite(v)), f"laserHistory: {a} must have the three components (z, x, y)")
        if ok and unit:
            ok = R.need(abs(np.linalg.norm(v) - 1) < 1e-6, f"laserHistory: {a} must be a unit vector")
        return v if ok else None

    if "focus" in g.attrs:
        vector("focus", False)
    k = vector("direction", True) if "direction" in g.attrs else None
    if k is not None:
        oblique = np.hypot(k[1], k[2]) > 1e-6
        R.need(k[0] > 0, "laserHistory: direction must point towards +z")
        R.need(not oblique or "obliqueIncidence" in req, "laserHistory: oblique beam, plasmaStateRequires must contain obliqueIncidence")
        if oblique and lab:
            R.need("r" not in lab and len(lab) > 1, f"laserHistory: oblique beam on the axes {lab}")
            R.need(lab != ["z", "x"] or abs(k[2]) < 1e-6, "laserHistory: direction outside the plane (z, x) of the file")
    if pol == "linear" and R.need("polarizationDirection" in g.attrs, "laserHistory: polarizationDirection missing (linear polarization)"):
        e = vector("polarizationDirection", True)
        if e is not None and k is not None:
            R.need(abs(e @ k) < 1e-6, "laserHistory: polarizationDirection must be perpendicular to direction")
    if not R.need("time" in g and "intensity" in g, "laserHistory: datasets time and intensity"):
        return
    t, I = (g[q][()].astype(float) * float(g[q].attrs.get("unitSI", 1.0)) for q in ("time", "intensity"))
    if R.need(t.ndim == 1 and t.shape == I.shape and len(t) >= 2 and np.all(np.diff(t) > 0), "laserHistory: time not increasing or wrong length"):
        R.need(t[0] >= 0 and np.all(np.isfinite(I)) and np.all(I >= 0), "laserHistory: time before the cut, or invalid intensity")
        if "peakIntensity" in g.attrs:
            q = I.max() / float(g.attrs["peakIntensity"])
            part = text(g.attrs.get("coverage", "")).startswith("incomplete")
            R.need(q < 1.01 and (part or q > 0.99), "laserHistory: peakIntensity differs from the data by more than 1 %")


def data(rec, sp, A, g, R):
    lab, x, faces = g
    w = widths(lab, faces)
    n0 = len(x[0])
    cross = np.array(1.0)
    for a in w[1:]:
        cross = np.multiply.outer(cross, a)
    N = dict.fromkeys(sp, 0.0)
    ne = nz = 0.0
    bad = {}
    step = max(1, int(4e6 // max(1, np.prod([len(a) for a in x[1:]], dtype=float))))
    for i in range(0, n0, step):
        s = slice(i, i + step)
        v = {k: c[s].astype(float) * u for k, (c, u) in rec.items()}
        vol = np.multiply.outer(w[0][s], cross)
        for k, a in v.items():
            if not np.all(np.isfinite(a)):
                bad[k] = "values that are not finite"
            elif "/" not in k and a.min() < 0:
                bad[k] = "negative values"
            elif k.startswith("velocity/") and np.abs(a).max() >= 299792458.0:
                bad[k] = "values above the speed of light"
        for q in sp:
            n, z = v.get(f"{q}_density"), v.get(f"{q}_charge_state")
            if n is None or z is None:
                continue
            if f"{q}_nuclearCharge" in A and z.max() > float(A[f"{q}_nuclearCharge"]) * (1 + 1e-6):
                bad[f"{q}_charge_state"] = "values above the nuclear charge"
            N[q] += float((n * vol).sum())
            nz += float((n * z * vol).sum())
        if "e_density" in v:
            ne += float((v["e_density"] * vol).sum())
    for k, msg in bad.items():
        R.need(False, f"{k}: {msg}")
    out = {"axes": lab, "points": [len(a) for a in x], "ions": N, "electrons": nz}
    if "e_density" in rec and ne > 0:
        out["sum Z n_i / n_e - 1"] = nz / ne - 1
        R.need(abs(nz / ne - 1) < 0.01, f"sum Z n_i differs from e_density by {100 * (nz / ne - 1):.2f} % (limit 1 %)")
    return out


def upgrade(a):
    el = dict(e.split("=", 1) for e in a.element)
    if a.old == a.new:
        sys.exit("OLD and NEW must differ")
    shutil.copyfile(a.old, a.new)
    with h5py.File(a.new, "r+") as f:
        f.attrs["plasmaStateVersion"] = np.bytes_("1.0")
        f.attrs["plasmaStateRequires"] = f.attrs.get("plasmaStateRequires", "")
        it = f["data"][next(iter(f["data"]))]
        for k, v in (("sampling", a.sampling), ("chargeStateModel", a.charge_state_model)):
            it.attrs[k] = np.bytes_(v)
        m = it["meshes"]
        for s in names(it.attrs["species"]):
            e = el.get(s) or text(it.attrs.get(f"{s}_element", ""))
            if not e:
                sys.exit(f"{s}: no element in the file, give --element {s}=SYMBOL")
            it.attrs[f"{s}_element"] = m[f"{s}_density"].attrs["element"] = np.bytes_(e)
            old = f"{s}_massNumber"
            if old in it.attrs:
                it.attrs[f"{s}_atomicMass"] = it.attrs[old]
                del it.attrs[old]
            mass = float(it.attrs[f"{s}_atomicMass"])
            iso = f"#{round(mass)}{e}" if (e == "H" and mass > 1.5) or (e == "He" and mass < 3.5) else e
            m[f"{s}_density"].attrs["speciesType"] = np.bytes_(iso)
        for o in m.values():
            if "r" in [text(q) for q in o.attrs["axisLabels"]]:
                o.attrs["geometry"] = np.bytes_("cylindrical")
        if "laserHistory" in it:
            g = it["laserHistory"].attrs
            if "beamType" not in g and "waist" in g:
                g["beamType"] = np.bytes_("gaussian")      # a waist is written for Gaussian beams only
            if np.size(g.get("focus", 0.0)) == 1:
                g["focus"] = np.array([float(np.squeeze(g.get("focus", 0.0))), 0.0, 0.0])
            if "direction" not in g:
                g["direction"] = np.array([1.0, 0.0, 0.0])
            if a.polarization_direction:
                g["polarizationDirection"] = np.array(a.polarization_direction)
            elif text(g.get("polarization", "")) == "linear" and "polarizationDirection" not in g:
                sys.exit("linear polarization: give --polarization-direction Z X Y")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q = p.add_subparsers(dest="cmd", required=True)
    c = q.add_parser("check")
    c.add_argument("file")
    u = q.add_parser("upgrade")
    u.add_argument("old")
    u.add_argument("new")
    u.add_argument("--sampling", required=True, choices=("cellAverage", "point"))
    u.add_argument("--charge-state-model", required=True, choices=("perCell", "perSpecies"))
    u.add_argument("--element", action="append", default=[], metavar="NAME=SYMBOL")
    u.add_argument("--polarization-direction", nargs=3, type=float, metavar=("Z", "X", "Y"))
    a = p.parse_args()
    if a.cmd == "upgrade":
        upgrade(a)
        a.file = a.new
    R, info = check(a.file)
    for k, v in info.items():
        print(f"  {k}: {v}")
    for w in R.warnings:
        print("  warning:", w)
    for e in R.errors:
        print("  ERROR:", e)
    print(f"{a.file}: {'valid plasma-state file, version 1' if not R.errors else str(len(R.errors)) + ' error(s)'}")
    return 1 if R.errors else 0


if __name__ == "__main__":
    sys.exit(main())
