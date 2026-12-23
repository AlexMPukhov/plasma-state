#!/usr/bin/env python3
"""python3 tests/test_tool.py: writes the synthetic examples, checks them (ion numbers against the analytic integral), and
checks that each damaged copy is rejected with the right message. Also runs under pytest."""
import argparse
import os
import shutil
import sys
import tempfile

import h5py
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import make_examples as E          # noqa: E402
import plasma_state_tool as T      # noqa: E402

M, G, LH = "data/0/meshes/", "data/0/gridCoordinates/", "data/0/laserHistory"


def attr(o, k, v):
    return lambda f: f[o].attrs.__setitem__(k, v)


def drop(o, k=None):
    return lambda f: f[o].attrs.__delitem__(k) if k else f.__delitem__(o)


def value(d, i, v):
    return lambda f: f[d].__setitem__((i,) * f[d].ndim, v)


def scale(d, c):
    return lambda f: f[d].write_direct(np.ascontiguousarray(f[d][()] * c))


def heat(dim):
    def g(f):
        f.copy(M + "velocity", M + "e_heat_flux")
        f[M + "e_heat_flux"].attrs["unitDimension"] = np.array(dim, float)
    return g


def no_faces(f):
    for k in ("Al_density", "Al_charge_state"):
        del f[M + k].attrs["gridFaces"]


RZ, ST, D2, D3 = "example_rz.h5", "example_rz_faces.h5", "example_2d.h5", "example_3d.h5"
CASES = [
    (RZ, "no version", drop("/", "plasmaStateVersion"), "plasmaStateVersion"),
    (RZ, "version 2", attr("/", "plasmaStateVersion", "2.0"), "plasmaStateVersion"),
    (RZ, "unknown required feature", attr("/", "plasmaStateRequires", "magneticField"), "magneticField"),
    (RZ, "no sampling", drop("data/0", "sampling"), "sampling"),
    (RZ, "no speciesType", drop(M + "Al_density", "speciesType"), "speciesType"),
    (RZ, "no atomic mass", drop("data/0", "H_atomicMass"), "H_atomicMass"),
    (RZ, "no T_i", drop(M + "T_i"), "T_i missing"),
    (RZ, "heat flux in wrong unit", heat([1, 0, -1, 0, 0, 0, 0]), "e_heat_flux/z: unitDimension"),
    (RZ, "wrong geometry", attr(M + "T_e", "geometry", "cartesian"), "geometry"),
    (RZ, "other grid", attr(M + "T_e", "gridGlobalOffset", np.array([-2.9, 0.0])), "not on the grid"),
    (RZ, "first cell not at the axis", attr(M + "Al_density", "gridGlobalOffset", np.array([-3.0, 0.02])), "start at the axis"),
    (RZ, "temperature as energy", attr(M + "T_e", "unitDimension", np.array([2., 1, -2, 0, 0, 0, 0])), "unitDimension"),
    (RZ, "temperature not stored in eV", attr(M + "T_e", "unitSI", 1.0), "stored in eV"),
    (RZ, "NaN", value(M + "T_e", 3, np.nan), "not finite"),
    (RZ, "negative density", value(M + "Al_density", 3, -1.0), "negative"),
    (RZ, "Z above nuclear charge", value(M + "H_charge_state", 3, 1.5), "nuclear charge"),
    (RZ, "not neutral", scale(M + "e_density", 1.05), "differs from e_density"),
    (RZ, "superluminal", value(M + "velocity/z", 3, 1e12), "speed of light"),
    (RZ, "no waist", drop(LH, "waist"), "waist"),
    (RZ, "peak intensity", attr(LH, "peakIntensity", 1.0), "peakIntensity"),
    (RZ, "focus as one number", attr(LH, "focus", 0.0), "focus must have"),
    (RZ, "no polarization direction", drop(LH, "polarizationDirection"), "polarizationDirection missing"),
    (RZ, "polarization along the beam", attr(LH, "polarizationDirection", np.array([1., 0, 0])), "perpendicular"),
    (RZ, "direction not normalized", attr(LH, "direction", np.array([2., 0, 0])), "unit vector"),
    (ST, "stretched cell averages without faces", no_faces, "need gridFaces"),
    (ST, "faces not increasing", value(G + "z_faces", 5, 99.0), "increasing"),
    (ST, "missing coordinates", drop(G + "r"), "missing"),
    (D2, "oblique beam out of the plane", attr(LH, "direction", np.array([.6, 0, .8])), "outside the plane"),
    (D3, "oblique beam not announced", attr("/", "plasmaStateRequires", ""), "must contain obliqueIncidence"),
]


def run(d):
    fail = 0

    def report(ok, *msg):
        nonlocal fail
        fail += not ok
        print("ok  " if ok else "FAIL", *msg)

    E.main(d)
    for name, a in E.EXAMPLES.items():
        R, info = T.check(os.path.join(d, name))
        report(not R.errors and not R.warnings, name, "accepted", R.errors, R.warnings)
        for s in ("Al", "H"):
            q = info["ions"][s] / E.ions(a["labels"], a["faces"], s) - 1
            report(abs(q) < 1e-12, f"{name}: number of {s} ions / analytic - 1 = {q:.1e}")
    p = os.path.join(d, "damaged.h5")

    def damaged(src, change):
        shutil.copyfile(os.path.join(d, src), p)
        with h5py.File(p, "r+") as f:
            change(f)
        return T.check(p)[0].errors

    e = damaged(RZ, heat([0, 1, -3, 0, 0, 0, 0]))
    report(not e, "file with heat flux accepted", e)
    for src, name, change, msg in CASES:
        e = damaged(src, change)
        report(any(msg in x for x in e), name, "->", e[:1])

    def old(f):                    # the layout VLPL 1.3 reads, before version 1
        del f.attrs["plasmaStateVersion"], f.attrs["plasmaStateRequires"]
        a, g = f["data/0"].attrs, f[LH].attrs
        for s in ("Al", "H"):
            a[s + "_massNumber"] = a[s + "_atomicMass"]
            del a[s + "_atomicMass"], f[M + s + "_density"].attrs["speciesType"]
        del a["sampling"], a["chargeStateModel"], g["direction"], g["polarizationDirection"], g["beamType"]
        g["focus"] = 1e-6
        for o in f[M].values():
            o.attrs["geometry"] = "cartesian"
    report(bool(damaged(RZ, old)), "old file rejected")
    q = os.path.join(d, "upgraded.h5")
    T.upgrade(argparse.Namespace(old=p, new=q, element=[], sampling="cellAverage", charge_state_model="perSpecies",
                                 polarization_direction=[0.0, 1.0, 0.0]))
    R, _ = T.check(q)
    with h5py.File(q) as f:
        same = list(f[LH].attrs["focus"]) == [1e-6, 0, 0]
    report(not R.errors and same, "old file upgraded", R.errors)
    print("all passed" if not fail else f"{fail} FAILED")
    return fail


def test_tool(tmp_path):
    assert run(str(tmp_path)) == 0


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        sys.exit(1 if run(tmp) else 0)
