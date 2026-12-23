#!/usr/bin/env python3
"""Writes synthetic plasma-state files, version 1 (FORMAT.md): make_examples.py [DIR]. Needs numpy and h5py.

A flat aluminium foil with an exponential front and some hydrogen; the values are exact cell averages of formulas, so the
number of ions is known analytically (function ions). No hydrodynamics code is involved.

    example_rz.h5          (z, r), uniform
    example_rz_faces.h5    (z, r), stretched in both directions, with gridCoordinates and gridFaces
    example_2d.h5          (z, x), p-polarized
    example_3d.h5          (z, x, y), 30 degrees incidence, s-polarized
    example_1d.h5          (z)
"""
import os
import sys

import h5py
import numpy as np

LAM, NC = 0.8e-6, 1.7419596e27            # m, critical density in m^-3
NS, L, D = 5 * NC, 0.25, 0.5              # foil density; scale length and thickness in um; surface at z = 0
B, W = 0.2, 4.0                           # transverse modulation 1 + B cos(pi s / W), s = r, x, y in um
MAT = {"Al": ("Al", 26.981538, 13.0, 1.0, 10.0), "H": ("H", 1.00794, 1.0, 0.2, 1.0)}   # element, mass, Z_nuc, n / NS, Z


def along(a, b):
    """Integral over z from a to b of exp(z / L) in front of the surface, 1 in the foil, 0 behind it."""
    F = lambda z: np.where(z < 0, L * np.exp(np.minimum(z, 0) / L), L + np.clip(z, 0, D))
    return F(b) - F(a)


def across(a, b, r):
    """Integral of 1 + B cos(pi s / W) over s, or over the ring area 2 pi r dr."""
    k = np.pi / W
    if r:
        F = lambda s: np.pi * s ** 2 + 2 * np.pi * B * (s * np.sin(k * s) / k + np.cos(k * s) / k ** 2)
    else:
        F = lambda s: s + B * np.sin(k * s) / k
    return F(b) - F(a)


def ions(labels, faces, sp="Al"):
    """Analytic number of ions between the outer faces (um): RZ total, 2D per m, 3D total, 1D per m^2."""
    n = NS * MAT[sp][3] * along(faces[0][0], faces[0][-1]) * 1e-6
    for l, e in zip(labels[1:], faces[1:]):
        n *= across(e[0], e[-1], l == "r") * (1e-12 if l == "r" else 1e-6)
    return float(n)


def write(path, labels, faces, stretched=False, angle=0.0, pol="p"):
    shape = tuple(len(e) - 1 for e in faces)
    f1 = [along(faces[0][:-1], faces[0][1:]) / np.diff(faces[0])]
    for l, e in zip(labels[1:], faces[1:]):
        f1.append(across(e[:-1], e[1:], l == "r") / (np.pi * np.diff(e ** 2) if l == "r" else np.diff(e)))
    prof = f1[0]
    for a in f1[1:]:
        prof = np.multiply.outer(prof, a)
    zc = 0.5 * (faces[0][1:] + faces[0][:-1]).reshape((-1,) + (1,) * (len(shape) - 1))
    on = prof > 0
    with h5py.File(path, "w") as f:
        for k, v in dict(openPMD="1.1.0", basePath="/data/%T/", meshesPath="meshes/", iterationEncoding="fileBased",
                         iterationFormat=os.path.basename(path), software="plasma-state/make_examples.py",
                         plasmaStateVersion="1.0", plasmaStateRequires="obliqueIncidence" if angle else "").items():
            f.attrs[k] = np.bytes_(v) if v else ""
        f.attrs["openPMDextension"] = np.uint32(0)
        it = f.create_group("data/0")
        it.attrs.update(time=0.0, dt=0.0, timeUnitSI=1.0, laserWavelength=LAM, timeToPeak=60e-15)
        for k, v in dict(species="Al,H", sampling="cellAverage", chargeStateModel="perSpecies").items():
            it.attrs[k] = np.bytes_(v)
        for s, (el, mass, zn, _, _) in MAT.items():
            it.attrs[s + "_element"] = np.bytes_(el)
            it.attrs[s + "_atomicMass"] = mass
            it.attrs[s + "_nuclearCharge"] = zn
        m = it.create_group("meshes")
        if stretched:
            for l, e in zip(labels, faces):
                it.create_dataset(f"gridCoordinates/{l}", data=0.5 * (e[1:] + e[:-1]))
                it.create_dataset(f"gridCoordinates/{l}_faces", data=e)

        def attrs(o, ud):
            o.attrs["geometry"] = np.bytes_("cylindrical" if "r" in labels else "cartesian")
            o.attrs["dataOrder"] = np.bytes_("C")
            o.attrs["axisLabels"] = np.array(labels, dtype="S")
            o.attrs["gridSpacing"] = np.array([np.diff(e).min() for e in faces])
            o.attrs["gridGlobalOffset"] = np.array([0.0 if stretched else e[0] for e in faces])
            o.attrs["gridUnitSI"] = 1e-6
            o.attrs["timeOffset"] = 0.0
            o.attrs["unitDimension"] = np.array(list(ud) + [0.0] * (7 - len(ud)), float)
            if stretched:
                o.attrs["gridCoordinates"] = np.array([f"/data/0/gridCoordinates/{l}" for l in labels], dtype="S")
                o.attrs["gridFaces"] = np.array([f"/data/0/gridCoordinates/{l}_faces" for l in labels], dtype="S")

        def comp(g, name, data, unit=1.0):
            d = g.create_dataset(name, data=np.broadcast_to(data, shape).astype(float))
            d.attrs["unitSI"] = unit
            d.attrs["position"] = np.full(len(labels), 0.0 if stretched else 0.5)
            return d

        ne = 0
        for s, (el, _, _, part, z) in MAT.items():
            d = comp(m, s + "_density", NS * part * prof)
            attrs(d, [-3])
            d.attrs["element"] = d.attrs["speciesType"] = np.bytes_(el)
            attrs(comp(m, s + "_charge_state", z * on), [])
            ne = ne + NS * part * prof * z
        attrs(comp(m, "e_density", ne), [-3])
        for k, T in (("T_e", 200.0), ("T_i", 60.0)):
            attrs(comp(m, k, T * on, 11604.518), [0, 0, 0, 0, 1])
        v = m.create_group("velocity")
        attrs(v, [1, 0, -1])
        for l in labels:
            comp(v, l, np.where(zc < 0, -2e5, 0.0) * on if l == "z" else 0.0)
        g = it.create_group("laserHistory")
        t = np.linspace(0, 200e-15, 1001)
        g.create_dataset("time", data=t).attrs["unitSI"] = 1.0
        g.create_dataset("intensity", data=1e22 * (1e-12 + np.exp(-4 * np.log(2) * ((t - 60e-15) / 20e-15) ** 2))).attrs["unitSI"] = 1.0
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        g.attrs.update(peakIntensity=1e22, wavelength=LAM, timeToPeak=60e-15, waist=2e-6, focus=np.zeros(3),
                       direction=np.array([c, s, 0.0]), polarizationDirection=np.array([-s, c, 0.0] if pol == "p" else [0.0, 0.0, 1.0]))
        for k, v in dict(beamType="gaussian", polarization="linear", coverage="complete").items():
            g.attrs[k] = np.bytes_(v)


Z = np.linspace(-3.0, 1.0, 201)
S = np.concatenate([-0.02 * (np.exp(np.linspace(5.02, 0, 60)) - 1)[:-1], np.linspace(0, 0.5, 41), [0.6, 0.8, 1.0]])
EXAMPLES = {
    "example_rz.h5": dict(labels=["z", "r"], faces=[Z, np.linspace(0, 4, 41)]),
    "example_rz_faces.h5": dict(labels=["z", "r"], faces=[S, 4 * np.linspace(0, 1, 31) ** 1.5], stretched=True),
    "example_2d.h5": dict(labels=["z", "x"], faces=[Z, np.linspace(-4, 4, 81)]),
    "example_3d.h5": dict(labels=["z", "x", "y"], faces=[np.linspace(-3, 1, 101), np.linspace(-4, 4, 21), np.linspace(-4, 4, 17)],
                          angle=30.0, pol="s"),
    "example_1d.h5": dict(labels=["z"], faces=[Z]),
}


def main(out="."):
    os.makedirs(out, exist_ok=True)
    for name, a in EXAMPLES.items():
        write(os.path.join(out, name), **a)
    return EXAMPLES


if __name__ == "__main__":
    main(*sys.argv[1:2])
    print("wrote", ", ".join(EXAMPLES))
