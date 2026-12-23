# Plasma-state file, version 1

Draft, December 2026. Comments are welcome as issues of this repository.

**Purpose.** One file that carries the state of a plasma from a hydrodynamics code to a particle-in-cell (PIC) code: ion
densities, charge states, temperatures, flow, and the part of the laser pulse still to come. Any hydro code can write it
and any PIC code can read it.

**Basis.** The file is a valid openPMD 1.1 file (HDF5). openPMD fixes the container, grids, units and axes. This document
adds what openPMD leaves open: the names and the meaning of the records. Where openPMD or one of its extensions already
has a convention, that convention is used. The names follow the plasma-state file of
[VLPL](https://github.com/AlexMPukhov/VLPL), whose release 1.3 already loads such files (section 8).

"Must", "should" and "may" are used in their usual sense: required, recommended, allowed.

## 1. Conventions

1. **Axes.** The main axis is z. Axes are (z, r) in axisymmetric geometry, (z, x) in 2D, (z, x, y) in 3D, or z alone. The
   laser comes from the side of small z; its direction is given in section 5 and is +z for normal incidence on a target
   whose surface is perpendicular to z. A code with another main axis renames the axes when writing or reading. Going from
   (z, x, y) to a code whose laser runs along x is a cyclic change, (x, y, z) = (z, x, y) of the file, and keeps the axes
   right-handed.
2. **One time.** All records belong to the same instant, the *cut*. There is one iteration per file.
3. **One grid.** All mesh records share the same grid, uniform or with non-uniform spacing. Outside the grid there is
   vacuum. The grid covers the whole target: mirror planes are unfolded.
4. **Units.** Every record has `unitSI` and `unitDimension`; a reader multiplies by `unitSI` and never assumes a unit.
5. **Empty cells.** Where a density is 0, the other records must still be finite numbers (0 is allowed).

## 2. Attributes

Root of the file, in addition to those openPMD requires:

| attribute | type | meaning |
|---|---|---|
| `plasmaStateVersion` | string, must | `"1.0"`. A reader accepts any 1.x and stops at 2.x |
| `plasmaStateRequires` | string, must | comma-separated list of features from sections 5 and 6 that a reader must understand; empty if there are none. **A reader stops if it finds a name it does not know** |

Iteration group (`/data/0`):

| attribute | type | meaning |
|---|---|---|
| `time`, `dt`, `timeUnitSI` | must (openPMD) | time of the cut in the hydro run |
| `species` | string, must | comma-separated names of the ion species, for example `"Al,H"` |
| `sampling` | string, must | `"cellAverage"`: each value is the mean over the cell around its point; a conservative hydro code writes this. `"point"`: the value at the point, for profiles given by a formula. Section 4 says how to read them |
| `chargeStateModel` | string, must | `"perSpecies"`: each species has its own mean charge state. `"perCell"`: the hydro code has one value per cell, copied to all species |
| `<sp>_element` | string, must | chemical symbol without the isotope, `H` for deuterium; repeats `speciesType` for readers that do not know it |
| `<sp>_atomicMass` | float, must | atomic mass in u, for example 2.014 for deuterium |
| `<sp>_nuclearCharge` | float, must | nuclear charge number |
| `laserWavelength` | float, should | m |
| `timeToPeak` | float, should | s, from the cut to the peak of the main pulse |

A species name consists of letters, digits and `_` and starts with a letter. The names `e`, `electrons`, `hot_e`, `T` and
`velocity` are reserved.

## 3. Mesh records

| record | must / should / may | unit after `unitSI` | meaning |
|---|---|---|---|
| `<sp>_density` | must | m⁻³ | number density of all atoms and ions of the species |
| `<sp>_charge_state` | must | 1 | mean charge state, between 0 and the nuclear charge |
| `T_e`, `T_i` | must | K | electron and ion temperature. **The numbers in the file are in eV**, `unitSI` = 11604.518 |
| `velocity/{z, r}`, `{z, x}`, `{z, x, y}` or `{z}` | should | m/s | fluid velocity, common to electrons and ions. Missing means zero |
| `e_density` | should | m⁻³ | electron density of the hydro code, **for checking only** |
| `e_heat_flux/{…}`, components as `velocity` | may | W/m² | electron heat flux of the last step: the face fluxes of the hydro code, remapped to the cell centres |
| `e_heat_flux_ratio` | may | 1 | \|q\| / \|q_SH\|, with q_SH the local Spitzer-Härm flux without flux limiter |

- **Species.** Each `<sp>_density` must have the attribute `speciesType` of the openPMD extension *SpeciesType*: `Al`, or
  `#2H` for deuterium. This names element and isotope. The attribute `element` must be there too, because VLPL 1.3
  reads it. Mass and nuclear charge have no openPMD convention for meshes (openPMD defines `mass` and `charge` only for
  particles); section 2 defines them.
- **Electrons.** The PIC code creates them from the ions, n_e = Σ Z n_i, so that the plasma is neutral. `e_density` should
  agree with this sum; the writer reports a difference, it does not hide it.
- **Temperatures are in eV.** All temperature records, also the reserved ones of section 6, store k T in eV. `unitSI` = 11604.518
  (K per eV) is only the conversion factor that openPMD demands, because its base unit of temperature is the kelvin.
- **Temperatures** are defined by the energy of the particles: thermal energy density (3/2) n k T, separately for
  electrons and ions. This is the energy a PIC code represents. It differs from the internal energy of an equation of
  state, which also contains ionization and cold pressure.
- **Cell averages.** In a file with `sampling = "cellAverage"` the densities are averages over the volume of the cell. The
  other records are averages with the weight that keeps the sums: the charge state weighted with the ion density of the
  species, `T_e` with the electron density, `T_i` with the total ion density, the velocity with the mass density.
- **Velocity** is momentum density divided by mass density. Electrons and ions start with the same velocity, so there is
  no initial current and no initial field.
- **Charge state.** With `perSpecies` every material has its own mean charge state. This matters where materials mix, for
  example protons in a contaminant layer on a metal.
- **Heat flux.** It tells how far the electrons are from a local Maxwellian. A reader may ignore it: the PIC run then
  starts with Maxwellian electrons and builds up the heat flux itself. For that reason it is not listed in
  `plasmaStateRequires`.

## 4. Grid

- `axisLabels` is authoritative for the geometry.
- `geometry` is `"cartesian"` for (z), (z, x) and (z, x, y), and `"cylindrical"` for (z, r). openPMD reserves the name
  `cylindrical` without defining it yet. openPMD's `thetaMode` needs an additional array dimension for the azimuthal modes
  and is not used here.
- Uniform grid: point j lies at (`gridGlobalOffset` + (j + `position`) `gridSpacing`) `gridUnitSI`. In a file with cell
  averages the points are the cell centres. In (z, r) the first cell then starts at the axis, r = 0.
- Non-uniform grid: the attribute `gridCoordinates` gives the paths of the coordinate arrays, as in
  [the rectilinear-mesh convention](https://github.com/AlexMPukhov/GEM-PIC-RZ/blob/main/docs/openpmd_rectilinear.md).
  A reader that supports only uniform grids must stop when it finds `gridCoordinates`.
- **Cell faces.** The attribute `gridFaces` has the same form as `gridCoordinates`: one string per axis, the absolute path of
  a 1D data set, or an empty string. The data set holds the N + 1 faces of the N cells in the units of the coordinates,
  increasing; point j lies between faces j and j + 1. A non-uniform axis of a file with cell averages must have it, because the
  faces do not follow from the points. The points stay in the file, because openPMD readers need them; the centres of
  the cells are a good choice. On a uniform axis the faces are at (`gridGlobalOffset` + (j + `position` ± ½) `gridSpacing`) `gridUnitSI`.

**Reading cell averages.** The sums over the cells (in r: weighted with the ring volume) are the particle numbers of the
hydro run, so the reader must treat the two kinds of file differently:

- `"cellAverage"`: the density is constant within each file cell. The number of particles in a PIC cell is the integral
  over its overlap with the file cells. This keeps the number of ions, and with n Z, n Z T_e, n T_i and n v treated the same
  way also electrons, thermal energy and momentum.
- `"point"`: values between the points are interpolated linearly.

Taking cell averages as point values gives a different areal density on stretched grids and at steep surfaces. A reader
that does this must report the difference (section 7).

## 5. Laser after the cut

The group `laserHistory` in the iteration (should be present) lets the PIC code continue the same pulse.

| item | meaning |
|---|---|
| `time` | data set, s; 0 is the cut; increasing |
| `intensity` | data set, W/m²; cycle-averaged, on the axis of the beam at the focus **in vacuum**, without the plasma |
| `peakIntensity`, `wavelength`, `timeToPeak` | attributes, must: W/m², m, s |
| `focus` | attribute, must: position of the focus in the file's coordinates, three numbers (z, x, y), m. (z, 0, 0) in axisymmetric geometry |
| `direction` | attribute, must: direction of the beam, unit vector (z, x, y); (1, 0, 0) is normal incidence |
| `beamType` | attribute, must: `"gaussian"`, or another name, which a reader must not treat as Gaussian |
| `waist` | attribute, must for Gaussian beams: 1/e² radius of the intensity, m |
| `polarization` | attribute, must: `"linear"` or `"circular"` |
| `polarizationDirection` | attribute, must for linear polarization: direction of the electric field, unit vector (z, x, y) perpendicular to `direction` |
| `coverage` | attribute, should: `"complete"`, or `"incomplete: <reason>"` if the data end before the pulse does |

Between the points the logarithm of the intensity is interpolated linearly. The intensity at time t is the one that would
reach the point `focus` at that time.

All vectors have three components (z, x, y) in every geometry. In a (z, x) file the polarization (0, 1, 0) is therefore
p and (0, 0, 1) is s; the word "linear" alone would not say which.

**Oblique incidence.** If `direction` is not (1, 0, 0), the writer must put `obliqueIncidence` into `plasmaStateRequires`, so
that a reader that knows only normal incidence stops. Its z component is positive. An oblique beam needs a (z, x) file with
the direction in this plane, or a (z, x, y) file.

Version 1 has one beam. The group name `laserHistory_2` is reserved for a second one.

## 6. Reserved names for later versions

These names are fixed now, so that nobody uses them for something else. Their exact definition follows when the first pair
of codes needs them. If ignoring an entry would make the PIC run wrong, the writer puts its feature name into
`plasmaStateRequires`.

| feature | records | purpose |
|---|---|---|
| `hotElectrons` | `hot_e_density`, `hot_e_temperature`, `hot_e_velocity/{…}` | hot-electron population, not contained in `T_e` |
| `chargeStates` | `<sp>_charge_<k>_density`, k = 0 … nuclear charge | densities of the individual charge states |
| `speciesVelocity` | `<sp>_velocity/{…}`, `e_velocity/{…}` | separate flows |
| `speciesTemperature` | `<sp>_temperature` | separate ion temperatures |
| `magneticField` | `B/{…}` (T) | field from an MHD code |
| `spinPolarization` | `<sp>_spin_polarization/{…}`, `e_spin_polarization/{…}` | spin polarization vector of nuclei and electrons, length 0 … 1 |
| `secondBeam` | group `laserHistory_2` | a second laser beam |

The way back from PIC to hydro (deposited energy and momentum) is not part of this format.

## 7. Checks

Both sides use the same quantities. The writer checks the file against the hydro state, the PIC code checks its loaded
particles against the file.

| quantity | agreement |
|---|---|
| number of ions of each species, and areal density along the axis | 1 % |
| number of electrons, Σ Z n_i against `e_density` | 1 % |
| position of the critical density on the axis | one PIC cell |
| density scale length at the critical density | 2 % |
| thermal energy and energy of the flow | sampling noise |

The limits are those of the check script of VLPL. A conservative writer reaches much better values.

## 8. State of the implementations

| code | state |
|---|---|
| VLPL 1.3 | loads version 1 files with normal incidence. **It does not read `sampling`, `plasmaStateVersion`, `plasmaStateRequires`, `direction` and `polarizationDirection` yet:** it interpolates linearly between the points also for cell averages, and the user has to set the polarization and to exclude files with an unknown feature (the tool of this repository names them) |

Additions by the authors of other codes are welcome.

Differences between a version 1 file and the plasma-state files written for VLPL before: the attributes of section 2
(`<sp>_atomicMass` was `<sp>_massNumber`), `speciesType`, `geometry = "cylindrical"` for (z, r), `focus` as three numbers
instead of one, `direction` and `polarizationDirection`. `plasma_state_tool.py upgrade` makes these changes.
