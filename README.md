# plasma-state

One file that carries the state of a plasma from a hydrodynamics code to a particle-in-cell (PIC) code: ion densities,
charge states, temperatures, flow, and the part of the laser pulse still to come. Any hydro code can write it, any PIC
code can read it. The file is a valid [openPMD](https://github.com/openPMD/openPMD-standard) 1.1 file (HDF5); this
repository defines the names and the meaning of the records and gives a tool that checks a file.

**Status: version 1, draft.**

| file | content |
|---|---|
| [FORMAT.md](FORMAT.md) | the format |
| [plasma_state_tool.py](plasma_state_tool.py) | checks a file against the format; upgrades older plasma-state files of [VLPL](https://github.com/AlexMPukhov/VLPL) |
| [make_examples.py](make_examples.py) | writes small synthetic example files (z, r), (z, x), (z, x, y), (z), uniform and stretched, normal and oblique incidence; also a template for a writer |
| [tests/test_tool.py](tests/test_tool.py) | tests |

Python 3 with numpy and h5py:

```
python3 make_examples.py examples
python3 plasma_state_tool.py check examples/example_rz.h5
python3 plasma_state_tool.py upgrade old.h5 new.h5 --sampling cellAverage --charge-state-model perCell --polarization-direction 0 1 0
python3 tests/test_tool.py
```

`check` prints the number of ions of each species, the number of electrons and the neutrality of the file, and returns 0
for a valid file. It reads the data in slabs, so a file need not fit into memory.

## Tests

- The five example files are accepted. Their ion numbers agree with the analytic integral of the profile to 3e-14, also on the
  stretched grid with cell faces.
- 29 damaged files (missing or wrong attributes, units, grids, negative or non-finite values, broken neutrality, inconsistent laser
  vectors) are each rejected with the right message.
- An older VLPL file is rejected, and accepted after `upgrade`.
- VLPL 1.3 (unchanged reader) loads `example_rz.h5` and `example_2d.h5`: the numbers of Al and H ions agree with the file to 2e-5, the
  number of electrons to 6e-4, the critical density lies in the same cell, and the loaded plasma is neutral to round-off.

Not tested: 3D files and non-uniform grids in a PIC code, and any PIC code other than VLPL.

## Licence

MIT, see [LICENSE](LICENSE). The licence covers this repository, not the codes that write or read the files.
