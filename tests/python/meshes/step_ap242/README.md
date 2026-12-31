# STEP AP242 fixtures

Three files written by OpenCASCADE 8.0's STEP writer from our own part, a 40 x 30 x 10 plate with a hole of diameter 12 through its middle. `tools/gen_step_fixtures.py` regenerates them (it needs `pip install cadquery-ocp`; the header's time stamp changes).

- `plate_pmi.step`: the B-rep and its triangles, with datums A and B, five geometric tolerances and two dimensions.
- `plate_assembly.step`: two instances of the plate, the second turned by 90 degrees about z and moved by (100, 0, 50).
- `plate_shell.step`: the triangles alone, as a `TESSELLATED_SHELL`.

`tests/python/test_step_ap242.py` reads them with both engines, and with OpenCASCADE where the core has it.
