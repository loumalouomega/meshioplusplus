# AMReX plotfiles

Small plotfiles written by AMReX 26.12 itself, by `gen.cpp`, made for this repository.
`tests/python/test_amrex.py` and `tests/cpp/test_amrex.cpp` read them.

The domain is `[-1, 1]` in x, shifted by 0.25 per further axis, with 8 cells per axis in
boxes of 4. Level 1 refines a quarter of it with two boxes, level 2 the first of them, each
twice as fine as the one above. At a cell's centre `density` is `1 + x + 2y + 4z` and the
second variable `level + xy/3`; the nodal field `amrexvec_nu_*` (listed as AMR-Wind lists
its own) is the point itself. The time is 0.125.

| Plotfile | Arguments of `gen` | What it is there for |
|---|---|---|
| `plt2d` | 2-D, `t.nodal=1` | Three levels, multifab header version 1, a variable named `x velocity` |
| `plt2d_v2` | 2-D, `t.nodal=1 t.levels=2 vismf.headerversion=2` | FABs without headers of their own |
| `plt2d_f3` | 2-D, `t.nodal=1 t.levels=2 vismf.headerversion=3 fab.format=NATIVE_32` | 32-bit reals, header version 3 |
| `plt2d_v4` | 2-D, `t.nodal=1 t.levels=2 vismf.headerversion=4` | Header version 4 |
| `plt2d_shift` | 2-D, `t.nodal=1 t.levels=2 t.lo=-3 t.var=xvel` | A domain whose indices start at -3; `gen` computes the values as if they started at 0 |
| `plt3d` | 3-D, `t.nodal=1 t.levels=2 t.var=xvel` | Three dimensions |
| `plt1d` | 1-D, `t.nodal=1 t.levels=2` | One dimension |
