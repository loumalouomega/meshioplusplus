# A family SEACAS decomposed

`box.e` is a mesh of 16 hexahedra in two element blocks with a node set, a side set and one nodal scalar, one nodal vector and one element variable, written by meshio++.
`box.e.4.0` ... `box.e.4.3` are what SEACAS's `decomp -p 4 box.e` (the one conda-forge's `trilinos` 15.1.1 ships) made of it: each member holds a part of one block only, and members 0 and 1 hold cells of different blocks.
`tests/python/test_nemesis.py` checks that the family reads equal to the serial file.
Made for this repository; no third-party data.
