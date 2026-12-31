# 3MF files from the 3MF Consortium's lib3mf

Thirteen packages of lib3mf 1.8.1's `TestFiles/` (the source archive Ubuntu ships as
`lib3mf_1.8.1+ds.orig.tar.xz`), unchanged. `tests/python/test_threemf_corpus.py` reads
them with both engines and compares counts and bounds with lib3mf when it is installed.

| File | From | What it is |
|---|---|---|
| `HierarchicalComponent.3mf` | `Production/` | A component of a component of a box |
| `Replaces_PP_701_04.3mf` | `Production/` | A component whose object is in another model part (`p:path`) |
| `2ProductionBoxes_OneSliceFile.3mf` | `Production/` | Two build items, each in a model part of its own, moved apart |
| `Box_Simple.3mf` | `BeamLattice/` | A box with a beam lattice and a clipping mesh that is not built |
| `Pass.3mf` | `RequiredExtensions/` | Requires the material and beam-lattice extensions |
| `Unsupported.3mf` | `RequiredExtensions/` | Requires an extension nobody has |
| `NotListed.3mf` | `RequiredExtensions/` | Requires a prefix that no namespace declares |
| `Box_OverridePositive.3mf` | `OPC_Issues/` | A colour group |
| `Box_ExtensionCustom.3mf` | `OPC_Issues/` | A model part that is not called `.model` |
| `MultiSliceStack_TwoFiles.3mf` | `Slice/` | Two low-resolution boxes whose slices are in other parts |
| `Slice_MustFail_TooRefsTooDeep.3mf` | `Slice/` | A build item naming an object that does not exist |
| `3mfbase10_box.3mf` | `CPP_UnitTests/` | A colour group and a texture group on one box |
| `3mfbase12_holed_cube.3mf` | `CPP_UnitTests/` | A cube with a hole, in inches |

lib3mf is distributed under the BSD-2-Clause licence of `LICENSE.BSD-2-Clause`, which
must stay beside the files.
