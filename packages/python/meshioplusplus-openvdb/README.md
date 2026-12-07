# meshioplusplus-openvdb

OpenVDB (`.vdb`) sparse-volume reader and writer add-on for `meshioplusplus`.

Installing this package registers the native OpenVDB provider (`libopenvdb`, Apache-2.0 since OpenVDB 12.0.0) with `meshioplusplus` so `meshioplusplus.read("volume.vdb")` and `meshioplusplus.write("volume.vdb", mesh)` exchange `.vdb` files directly with Blender, Houdini, and ParaView.

```bash
pip install meshioplusplus[openvdb]
```
