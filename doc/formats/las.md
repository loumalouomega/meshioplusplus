# LAS / LAZ — ASPRS point clouds (`.las`, `.laz`)

The ASPRS LAS format airborne and mobile laser scanners write, versions 1.2 to 1.4 and point formats 0 to 10 (roadmap 2.4.6.1). Both engines read and write uncompressed `.las` natively (`formats/las.cpp`, `meshioplusplus.las`), and they write the same bytes. Compressed `.laz` (roadmap 2.4.6.2) is supported through `lazperf` (`-DMESHIOPLUSPLUS_WITH_LAZ=ON`) in the C++ core and `laspy[lazrs]` (`pip install 'meshioplusplus[laz]'`) in Python.

| | |
|---|---|
| **Format name** | `las`, `laz` |
| **Extensions** | `.las`, `.laz` |
| **Read / Write** | ✓ / ✓ (LAS 1.4, point formats 6 to 8; LAZ optional) |
| **Extra dependencies** | None for `.las`; `lazperf` (core) or `laspy[lazrs]` (Python) for `.laz` |

## Reading

```python
import meshioplusplus

cloud = meshioplusplus.read("scan.las")
thin = meshioplusplus.las.read("scan.las", every=10, arrays=["classification", "intensity"])
```

- The points are `X Y Z` scaled by the header's scale and offset, in one `vertex` block (as [`pcd`](./pcd.md) does).
- Every field of the point format is point data under laspy's names and in its LAS type: `intensity`, `return_number`, `number_of_returns`, `scan_direction_flag`, `edge_of_flight_line`, `classification`, `synthetic`, `key_point`, `withheld`, `overlap` and `scanner_channel` (formats 6 to 10), `scan_angle_rank` (formats 0 to 5) or `scan_angle` (6 to 10, in 0.006-degree steps), `user_data`, `point_source_id`, `gps_time`, `red`, `green`, `blue` and `nir`. Wave-packet fields and any bytes past the standard record length are skipped.
- The variable-length records are kept verbatim in `field_data["las:vlrs"]` (bytes), and LAS 1.4 extended VLRs (EVLRs, 60-byte headers appended after the point data) are kept verbatim in `field_data["las:evlrs"]` (bytes), so the CRS (GeoKeys or WKT) and vendor metadata travel with the cloud. `las:scale`, `las:offset`, `las:version` and `las:point_format` are field data too.
- `every=n` keeps every n-th point (`LasReadOptions::mEvery`); `arrays=` and `points_only=` are the usual selective-read options.

## Writing

```python
meshioplusplus.write("out.las", cloud)
```

LAS 1.4 with point format 6, or 7 when the mesh has `red`, `green` and `blue`, or 8 with `nir` too. Every point of the mesh is written (its cells are not). The scale and offset come from `las:scale` and `las:offset`, else 0.001 and the floored minimum; a coordinate that does not fit the int32 grid is refused by name. The kept VLRs and extended VLRs (`las:evlrs`) are written back (with the LAS 1.4 header EVLR offset and count populated), and the fields the mesh carries fill the record (`return_number` and `number_of_returns` default to 1, `scan_angle_rank` is converted to `scan_angle`). The creation date and GUID are zero, so the bytes depend on the cloud alone.

## Georeferencing {#crs}

The CRS the VLRs (or LAS 1.4 EVLRs) state is also read as `field_data["meshio:crs"]` ([units and CRS](/units)): the WKT of a `LASF_Projection` 2112 record, else `EPSG:<code>` from the ProjectedCSType (3072) or GeographicType (2048) key of a GeoTIFF 34735 record. A write keeps `las:vlrs` verbatim when they state the mesh's CRS; otherwise their projection records are dropped and a 2112 record of `meshio:crs` added. An `EPSG:<code>` CRS is warned about and not written, because the point formats 6 to 10 this writer uses take WKT only; reproject or convert it to WKT first. Both engines.

## Verification

laspy 2.7 writes the files the tests read (point formats 0, 1, 2, 3, 6, 7 and 8; versions 1.2 to 1.4), and reads what meshio++ writes (`tests/python/test_las.py`).
