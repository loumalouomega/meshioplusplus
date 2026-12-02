"""Pure-Python pye57 reference for ASTM E2807 E57 terrestrial LiDAR point clouds (.e57)."""

import numpy as np

from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh


def _pye57():
    try:
        import pye57
    except ImportError as exc:
        raise ImportError(
            "meshio++: e57: reading or writing .e57 without libE57Format in the C++ "
            "core requires pye57 (pip install 'meshioplusplus[e57]')"
        ) from exc
    return pye57


def read(filename, scan=None, apply_pose=True):
    pye57 = _pye57()
    try:
        e57 = pye57.E57(str(filename))
    except Exception as exc:
        raise ReadError(f"meshio++: e57: cannot open '{filename}': {exc}") from None
    try:
        scan_count = int(e57.scan_count)
        if scan_count <= 0:
            raise ReadError(f"meshio++: e57: '{filename}' contains no data3D scans")
        if scan is not None:
            idx = int(scan)
            if not (0 <= idx < scan_count):
                raise ReadError(
                    f"meshio++: e57: scan index {idx} out of range ({scan_count} scans)"
                )
            indices = [idx]
        else:
            indices = list(range(scan_count))

        pts_parts = []
        cells = []
        int_parts = []
        rgb_parts = []
        any_int = False
        any_rgb = False
        offset = 0

        for s in indices:
            data = e57.read_scan(
                s,
                intensity=True,
                colors=True,
                transform=bool(apply_pose),
                ignore_missing_fields=True,
            )
            x = np.asarray(data["cartesianX"], dtype=np.float64)
            y = np.asarray(data["cartesianY"], dtype=np.float64)
            z = np.asarray(data["cartesianZ"], dtype=np.float64)
            n = len(x)
            if n == 0:
                continue
            pts_parts.append(np.column_stack((x, y, z)))
            cells.append(
                CellBlock(
                    "vertex",
                    np.arange(offset, offset + n, dtype=np.int64).reshape(-1, 1),
                )
            )
            offset += n
            if "intensity" in data:
                any_int = True
                int_parts.append(np.asarray(data["intensity"], dtype=np.float64))
            else:
                int_parts.append(np.full(n, np.nan, dtype=np.float64))
            if "colorRed" in data and "colorGreen" in data and "colorBlue" in data:
                any_rgb = True
                rgb_parts.append(
                    (
                        np.asarray(data["colorRed"], dtype=np.uint16),
                        np.asarray(data["colorGreen"], dtype=np.uint16),
                        np.asarray(data["colorBlue"], dtype=np.uint16),
                    )
                )
            else:
                z16 = np.zeros(n, dtype=np.uint16)
                rgb_parts.append((z16, z16, z16))

        points = (
            np.vstack(pts_parts) if pts_parts else np.zeros((0, 3), dtype=np.float64)
        )
        point_data = {}
        if any_int and int_parts:
            point_data["intensity"] = np.concatenate(int_parts)
        if any_rgb and rgb_parts:
            point_data["red"] = np.concatenate([p[0] for p in rgb_parts])
            point_data["green"] = np.concatenate([p[1] for p in rgb_parts])
            point_data["blue"] = np.concatenate([p[2] for p in rgb_parts])
        return Mesh(
            points,
            cells,
            point_data=point_data,
            field_data={"e57:scan_count": np.array([scan_count], dtype=np.int64)},
        )
    finally:
        e57.close()


def write(filename, mesh):
    pye57 = _pye57()
    pts = np.asarray(mesh.points, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[0] == 0:
        raise WriteError("meshio++: e57: cannot write an empty point cloud")
    data = {
        "cartesianX": pts[:, 0].copy(),
        "cartesianY": pts[:, 1].copy() if pts.shape[1] > 1 else np.zeros(len(pts)),
        "cartesianZ": pts[:, 2].copy() if pts.shape[1] > 2 else np.zeros(len(pts)),
    }
    if "intensity" in mesh.point_data:
        data["intensity"] = np.asarray(mesh.point_data["intensity"], dtype=np.float64)
    if all(c in mesh.point_data for c in ("red", "green", "blue")):
        data["colorRed"] = np.asarray(mesh.point_data["red"], dtype=np.uint16)
        data["colorGreen"] = np.asarray(mesh.point_data["green"], dtype=np.uint16)
        data["colorBlue"] = np.asarray(mesh.point_data["blue"], dtype=np.uint16)
    e57 = pye57.E57(str(filename), mode="w")
    try:
        e57.write_scan_raw(data)
    finally:
        e57.close()
