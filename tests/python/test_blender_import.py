"""What Blender's own importers make of files meshio++ writes (roadmap 2.4.8).

Gated on ``bpy``, which the ``blender`` CI job installs. ``test_blender.py``
covers the bridge that builds ``bpy`` data directly; here a file is written and
Blender reads it with no meshio++ involved.
"""

import numpy as np
import pytest

import meshioplusplus as mio

bpy = pytest.importorskip("bpy")


@pytest.fixture
def scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    return bpy.context.scene


def _baked():
    """A curved patch of 4 by 3 squares, two triangles each, coloured by a baked field."""
    u, v = np.meshgrid(np.linspace(0, 1, 5), np.linspace(0, 1, 4))
    u, v = u.ravel(), v.ravel()
    points = np.column_stack([2 * u, v, 0.3 * u * v])
    corner = np.array([j * 5 + i for j in range(3) for i in range(4)])
    triangles = np.concatenate(
        [
            np.column_stack([corner, corner + 1, corner + 6]),
            np.column_stack([corner, corner + 6, corner + 5]),
        ]
    )
    mesh = mio.Mesh(
        points,
        [("triangle", triangles)],
        point_data={"uv": np.column_stack([u, v]) * 0.8 + 0.1, "h": u + v},
    )
    return mio.bake_texture(mesh, "h", size=(32, 16))


def test_a_baked_glb_imports_with_its_texture_and_uv(tmp_path, scene):
    mesh, image = _baked()
    path = tmp_path / "baked.glb"
    mio.write(path, mesh)
    assert bpy.ops.import_scene.gltf(filepath=str(path)) == {"FINISHED"}

    (obj,) = [o for o in scene.objects if o.type == "MESH"]
    data = obj.data
    assert not data.validate(), "Blender repaired the imported mesh"
    assert len(data.polygons) == len(mesh.cells[0].data)

    (material,) = data.materials
    (texture,) = [n for n in material.node_tree.nodes if n.type == "TEX_IMAGE"]
    assert tuple(texture.image.size) == (32, 16)
    pixels = np.array(texture.image.pixels[:]).reshape(16, 32, 4)
    # Blender's first row is the bottom one, the image's the top one.
    np.testing.assert_allclose(pixels[::-1] * 255, image, atol=0.5)
    base_color = next(
        link.to_socket.name for link in texture.outputs["Color"].links if link.is_valid
    )
    assert base_color == "Base Color"

    # Each corner has the uv its vertex was written with. glTF is y up and has its
    # uv origin at the top; the importer undoes both.
    world = np.array([obj.matrix_world @ v.co for v in data.vertices])
    layer = data.uv_layers.active.data
    seen = 0
    for loop in data.loops:
        at = np.linalg.norm(mesh.points - world[loop.vertex_index], axis=1)
        assert at.min() < 1e-6
        np.testing.assert_allclose(
            layer[loop.index].uv, mesh.point_data["uv"][at.argmin()], atol=1e-6
        )
        seen += 1
    assert seen == 3 * len(data.polygons)
