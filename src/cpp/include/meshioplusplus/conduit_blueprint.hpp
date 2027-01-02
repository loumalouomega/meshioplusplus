//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
#pragma once

/**
 * @file conduit_blueprint.hpp
 * @brief The Conduit Mesh Blueprint adapter in C++ (roadmap 10.1): a mesh as
 *        a `conduit::Node` and back, with no Python in the loop.
 *
 * Header-only and opt-in: nothing in the library includes this file or links
 * Conduit. An application that has Conduit (LLNL's `conduit` and
 * `conduit_blueprint` libraries) includes it and links them itself; without
 * `<conduit.hpp>` on the include path the file declares nothing, so the single
 * header and an installed tree carry it at no cost.
 *
 * The node layout is the Python `to_conduit` / `from_conduit`'s (see
 * doc/interop.md), so a node made by either reads in the other: one domain,
 * the `explicit` coordset `coords`, the `unstructured` topology `mesh` (one
 * shape for one fixed-size cell type, `mixed` with VTK `shape_map` ids for
 * several, `polygonal` for polygons alone, `polyhedral` with polygonal
 * `subelements` for polyhedra alone), `point_data` / `cell_data` as `vertex` /
 * `element` fields (a vector as one child per component: `x`, `y`, `z`, or
 * `c0`... past three), and `field_data["meshio:time"]` as `state/time`.
 *
 * The writer reads the mesh through `MeshView`, so it copies each array once
 * into the node and keeps the element types (`float` coordinates are written
 * as `float64`, the Blueprint's coordinate type). The reader takes explicit
 * coordsets and unstructured topologies; a uniform, rectilinear or structured
 * one is an `Unsupported` that names the Python reader, which takes them.
 */

#if __has_include(<conduit.hpp>)

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <conduit.hpp>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/mesh_view.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::conduit_detail {

/** @brief One fixed-size Blueprint shape: its meshio++ type, nodes and VTK id. */
struct BlueprintShape {
    const char* mpBlueprint;
    const char* mpMeshio;
    std::size_t mNodes;
    std::int32_t mVtkId;
};

inline constexpr std::array<BlueprintShape, 8> kBlueprintShapes{{
    {"point", "vertex", 1, 1},
    {"line", "line", 2, 3},
    {"tri", "triangle", 3, 5},
    {"quad", "quad", 4, 9},
    {"tet", "tetra", 4, 10},
    {"hex", "hexahedron", 8, 12},
    {"wedge", "wedge", 6, 13},
    {"pyramid", "pyramid", 5, 14},
}};

inline const BlueprintShape* shape_by_meshio(const std::string& rType) {
    for (const auto& r_shape : kBlueprintShapes)
        if (rType == r_shape.mpMeshio)
            return &r_shape;
    return nullptr;
}

inline const BlueprintShape* shape_by_blueprint(const std::string& rName) {
    for (const auto& r_shape : kBlueprintShapes)
        if (rName == r_shape.mpBlueprint)
            return &r_shape;
    return nullptr;
}

inline std::vector<std::int64_t> offsets_of(const std::vector<std::int64_t>& rSizes) {
    std::vector<std::int64_t> out(rSizes.size(), 0);
    for (std::size_t i = 1; i < rSizes.size(); ++i)
        out[i] = out[i - 1] + rSizes[i - 1];
    return out;
}

/** @brief Column `Col` of a view as a packed vector. */
template <class T>
std::vector<T> column(const Strided2D<T>& rView, std::size_t Col) {
    std::vector<T> out(rView.Rows());
    for (std::size_t r = 0; r < rView.Rows(); ++r)
        out[r] = rView(r, Col);
    return out;
}

/** @brief `rNode` set to the values of several views' column `Col`, stacked. */
template <class T>
void set_stacked(conduit::Node& rNode, const std::vector<ArrayView>& rParts, std::size_t Col) {
    std::vector<T> values;
    for (const ArrayView& r_part : rParts) {
        const auto view = r_part.template As<T>();
        for (std::size_t r = 0; r < view.Rows(); ++r)
            values.push_back(view(r, Col));
    }
    rNode.set(values);
}

/** @brief One field's component `Col`, in the array's own element type. */
inline void set_component(conduit::Node& rNode, const std::vector<ArrayView>& rParts,
                          std::size_t Col) {
    switch (rParts.front().Dtype()) {
        case DType::Float32:
            set_stacked<float>(rNode, rParts, Col);
            break;
        case DType::Float64:
            set_stacked<double>(rNode, rParts, Col);
            break;
        case DType::Int8:
            set_stacked<std::int8_t>(rNode, rParts, Col);
            break;
        case DType::Int16:
            set_stacked<std::int16_t>(rNode, rParts, Col);
            break;
        case DType::Int32:
            set_stacked<std::int32_t>(rNode, rParts, Col);
            break;
        case DType::Int64:
            set_stacked<std::int64_t>(rNode, rParts, Col);
            break;
        case DType::UInt8:
            set_stacked<std::uint8_t>(rNode, rParts, Col);
            break;
        case DType::UInt16:
            set_stacked<std::uint16_t>(rNode, rParts, Col);
            break;
        case DType::UInt32:
            set_stacked<std::uint32_t>(rNode, rParts, Col);
            break;
        case DType::UInt64:
            set_stacked<std::uint64_t>(rNode, rParts, Col);
            break;
        default:
            throw Unsupported("to_blueprint: a field of a non-numeric dtype");
    }
}

inline bool is_numeric(DType Dtype) {
    switch (Dtype) {
        case DType::Float32:
        case DType::Float64:
        case DType::Int8:
        case DType::Int16:
        case DType::Int32:
        case DType::Int64:
        case DType::UInt8:
        case DType::UInt16:
        case DType::UInt32:
        case DType::UInt64:
            return true;
        default:
            return false;
    }
}

/** @brief A field node from one array per part (a part per written block). */
inline void write_field(conduit::Node& rFields, const std::string& rName, const char* pAssociation,
                        const std::vector<ArrayView>& rParts) {
    conduit::Node& r_field = rFields[rName];
    r_field["association"] = pAssociation;
    r_field["topology"] = "mesh";
    const std::size_t cols = rParts.front().Cols();
    const bool scalar = rParts.front().Shape().size() <= 1;
    if (scalar) {
        set_component(r_field["values"], rParts, 0);
        return;
    }
    static constexpr std::array<const char*, 3> axes{"x", "y", "z"};
    for (std::size_t c = 0; c < cols; ++c) {
        const std::string label = cols <= 3 ? axes[c] : "c" + std::to_string(c);
        set_component(r_field["values"][label], rParts, c);
    }
}

/** @brief A numeric node's values as `T`, whatever its stored type. */
inline std::vector<std::int64_t> int64_values(const conduit::Node& rNode) {
    conduit::Node tmp;
    rNode.to_int64_array(tmp);
    const auto n = static_cast<std::size_t>(tmp.dtype().number_of_elements());
    const conduit::int64* p_data = tmp.as_int64_ptr();
    return {p_data, p_data + n};
}

inline std::vector<double> float64_values(const conduit::Node& rNode) {
    conduit::Node tmp;
    rNode.to_float64_array(tmp);
    const auto n = static_cast<std::size_t>(tmp.dtype().number_of_elements());
    const conduit::float64* p_data = tmp.as_float64_ptr();
    return {p_data, p_data + n};
}

inline const conduit::Node& child_at(const conduit::Node& rNode, const std::string& rPath,
                                     const char* pWho) {
    if (!rNode.has_path(rPath))
        throw ReadError(std::string(pWho) + ": the node has no '" + rPath + "'");
    return rNode.fetch_existing(rPath);
}

/** @brief An NDArray of a field's values, kept in their stored kind. */
inline NDArray field_array(const conduit::Node& rValues, std::size_t Rows) {
    std::vector<const conduit::Node*> comps;
    if (rValues.dtype().is_object() || rValues.dtype().is_list()) {
        for (conduit::index_t i = 0; i < rValues.number_of_children(); ++i)
            comps.push_back(&rValues.child(i));
    } else {
        comps.push_back(&rValues);
    }
    const bool floating = comps.front()->dtype().is_floating_point();
    const std::size_t ncomp = comps.size();
    NDArray out = ncomp == 1 ? NDArray(floating ? DType::Float64 : DType::Int64, {Rows})
                             : NDArray(floating ? DType::Float64 : DType::Int64, {Rows, ncomp});
    for (std::size_t c = 0; c < ncomp; ++c) {
        if (static_cast<std::size_t>(comps[c]->dtype().number_of_elements()) != Rows)
            throw ReadError("from_blueprint: a field component has the wrong length");
        if (floating) {
            const auto values = float64_values(*comps[c]);
            for (std::size_t r = 0; r < Rows; ++r)
                out.As<double>()[r * ncomp + c] = values[r];
        } else {
            const auto values = int64_values(*comps[c]);
            for (std::size_t r = 0; r < Rows; ++r)
                out.As<std::int64_t>()[r * ncomp + c] = values[r];
        }
    }
    return out;
}

}  // namespace meshioplusplus::conduit_detail

namespace meshioplusplus {

/**
 * @brief Fill `rNode` with `rMesh` as one Mesh Blueprint domain.
 *
 * @param rMesh the mesh (any backend).
 * @param rNode the node to fill; existing children of the same paths are
 *        replaced.
 * @param pNotes when given, receives what had no Blueprint place and was
 *        dropped: blocks with no Blueprint shape (higher-order cells, polygons
 *        beside other cells), non-numeric or misaligned data, other field data
 *        and regions.
 * @return `rNode`, so `blueprint::mesh::verify(to_blueprint(m, n), info)` reads.
 */
inline conduit::Node& to_blueprint(const Mesh& rMesh, conduit::Node& rNode,
                                   std::vector<std::string>* pNotes = nullptr) {
    namespace cd = conduit_detail;
    std::vector<std::string> notes;
    const MeshView view(rMesh);

    // Coordinates, one float64 child per axis.
    static constexpr std::array<const char*, 3> axes{"x", "y", "z"};
    const std::size_t dim = std::min<std::size_t>(view.PointDim(), 3);
    const bool single = view.PointsDtype() == DType::Float32;
    for (std::size_t d = 0; d < dim; ++d) {
        std::vector<double> axis(view.NumPoints());
        if (single) {
            const auto pts = view.PointsAs<float>();
            for (std::size_t i = 0; i < axis.size(); ++i)
                axis[i] = static_cast<double>(pts(i, d));
        } else {
            axis = cd::column(view.Points(), d);
        }
        rNode["coordsets/coords/values"][axes[d]].set(axis);
    }
    rNode["coordsets/coords/type"] = "explicit";

    // Which blocks, and as which topology (the Python writer's plan).
    std::vector<std::size_t> fixed, polygons, polyhedra;
    for (std::size_t b = 0; b < view.NumCellBlocks(); ++b) {
        const CellBlockView block = view.Block(b);
        if (block.IsPolyhedron())
            polyhedra.push_back(b);
        else if (block.Type().starts_with("polygon"))
            polygons.push_back(b);
        else if (cd::shape_by_meshio(block.Type()) != nullptr)
            fixed.push_back(b);
        else
            notes.push_back("cell block " + std::to_string(b) + " ('" + block.Type() +
                            "') has no Blueprint shape; dropped");
    }
    std::vector<std::size_t> written;
    std::string kind;
    if (!polyhedra.empty() && fixed.empty() && polygons.empty()) {
        kind = "polyhedral";
        written = polyhedra;
    } else if (!polygons.empty() && fixed.empty() && polyhedra.empty()) {
        kind = "polygonal";
        written = polygons;
    } else {
        for (const auto& r_list : {polygons, polyhedra})
            for (std::size_t b : r_list)
                notes.push_back("cell block " + std::to_string(b) + " ('" + view.Block(b).Type() +
                                "') cannot share a topology with the other blocks; dropped");
        written = fixed;
        bool several = false;
        for (std::size_t b : fixed)
            several = several || view.Block(b).Type() != view.Block(fixed.front()).Type();
        kind = several ? "mixed" : "fixed";
    }

    conduit::Node& r_topo = rNode["topologies/mesh"];
    r_topo["type"] = "unstructured";
    r_topo["coordset"] = "coords";
    conduit::Node& r_elems = r_topo["elements"];
    if (kind == "fixed") {
        std::vector<std::int64_t> conn;
        for (std::size_t b : written) {
            const auto c = view.Block(b).Conn<std::int64_t>().Flat();
            conn.insert(conn.end(), c.begin(), c.end());
        }
        r_elems["shape"] = written.empty()
                               ? "point"
                               : cd::shape_by_meshio(view.Block(written[0]).Type())->mpBlueprint;
        r_elems["connectivity"].set(conn);
    } else if (kind == "mixed") {
        std::vector<std::int64_t> shapes, sizes, conn;
        std::vector<const cd::BlueprintShape*> used;
        for (std::size_t b : written) {
            const CellBlockView block = view.Block(b);
            const cd::BlueprintShape* p_shape = cd::shape_by_meshio(block.Type());
            if (std::find(used.begin(), used.end(), p_shape) == used.end())
                used.push_back(p_shape);
            const auto c = block.Conn<std::int64_t>();
            for (std::size_t r = 0; r < c.Rows(); ++r) {
                shapes.push_back(p_shape->mVtkId);
                sizes.push_back(static_cast<std::int64_t>(c.Cols()));
                const auto row = c.Row(r);
                conn.insert(conn.end(), row.begin(), row.end());
            }
        }
        r_elems["shape"] = "mixed";
        for (const cd::BlueprintShape* p_shape : used)
            // int32: Conduit's verify reads shape_map entries as int32.
            r_elems["shape_map"][p_shape->mpBlueprint].set(conduit::int32(p_shape->mVtkId));
        r_elems["shapes"].set(shapes);
        r_elems["sizes"].set(sizes);
        r_elems["offsets"].set(cd::offsets_of(sizes));
        r_elems["connectivity"].set(conn);
    } else if (kind == "polygonal") {
        std::vector<std::int64_t> sizes, conn;
        for (std::size_t b : written) {
            const CellBlockView block = view.Block(b);
            for (std::size_t c = 0; c < block.NumCells(); ++c) {
                const auto row = block.Row(c);
                sizes.push_back(static_cast<std::int64_t>(row.size()));
                conn.insert(conn.end(), row.begin(), row.end());
            }
        }
        r_elems["shape"] = "polygonal";
        r_elems["sizes"].set(sizes);
        r_elems["offsets"].set(cd::offsets_of(sizes));
        r_elems["connectivity"].set(conn);
    } else {
        std::vector<std::int64_t> cell_faces, cell_sizes, face_conn, face_sizes;
        std::int64_t next_face = 0;
        for (std::size_t b : written) {
            const CellBlockView block = view.Block(b);
            for (std::size_t c = 0; c < block.NumCells(); ++c) {
                const std::size_t nfaces = block.NumFaces(c);
                cell_sizes.push_back(static_cast<std::int64_t>(nfaces));
                for (std::size_t f = 0; f < nfaces; ++f) {
                    const auto face = block.Face(c, f);
                    face_sizes.push_back(static_cast<std::int64_t>(face.size()));
                    face_conn.insert(face_conn.end(), face.begin(), face.end());
                    cell_faces.push_back(next_face++);
                }
            }
        }
        r_elems["shape"] = "polyhedral";
        r_elems["connectivity"].set(cell_faces);
        r_elems["sizes"].set(cell_sizes);
        r_elems["offsets"].set(cd::offsets_of(cell_sizes));
        conduit::Node& r_sub = r_topo["subelements"];
        r_sub["shape"] = "polygonal";
        r_sub["connectivity"].set(face_conn);
        r_sub["sizes"].set(face_sizes);
        r_sub["offsets"].set(cd::offsets_of(face_sizes));
    }

    // Fields: point data per point, cell data stacked over the written blocks.
    for (const std::string& r_name : rMesh.PointDataNames()) {
        const ArrayView values = view.PointData(r_name);
        if (!cd::is_numeric(values.Dtype()) || values.Rows() != view.NumPoints()) {
            notes.push_back("point_data '" + r_name + "' is not numeric per point; dropped");
            continue;
        }
        cd::write_field(rNode["fields"], r_name, "vertex", {values});
    }
    for (const std::string& r_name : rMesh.CellDataNames()) {
        std::vector<ArrayView> parts;
        bool ok = !written.empty() && rMesh.CellDataNumBlocks(r_name) == view.NumCellBlocks();
        for (std::size_t i = 0; ok && i < written.size(); ++i) {
            const std::size_t b = written[i];
            const ArrayView part = view.CellData(r_name, b);
            ok = cd::is_numeric(part.Dtype()) && part.Rows() == view.Block(b).NumCells() &&
                 (parts.empty() ||
                  (part.Dtype() == parts.front().Dtype() && part.Cols() == parts.front().Cols() &&
                   part.Shape().size() == parts.front().Shape().size()));
            parts.push_back(part);
        }
        if (!ok) {
            notes.push_back("cell_data '" + r_name +
                            "' is not numeric on every written block; dropped");
            continue;
        }
        cd::write_field(rNode["fields"], r_name, "element", parts);
    }

    std::size_t other_fields = 0;
    for (const std::string& r_name : rMesh.FieldDataNames()) {
        if (r_name == "meshio:time" && rMesh.FieldData(r_name).Size() > 0) {
            rNode["state/time"].set(ArrayView(rMesh.FieldData(r_name)).As<double>()(0, 0));
        } else {
            ++other_fields;
        }
    }
    if (other_fields > 0)
        notes.push_back(std::to_string(other_fields) +
                        " field_data entr(ies) have no Blueprint place; dropped");
    if (rMesh.NumRegions() > 0)
        notes.push_back(std::to_string(rMesh.NumRegions()) +
                        " region(s) have no Blueprint place; dropped");
    if (pNotes != nullptr)
        *pNotes = std::move(notes);
    return rNode;
}

/**
 * @brief The mesh one Mesh Blueprint domain holds.
 *
 * @param rNode a domain (it has `coordsets`), or a multi-domain node whose
 *        `Domain`-th child is read.
 * @param rTopology the topology to read; empty for the first.
 * @param Domain which child of a multi-domain node.
 * @throws ReadError on a malformed node; Unsupported on a coordset or topology
 *         type other than explicit / unstructured.
 */
inline Mesh from_blueprint(const conduit::Node& rNode, const std::string& rTopology = "",
                           conduit::index_t Domain = 0) {
    namespace cd = conduit_detail;
    const char* p_who = "from_blueprint";
    const conduit::Node* p_dom = &rNode;
    if (!rNode.has_path("coordsets")) {
        if (Domain < 0 || Domain >= rNode.number_of_children())
            throw ReadError("from_blueprint: no domain " + std::to_string(Domain));
        p_dom = &rNode.child(Domain);
    }
    const conduit::Node& r_dom = *p_dom;
    const conduit::Node& r_topos = cd::child_at(r_dom, "topologies", p_who);
    if (r_topos.number_of_children() == 0)
        throw ReadError("from_blueprint: the node has no topology");
    const std::string topo_name = rTopology.empty() ? r_topos.child(0).name() : rTopology;
    const conduit::Node& r_topo = cd::child_at(r_topos, topo_name, p_who);
    const std::string topo_type = cd::child_at(r_topo, "type", p_who).as_string();
    if (topo_type != "unstructured")
        throw Unsupported("from_blueprint: a '" + topo_type +
                          "' topology (the Python from_conduit reads it)");
    const std::string coordset = cd::child_at(r_topo, "coordset", p_who).as_string();
    const conduit::Node& r_coords = cd::child_at(r_dom, "coordsets/" + coordset, p_who);
    const std::string coord_type = cd::child_at(r_coords, "type", p_who).as_string();
    if (coord_type != "explicit")
        throw Unsupported("from_blueprint: a '" + coord_type +
                          "' coordset (the Python from_conduit reads it)");

    // Points: x, y, z as present.
    const conduit::Node& r_values = cd::child_at(r_coords, "values", p_who);
    std::vector<std::vector<double>> axes;
    for (const char* p_axis : {"x", "y", "z"})
        if (r_values.has_child(p_axis))
            axes.push_back(cd::float64_values(r_values[p_axis]));
    if (axes.empty())
        throw ReadError("from_blueprint: the coordset has no x, y or z values");
    const std::size_t npoints = axes.front().size();
    for (const auto& r_axis : axes)
        if (r_axis.size() != npoints)
            throw ReadError("from_blueprint: the coordset's axes differ in length");
    Mesh mesh;
    NDArray points(DType::Float64, {npoints, axes.size()});
    for (std::size_t i = 0; i < npoints; ++i)
        for (std::size_t d = 0; d < axes.size(); ++d)
            points.As<double>()[i * axes.size() + d] = axes[d][i];
    mesh.AssignPoints(std::move(points));

    const auto check_ids = [npoints](const std::vector<std::int64_t>& rIds) {
        for (std::int64_t id : rIds)
            if (id < 0 || static_cast<std::size_t>(id) >= npoints)
                throw ReadError("from_blueprint: a connectivity entry is out of range");
    };
    const conduit::Node& r_elems = cd::child_at(r_topo, "elements", p_who);
    const std::string shape = cd::child_at(r_elems, "shape", p_who).as_string();
    const auto conn = cd::int64_values(cd::child_at(r_elems, "connectivity", p_who));
    // The cell order of the element fields: one entry per Blueprint element,
    // pointing at (block, row) of the mesh being built.
    std::size_t nelems = 0;
    // For `mixed`, elements are regrouped into one block per shape; `perm[e]`
    // is element e's position in the block-major order of the new mesh.
    std::vector<std::size_t> perm;
    if (const cd::BlueprintShape* p_shape = cd::shape_by_blueprint(shape)) {
        check_ids(conn);
        if (conn.size() % p_shape->mNodes != 0)
            throw ReadError("from_blueprint: the connectivity is not whole '" + shape + "' cells");
        nelems = conn.size() / p_shape->mNodes;
        NDArray block(DType::Int64, {nelems, p_shape->mNodes});
        std::copy(conn.begin(), conn.end(), block.As<std::int64_t>());
        mesh.AddCellBlock(p_shape->mpMeshio, std::move(block));
    } else if (shape == "mixed") {
        check_ids(conn);
        const conduit::Node& r_map = cd::child_at(r_elems, "shape_map", p_who);
        std::vector<std::pair<std::int64_t, const cd::BlueprintShape*>> by_id;
        for (conduit::index_t i = 0; i < r_map.number_of_children(); ++i) {
            const cd::BlueprintShape* p_s = cd::shape_by_blueprint(r_map.child(i).name());
            if (p_s == nullptr)
                throw Unsupported("from_blueprint: a mixed topology with a '" +
                                  r_map.child(i).name() + "' shape");
            by_id.emplace_back(cd::int64_values(r_map.child(i)).at(0), p_s);
        }
        const auto shapes = cd::int64_values(cd::child_at(r_elems, "shapes", p_who));
        const auto offsets = cd::int64_values(cd::child_at(r_elems, "offsets", p_who));
        if (offsets.size() != shapes.size())
            throw ReadError("from_blueprint: shapes and offsets differ in length");
        nelems = shapes.size();
        std::vector<const cd::BlueprintShape*> order;
        std::vector<const cd::BlueprintShape*> of(nelems);
        for (std::size_t e = 0; e < nelems; ++e) {
            auto it = std::find_if(by_id.begin(), by_id.end(),
                                   [&](const auto& rEntry) { return rEntry.first == shapes[e]; });
            if (it == by_id.end())
                throw ReadError("from_blueprint: a shape id not in the shape_map");
            of[e] = it->second;
            if (std::find(order.begin(), order.end(), of[e]) == order.end())
                order.push_back(of[e]);
        }
        perm.assign(nelems, 0);
        std::size_t emitted = 0;
        for (const cd::BlueprintShape* p_s : order) {
            std::vector<std::int64_t> rows;
            for (std::size_t e = 0; e < nelems; ++e) {
                if (of[e] != p_s)
                    continue;
                const auto at = static_cast<std::size_t>(offsets[e]);
                if (offsets[e] < 0 || at + p_s->mNodes > conn.size())
                    throw ReadError("from_blueprint: an element runs past the connectivity");
                rows.insert(rows.end(), conn.begin() + static_cast<std::ptrdiff_t>(at),
                            conn.begin() + static_cast<std::ptrdiff_t>(at + p_s->mNodes));
                perm[e] = emitted++;
            }
            const std::size_t n = rows.size() / p_s->mNodes;
            NDArray block(DType::Int64, {n, p_s->mNodes});
            std::copy(rows.begin(), rows.end(), block.As<std::int64_t>());
            mesh.AddCellBlock(p_s->mpMeshio, std::move(block));
        }
    } else if (shape == "polygonal") {
        check_ids(conn);
        const auto sizes = cd::int64_values(cd::child_at(r_elems, "sizes", p_who));
        std::vector<std::int64_t> offsets{0};
        for (std::int64_t s : sizes) {
            if (s < 3)
                throw ReadError("from_blueprint: a polygon with fewer than 3 points");
            offsets.push_back(offsets.back() + s);
        }
        if (static_cast<std::size_t>(offsets.back()) != conn.size())
            throw ReadError("from_blueprint: polygon sizes do not sum to the connectivity");
        nelems = sizes.size();
        mesh.AddPolygonBlock("polygon", conn, std::move(offsets));
    } else if (shape == "polyhedral") {
        const conduit::Node& r_sub = cd::child_at(r_topo, "subelements", p_who);
        const auto face_conn = cd::int64_values(cd::child_at(r_sub, "connectivity", p_who));
        const auto face_sizes = cd::int64_values(cd::child_at(r_sub, "sizes", p_who));
        const auto face_offsets = r_sub.has_child("offsets") ? cd::int64_values(r_sub["offsets"])
                                                             : cd::offsets_of(face_sizes);
        const auto cell_sizes = cd::int64_values(cd::child_at(r_elems, "sizes", p_who));
        const auto cell_offsets = r_elems.has_child("offsets")
                                      ? cd::int64_values(r_elems["offsets"])
                                      : cd::offsets_of(cell_sizes);
        check_ids(face_conn);
        // CSR: face rows into `flat` (`face_starts`), then each cell's faces.
        std::vector<std::int64_t> flat, face_starts{0}, cell_faces{0};
        for (std::size_t c = 0; c < cell_sizes.size(); ++c) {
            for (std::int64_t k = 0; k < cell_sizes[c]; ++k) {
                const auto at = static_cast<std::size_t>(cell_offsets[c] + k);
                if (at >= conn.size())
                    throw ReadError("from_blueprint: a cell runs past its face list");
                const std::int64_t f = conn[at];
                if (f < 0 || static_cast<std::size_t>(f) >= face_sizes.size())
                    throw ReadError("from_blueprint: a face index is out of range");
                const auto first = static_cast<std::size_t>(face_offsets[f]);
                const auto n = static_cast<std::size_t>(face_sizes[f]);
                if (first + n > face_conn.size())
                    throw ReadError("from_blueprint: a face runs past the connectivity");
                flat.insert(flat.end(), face_conn.begin() + static_cast<std::ptrdiff_t>(first),
                            face_conn.begin() + static_cast<std::ptrdiff_t>(first + n));
                face_starts.push_back(static_cast<std::int64_t>(flat.size()));
            }
            cell_faces.push_back(static_cast<std::int64_t>(face_starts.size() - 1));
        }
        nelems = cell_sizes.size();
        mesh.AddPolyhedronBlock("polyhedron", std::move(flat), std::move(face_starts),
                                std::move(cell_faces));
    } else {
        throw Unsupported("from_blueprint: a '" + shape + "' element shape");
    }

    // Fields of this topology.
    if (r_dom.has_child("fields")) {
        const conduit::Node& r_fields = r_dom["fields"];
        for (conduit::index_t i = 0; i < r_fields.number_of_children(); ++i) {
            const conduit::Node& r_field = r_fields.child(i);
            if (r_field.has_child("topology") && r_field["topology"].as_string() != topo_name)
                continue;
            if (!r_field.has_child("association") || !r_field.has_child("values"))
                continue;
            const std::string association = r_field["association"].as_string();
            if (association == "vertex") {
                mesh.AddPointData(r_field.name(), cd::field_array(r_field["values"], npoints));
            } else if (association == "element") {
                NDArray values = cd::field_array(r_field["values"], nelems);
                if (perm.empty()) {
                    std::vector<NDArray> blocks;
                    blocks.push_back(std::move(values));
                    mesh.AddCellData(r_field.name(), std::move(blocks));
                    continue;
                }
                // Regroup the element values the way the mixed cells were.
                const std::size_t width = nelems == 0 ? 1 : values.Size() / nelems;
                const bool floating = values.Dtype() == DType::Float64;
                std::vector<NDArray> blocks;
                std::size_t start = 0;
                for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b) {
                    const std::size_t n = mesh.Cells(b).NumCells();
                    NDArray block = width == 1 ? NDArray(values.Dtype(), {n})
                                               : NDArray(values.Dtype(), {n, width});
                    for (std::size_t e = 0; e < nelems; ++e) {
                        if (perm[e] < start || perm[e] >= start + n)
                            continue;
                        const std::size_t row = perm[e] - start;
                        for (std::size_t k = 0; k < width; ++k) {
                            if (floating)
                                block.As<double>()[row * width + k] =
                                    values.As<double>()[e * width + k];
                            else
                                block.As<std::int64_t>()[row * width + k] =
                                    values.As<std::int64_t>()[e * width + k];
                        }
                    }
                    blocks.push_back(std::move(block));
                    start += n;
                }
                mesh.AddCellData(r_field.name(), std::move(blocks));
            }
        }
    }
    if (r_dom.has_path("state/time")) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = r_dom["state/time"].to_float64();
        mesh.AddFieldData("meshio:time", std::move(time));
    }
    return mesh;
}

}  // namespace meshioplusplus

#endif  // __has_include(<conduit.hpp>)
