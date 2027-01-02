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
 * @file mesh_view.hpp
 * @brief Views, not copies (roadmap 11.2), and concepts for user meshes
 *        (roadmap 11.3). Header-only.
 *
 * `MeshView` hands a mesh's points, connectivity and data back as non-owning,
 * typed two-dimensional views, built from any backend through the uniform mesh
 * API (`Points()`, `Cells(i)`, `CellView::Conn()`, `PointData(name)`), so a
 * solver-shaped loop reads the buffers the mesh already holds: no copy and no
 * backend member.
 *
 *     const MeshView view(mesh);
 *     const Strided2D<double> pts = view.Points();          // n x dim
 *     for (const CellBlockView block : view.Blocks()) {
 *         const Strided2D<std::int64_t> conn = block.Conn<std::int64_t>();
 *         for (std::size_t c = 0; c < conn.Rows(); ++c)
 *             for (const std::int64_t node : conn.Row(c)) use(pts(node, 0));
 *     }
 *
 * **Lifetime.** As the C API's borrowed getters: a view is valid until the mesh
 * it was built from is mutated or destroyed.
 *
 * **Element types.** A view is typed, and asking for the wrong type is an
 * `Unsupported` naming both, never a silent conversion. NATIVE and KRATOS store
 * points as `double` and connectivity as `std::int64_t`; MESHIO keeps what it
 * was given (a `float` point array stays one), so check `Dtype()` first, or
 * ask with `PointsAs<float>()`, when the mesh came from a file.
 *
 * `std::mdspan` (C++23) is offered where the standard library has it
 * (`Strided2D::AsMdspan()`, under `__cpp_lib_mdspan`); `Strided2D` is the same
 * view without it, so code written against `Strided2D` works on every
 * toolchain this library builds with.
 *
 * **User meshes.** `MeshLike` names what a write needs from a type, so an
 * application's own mesh class can be written by `write(path, mesh)` without
 * converting it first: the points and connectivity are wrapped as `NDArray`
 * views (`NDArray::MakeView`; NATIVE and KRATOS copy once, as for any view),
 * and every registered writer runs on them unchanged. `MeshView` satisfies
 * `MeshLike` itself, so a mesh of any backend whose points are `double` and
 * whose connectivity is `std::int64_t` (always on NATIVE and KRATOS) does too.
 */

// System includes
#include <array>  // IWYU pragma: keep (AsMdspan, under __cpp_lib_mdspan)
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <type_traits>
#include <vector>
#if __has_include(<version>)
#include <version>  // IWYU pragma: keep (__cpp_lib_mdspan)
#endif
#if defined(__cpp_lib_mdspan)
#include <mdspan>
#endif

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh.hpp"  // IWYU pragma: export
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/registry.hpp"  // IWYU pragma: keep (write)
#include "meshioplusplus/write_options.hpp"

namespace meshioplusplus {

/** @brief The `DType` of a C++ element type; `false` for any other type. */
template <class T>
inline constexpr bool kHasDtype =
    std::is_same_v<T, float> || std::is_same_v<T, double> || std::is_same_v<T, std::int8_t> ||
    std::is_same_v<T, std::int16_t> || std::is_same_v<T, std::int32_t> ||
    std::is_same_v<T, std::int64_t> || std::is_same_v<T, std::uint8_t> ||
    std::is_same_v<T, std::uint16_t> || std::is_same_v<T, std::uint32_t> ||
    std::is_same_v<T, std::uint64_t>;

/** @brief The `DType` that stores a `T`. */
template <class T>
constexpr DType dtype_of() {
    static_assert(kHasDtype<T>, "no DType stores this element type");
    if constexpr (std::is_same_v<T, float>)
        return DType::Float32;
    else if constexpr (std::is_same_v<T, double>)
        return DType::Float64;
    else if constexpr (std::is_same_v<T, std::int8_t>)
        return DType::Int8;
    else if constexpr (std::is_same_v<T, std::int16_t>)
        return DType::Int16;
    else if constexpr (std::is_same_v<T, std::int32_t>)
        return DType::Int32;
    else if constexpr (std::is_same_v<T, std::int64_t>)
        return DType::Int64;
    else if constexpr (std::is_same_v<T, std::uint8_t>)
        return DType::UInt8;
    else if constexpr (std::is_same_v<T, std::uint16_t>)
        return DType::UInt16;
    else if constexpr (std::is_same_v<T, std::uint32_t>)
        return DType::UInt32;
    else
        return DType::UInt64;
}

/**
 * @brief A non-owning, row-major, two-dimensional view: `Rows()` rows of
 *        `Cols()` elements, row `i` starting `i * RowStride()` elements in.
 */
template <class T>
class Strided2D {
public:
    Strided2D() = default;
    Strided2D(const T* pData, std::size_t Rows, std::size_t Cols, std::size_t RowStride)
        : mpData(pData), mRows(Rows), mCols(Cols), mRowStride(RowStride) {}

    std::size_t Rows() const noexcept { return mRows; }
    std::size_t Cols() const noexcept { return mCols; }
    std::size_t RowStride() const noexcept { return mRowStride; }
    bool Empty() const noexcept { return mRows == 0 || mCols == 0; }
    const T* Data() const noexcept { return mpData; }

    /** @brief Element `(Row, Col)`; unchecked. */
    const T& operator()(std::size_t Row, std::size_t Col) const noexcept {
        return mpData[Row * mRowStride + Col];
    }

    /** @brief Row @p Row as a span of `Cols()` elements; unchecked. */
    std::span<const T> Row(std::size_t Row) const noexcept {
        return std::span<const T>(mpData + Row * mRowStride, mCols);
    }

    /**
     * @brief Every element as one span, when the rows are packed
     *        (`RowStride() == Cols()`, always the case for a mesh's arrays).
     */
    std::span<const T> Flat() const noexcept {
        return std::span<const T>(mpData, mRowStride == mCols ? mRows * mCols : 0);
    }

#if defined(__cpp_lib_mdspan)
    /** @brief The same view as a `std::mdspan` (C++23 standard libraries only). */
    auto AsMdspan() const {
        using Extents = std::dextents<std::size_t, 2>;
        const std::array<std::size_t, 2> strides{mRowStride, 1};
        return std::mdspan<const T, Extents, std::layout_stride>(
            mpData, std::layout_stride::mapping<Extents>(Extents(mRows, mCols), strides));
    }
#endif

private:
    const T* mpData = nullptr;
    std::size_t mRows = 0;
    std::size_t mCols = 0;
    std::size_t mRowStride = 0;
};

/**
 * @brief A dtype-erased view of one `NDArray`, typed on request.
 *
 * A rank-1 array reads as `n x 1`, a rank-0 one as `1 x 1`, and higher ranks
 * fold their trailing dimensions into the columns (a `(n, 3, 3)` tensor field is
 * `n x 9`).
 */
class ArrayView {
public:
    ArrayView() = default;
    explicit ArrayView(const NDArray& rArray) : mpArray(&rArray) {}

    bool Valid() const noexcept { return mpArray != nullptr; }
    DType Dtype() const { return mpArray->Dtype(); }
    const std::vector<std::size_t>& Shape() const { return mpArray->Shape(); }
    std::size_t Rows() const {
        const auto& shape = mpArray->Shape();
        return shape.empty() ? (mpArray->Data() ? 1 : 0) : shape[0];
    }
    std::size_t Cols() const {
        const auto& shape = mpArray->Shape();
        std::size_t cols = 1;
        for (std::size_t i = 1; i < shape.size(); ++i)
            cols *= shape[i];
        return shape.empty() ? (mpArray->Data() ? 1 : 0) : cols;
    }

    /** @brief Whether the elements are `T`s. */
    template <class T>
    bool Is() const {
        return mpArray && mpArray->Dtype() == dtype_of<T>();
    }

    /**
     * @brief The elements as `T`s, with no copy.
     * @throws Unsupported naming both types when the array does not hold `T`s.
     */
    template <class T>
    Strided2D<T> As() const {
        if (!mpArray)
            return {};
        if (!Is<T>())
            throw Unsupported(std::string("meshio++: MeshView: the array holds ") +
                              dtype_numpy_str(mpArray->Dtype()) + ", not " +
                              dtype_numpy_str(dtype_of<T>()));
        const std::size_t cols = Cols();
        return Strided2D<T>(mpArray->template As<T>(), Rows(), cols, cols);
    }

private:
    const NDArray* mpArray = nullptr;
};

/**
 * @brief One cell block of a `MeshView`: its type, its size and its
 *        connectivity as a view (rectangular blocks) or by row (ragged ones).
 */
class CellBlockView {
public:
    explicit CellBlockView(Mesh::CellView Cells) : mCells(Cells) {}

    const std::string& Type() const { return mCells.Type(); }
    CellType TypeId() const { return cell_type_from_name(mCells.Type()); }
    std::size_t NumCells() const { return mCells.NumCells(); }
    /** @brief Nodes per cell; 0 for a ragged (polygon or polyhedron) block. */
    std::size_t NodesPerCell() const { return mCells.NodesPerCell(); }
    bool IsRagged() const { return mCells.IsRagged(); }
    bool IsPolyhedron() const { return mCells.IsPolyhedron(); }

    /** @brief The connectivity's element type (rectangular blocks). */
    DType ConnDtype() const { return mCells.Conn().Dtype(); }

    /**
     * @brief The `NumCells() x NodesPerCell()` connectivity, with no copy.
     * @throws Unsupported for a ragged block (read it with `Row`/`Face`), or
     *         when the connectivity does not hold `T`s.
     */
    template <class T = std::int64_t>
    Strided2D<T> Conn() const {
        if (mCells.IsRagged())
            throw Unsupported("meshio++: MeshView: block '" + mCells.Type() +
                              "' is ragged; read it with Row() or Face()");
        return ArrayView(mCells.Conn()).template As<T>();
    }

    /** @brief The node ids of polygon cell @p Cell (ragged blocks). */
    std::span<const std::int64_t> Row(std::size_t Cell) const {
        return {mCells.Row(Cell), mCells.RowSize(Cell)};
    }
    /** @brief The number of faces of polyhedron cell @p Cell. */
    std::size_t NumFaces(std::size_t Cell) const { return mCells.NumFaces(Cell); }
    /** @brief The node ids of face @p Face of polyhedron cell @p Cell. */
    std::span<const std::int64_t> Face(std::size_t Cell, std::size_t Face) const {
        const auto face = mCells.Face(Cell, Face);
        return {face.first, face.second};
    }

private:
    Mesh::CellView mCells;
};

/**
 * @brief A non-owning view of a whole mesh, valid until the mesh is mutated.
 *
 * Cheap to build (it stores a pointer); every accessor goes through the
 * uniform mesh API, so it reads the same on MESHIO, NATIVE and KRATOS.
 */
class MeshView {
public:
    explicit MeshView(const Mesh& rMesh) : mpMesh(&rMesh) {}

    const Mesh& Source() const noexcept { return *mpMesh; }

    std::size_t NumPoints() const { return mpMesh->NumPoints(); }
    std::size_t PointDim() const { return mpMesh->PointDim(); }
    DType PointsDtype() const { return mpMesh->Points().Dtype(); }

    /** @brief The `NumPoints() x PointDim()` coordinates as `double`s.
     *  @throws Unsupported when the points are stored as another type. */
    Strided2D<double> Points() const { return PointsAs<double>(); }

    /** @brief The coordinates as `T`s (`float` for a MESHIO mesh read as such). */
    template <class T>
    Strided2D<T> PointsAs() const {
        return ArrayView(mpMesh->Points()).template As<T>();
    }

    std::size_t NumCellBlocks() const { return mpMesh->NumCellBlocks(); }
    CellBlockView Block(std::size_t Index) const { return CellBlockView(mpMesh->Cells(Index)); }

    /** @brief Every block, for a range-for. */
    std::vector<CellBlockView> Blocks() const {
        std::vector<CellBlockView> out;
        out.reserve(NumCellBlocks());
        for (std::size_t i = 0; i < NumCellBlocks(); ++i)
            out.push_back(Block(i));
        return out;
    }

    /** @brief Point data @p rName. @throws std::out_of_range when absent. */
    ArrayView PointData(const std::string& rName) const {
        return ArrayView(mpMesh->PointData(rName));
    }
    /** @brief Cell data @p rName of block @p Block. */
    ArrayView CellData(const std::string& rName, std::size_t Block) const {
        return ArrayView(mpMesh->CellData(rName, Block));
    }
    /** @brief Field data @p rName. */
    ArrayView FieldData(const std::string& rName) const {
        return ArrayView(mpMesh->FieldData(rName));
    }

    /// @name MeshLike
    /// What `write` needs; the pointers throw `Unsupported` for a ragged block
    /// or a point or connectivity type other than `double` / `std::int64_t`.
    /// @{
    const double* PointsData() const { return Points().Data(); }
    std::string CellBlockType(std::size_t Index) const { return Block(Index).Type(); }
    std::size_t NumCells(std::size_t Index) const { return Block(Index).NumCells(); }
    std::size_t NodesPerCell(std::size_t Index) const { return Block(Index).NodesPerCell(); }
    const std::int64_t* ConnectivityData(std::size_t Index) const {
        return Block(Index).Conn<std::int64_t>().Data();
    }
    /// @}

private:
    const Mesh* mpMesh;
};

/**
 * @brief What a type needs to be written by `write`: its points as packed,
 *        row-major `double`s and each cell block's connectivity as packed,
 *        row-major `std::int64_t`s, 0-based.
 *
 * Members, all `const`:
 *  - `NumPoints()`, `PointDim()` (2 or 3), `PointsData()` -> `const double*`
 *    (`NumPoints() * PointDim()` values);
 *  - `NumCellBlocks()`, and per block `i`: `CellBlockType(i)` (a meshio cell
 *    type name such as `"tetra"`), `NumCells(i)`, `NodesPerCell(i)`,
 *    `ConnectivityData(i)` -> `const std::int64_t*`
 *    (`NumCells(i) * NodesPerCell(i)` ids).
 *
 * Point, cell and field data, regions and ragged blocks are not part of it: a
 * type that has them converts to a `Mesh` instead.
 */
template <class M>
concept MeshLike = requires(const M& rMesh, std::size_t Index) {
    { rMesh.NumPoints() } -> std::convertible_to<std::size_t>;
    { rMesh.PointDim() } -> std::convertible_to<std::size_t>;
    { rMesh.PointsData() } -> std::convertible_to<const double*>;
    { rMesh.NumCellBlocks() } -> std::convertible_to<std::size_t>;
    { rMesh.CellBlockType(Index) } -> std::convertible_to<std::string>;
    { rMesh.NumCells(Index) } -> std::convertible_to<std::size_t>;
    { rMesh.NodesPerCell(Index) } -> std::convertible_to<std::size_t>;
    { rMesh.ConnectivityData(Index) } -> std::convertible_to<const std::int64_t*>;
};

/**
 * @brief Wrap a `MeshLike` as a `Mesh` over its buffers.
 *
 * On MESHIO (the default backend, and the Python build's) the points and
 * connectivity are `NDArray` views of the caller's memory: no copy. NATIVE and
 * KRATOS store owned canonical arrays, so they copy once on the way in, as
 * they do for every view handed to `AssignPoints`/`AddCellBlock`.
 *
 * The result borrows: keep @p rMesh alive and unchanged while it is used.
 */
template <MeshLike M>
Mesh mesh_from_mesh_like(const M& rMesh) {
    Mesh out;
    const auto as_bytes = [](const auto* pData) {
        // NDArray::MakeView takes a mutable pointer; the writers only read it.
        return reinterpret_cast<std::byte*>(
            const_cast<std::remove_const_t<std::remove_pointer_t<decltype(pData)>>*>(pData));
    };
    const std::size_t n = static_cast<std::size_t>(rMesh.NumPoints());
    const std::size_t dim = static_cast<std::size_t>(rMesh.PointDim());
    out.AssignPoints(NDArray::MakeView(DType::Float64, {n, dim},
                                       as_bytes(static_cast<const double*>(rMesh.PointsData()))));
    const std::size_t blocks = static_cast<std::size_t>(rMesh.NumCellBlocks());
    for (std::size_t i = 0; i < blocks; ++i) {
        const std::size_t cells = static_cast<std::size_t>(rMesh.NumCells(i));
        const std::size_t npc = static_cast<std::size_t>(rMesh.NodesPerCell(i));
        out.AddCellBlock(
            std::string(rMesh.CellBlockType(i)),
            NDArray::MakeView(
                DType::Int64, {cells, npc},
                as_bytes(static_cast<const std::int64_t*>(rMesh.ConnectivityData(i)))));
    }
    return out;
}

/**
 * @brief Write a `MeshLike` to @p rPath without converting it first: the same
 *        writers as `registry_write_ex`, on views of its buffers.
 * @param rFormat empty resolves from the extension, as `registry_write_ex` does.
 * @throws WriteError (and whatever `registry_write_ex` throws) on failure.
 */
template <MeshLike M>
void write(const std::string& rPath, const M& rMesh, const std::string& rFormat = {},
           const WriteOptions& rOptions = {}) {
    registry_write_ex(rPath, mesh_from_mesh_like(rMesh), rFormat, rOptions);
}

}  // namespace meshioplusplus
