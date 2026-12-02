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
// ASTM E2807 E57 terrestrial LiDAR point clouds (.e57). See formats/e57.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#ifdef MESHIOPLUSPLUS_HAS_E57
#include <E57SimpleReader.h>
#include <E57SimpleWriter.h>
#endif

// Project includes
#include "meshioplusplus/formats/e57.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

#ifdef MESHIOPLUSPLUS_HAS_E57
namespace {

std::array<double, 3> e57_apply_pose(double X, double Y, double Z,
                                     const e57::RigidBodyTransform& rP) {
    const double qw = rP.rotation.w;
    const double qx = rP.rotation.x;
    const double qy = rP.rotation.y;
    const double qz = rP.rotation.z;
    const double r00 = 1.0 - 2.0 * (qy * qy + qz * qz);
    const double r01 = 2.0 * (qx * qy - qz * qw);
    const double r02 = 2.0 * (qx * qz + qy * qw);
    const double r10 = 2.0 * (qx * qy + qz * qw);
    const double r11 = 1.0 - 2.0 * (qx * qx + qz * qz);
    const double r12 = 2.0 * (qy * qz - qx * qw);
    const double r20 = 2.0 * (qx * qz - qy * qw);
    const double r21 = 2.0 * (qy * qz + qx * qw);
    const double r22 = 1.0 - 2.0 * (qx * qx + qy * qy);
    return {r00 * X + r01 * Y + r02 * Z + rP.translation.x,
            r10 * X + r11 * Y + r12 * Z + rP.translation.y,
            r20 * X + r21 * Y + r22 * Z + rP.translation.z};
}

}  // namespace
#endif

Mesh read_e57(const std::string& rPath, const E57ReadOptions& rE57Options,
              const ReadOptions& rOptions) {
#ifdef MESHIOPLUSPLUS_HAS_E57
    try {
        e57::Reader reader(rPath);
        if (!reader.IsOpen())
            throw ReadError("meshio++: e57: cannot open '" + rPath + "'");
        const int scan_count = reader.GetData3DCount();
        if (scan_count <= 0)
            throw ReadError("meshio++: e57: '" + rPath + "' contains no data3D scans");
        int first = 0, last = scan_count;
        if (rE57Options.mScan >= 0) {
            if (rE57Options.mScan >= scan_count)
                throw ReadError("meshio++: e57: scan index " + std::to_string(rE57Options.mScan) +
                                " out of range (" + std::to_string(scan_count) + " scans)");
            first = rE57Options.mScan;
            last = first + 1;
        }

        std::vector<double> all_xyz;
        std::vector<std::pair<std::size_t, std::size_t>> scan_ranges;
        std::vector<double> all_int;
        std::vector<std::uint16_t> all_r, all_g, all_b;
        bool any_int = false, any_rgb = false;

        for (int s = first; s < last; ++s) {
            e57::Data3D hdr;
            reader.ReadData3D(s, hdr);
            int64_t n_rows = 0, n_cols = 0, n_pts = 0, n_groups = 0, n_count = 0;
            bool col_idx = false;
            reader.GetData3DSizes(s, n_rows, n_cols, n_pts, n_groups, n_count, col_idx);
            const std::size_t np = static_cast<std::size_t>(std::max<int64_t>(0, n_pts));
            if (np == 0)
                continue;

            e57::Data3DPointsDouble data(hdr);
            auto dreader = reader.SetUpData3DPointsData(s, np, data);
            const std::size_t got = static_cast<std::size_t>(dreader.read());
            dreader.close();

            const std::size_t base = all_xyz.size() / 3;
            all_xyz.reserve((base + got) * 3);
            const bool has_i = hdr.pointFields.intensityField && data.intensity != nullptr;
            const bool has_c = hdr.pointFields.colorRedField && hdr.pointFields.colorGreenField &&
                               hdr.pointFields.colorBlueField && data.colorRed != nullptr &&
                               data.colorGreen != nullptr && data.colorBlue != nullptr;
            if (has_i && !any_int) {
                any_int = true;
                all_int.assign(base, std::numeric_limits<double>::quiet_NaN());
            }
            if (has_c && !any_rgb) {
                any_rgb = true;
                all_r.assign(base, 0);
                all_g.assign(base, 0);
                all_b.assign(base, 0);
            }

            for (std::size_t i = 0; i < got; ++i) {
                double x = data.cartesianX ? data.cartesianX[i] : 0.0;
                double y = data.cartesianY ? data.cartesianY[i] : 0.0;
                double z = data.cartesianZ ? data.cartesianZ[i] : 0.0;
                if (rE57Options.mApplyPose) {
                    const auto t = e57_apply_pose(x, y, z, hdr.pose);
                    x = t[0];
                    y = t[1];
                    z = t[2];
                }
                all_xyz.push_back(x);
                all_xyz.push_back(y);
                all_xyz.push_back(z);
                if (any_int)
                    all_int.push_back(has_i ? data.intensity[i]
                                            : std::numeric_limits<double>::quiet_NaN());
                if (any_rgb) {
                    all_r.push_back(has_c ? data.colorRed[i] : 0);
                    all_g.push_back(has_c ? data.colorGreen[i] : 0);
                    all_b.push_back(has_c ? data.colorBlue[i] : 0);
                }
            }
            scan_ranges.emplace_back(base, got);
        }

        Mesh mesh;
        const std::size_t total = all_xyz.size() / 3;
        NDArray pts(DType::Float64, {total, 3});
        if (!all_xyz.empty())
            std::memcpy(pts.Data(), all_xyz.data(), all_xyz.size() * sizeof(double));
        mesh.AssignPoints(std::move(pts));
        for (const auto& [base, count] : scan_ranges) {
            NDArray conn(DType::Int64, {count, 1});
            auto* cp = conn.As<std::int64_t>();
            for (std::size_t i = 0; i < count; ++i)
                cp[i] = static_cast<std::int64_t>(base + i);
            mesh.AddCellBlock("vertex", std::move(conn));
        }
        NDArray sc(DType::Int64, {1});
        sc.As<std::int64_t>()[0] = scan_count;
        mesh.AddFieldData("e57:scan_count", std::move(sc));
        if (rOptions.WantsAnyData()) {
            if (any_int && rOptions.WantsArray("intensity")) {
                NDArray arr(DType::Float64, {total});
                std::memcpy(arr.Data(), all_int.data(), total * sizeof(double));
                mesh.AddPointData("intensity", std::move(arr));
            }
            if (any_rgb) {
                if (rOptions.WantsArray("red")) {
                    NDArray arr(DType::UInt16, {total});
                    std::memcpy(arr.Data(), all_r.data(), total * sizeof(std::uint16_t));
                    mesh.AddPointData("red", std::move(arr));
                }
                if (rOptions.WantsArray("green")) {
                    NDArray arr(DType::UInt16, {total});
                    std::memcpy(arr.Data(), all_g.data(), total * sizeof(std::uint16_t));
                    mesh.AddPointData("green", std::move(arr));
                }
                if (rOptions.WantsArray("blue")) {
                    NDArray arr(DType::UInt16, {total});
                    std::memcpy(arr.Data(), all_b.data(), total * sizeof(std::uint16_t));
                    mesh.AddPointData("blue", std::move(arr));
                }
            }
        }
        return mesh;
    } catch (const ReadError&) {
        throw;
    } catch (const std::exception& rEx) {
        throw ReadError("meshio++: e57: failed reading '" + rPath + "': " + rEx.what());
    }
#else
    (void)rPath;
    (void)rE57Options;
    (void)rOptions;
    throw Unsupported(
        "meshio++: e57: reading E57 requires libE57Format "
        "(-DMESHIOPLUSPLUS_WITH_E57=ON) or meshioplusplus[e57]");
#endif
}

void write_e57(const std::string& rPath, const Mesh& rMesh) {
#ifdef MESHIOPLUSPLUS_HAS_E57
    try {
        e57::Writer writer(rPath, "meshio++");
        const std::size_t n = rMesh.NumPoints();
        const detail::DoubleView pv(rMesh.Points());
        const std::size_t pd = rMesh.PointDim();
        e57::Data3D hdr;
        hdr.pointCount = static_cast<int64_t>(n);
        hdr.pointFields.cartesianXField = true;
        hdr.pointFields.cartesianYField = true;
        hdr.pointFields.cartesianZField = true;
        const bool has_i = rMesh.HasPointData("intensity");
        const bool has_rgb =
            rMesh.HasPointData("red") && rMesh.HasPointData("green") && rMesh.HasPointData("blue");
        hdr.pointFields.intensityField = has_i;
        hdr.pointFields.colorRedField = has_rgb;
        hdr.pointFields.colorGreenField = has_rgb;
        hdr.pointFields.colorBlueField = has_rgb;
        e57::Data3DPointsDouble data(hdr);
        for (std::size_t i = 0; i < n; ++i) {
            data.cartesianX[i] = pv[i * pd];
            data.cartesianY[i] = pd > 1 ? pv[i * pd + 1] : 0.0;
            data.cartesianZ[i] = pd > 2 ? pv[i * pd + 2] : 0.0;
        }
        if (has_i) {
            const detail::DoubleView iv(rMesh.PointData("intensity"));
            for (std::size_t i = 0; i < n; ++i)
                data.intensity[i] = iv[i];
        }
        if (has_rgb) {
            const detail::DoubleView rv(rMesh.PointData("red"));
            const detail::DoubleView gv(rMesh.PointData("green"));
            const detail::DoubleView bv(rMesh.PointData("blue"));
            for (std::size_t i = 0; i < n; ++i) {
                data.colorRed[i] = static_cast<std::uint16_t>(rv[i]);
                data.colorGreen[i] = static_cast<std::uint16_t>(gv[i]);
                data.colorBlue[i] = static_cast<std::uint16_t>(bv[i]);
            }
        }
        writer.WriteData3DData(hdr, data);
        writer.Close();
    } catch (const std::exception& rEx) {
        throw WriteError("meshio++: e57: failed writing '" + rPath + "': " + rEx.what());
    }
#else
    (void)rPath;
    (void)rMesh;
    throw Unsupported(
        "meshio++: e57: writing E57 requires libE57Format "
        "(-DMESHIOPLUSPLUS_WITH_E57=ON) or meshioplusplus[e57]");
#endif
}

}  // namespace meshioplusplus
