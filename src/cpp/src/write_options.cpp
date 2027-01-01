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
/**
 * @file write_options.cpp
 * @brief `registry_write_ex()` -- the single owner of "write this format with
 * these parameters", shared by the CLI and the flat bindings.
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/write_options.hpp"

#include "meshioplusplus/exceptions.hpp"
#include "detail/integer_precision.hpp"
#include "meshioplusplus/formats/abaqus_fil.hpp"
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/formats/flac3d.hpp"
#include "meshioplusplus/formats/frd.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/formats/pcd.hpp"
#include "meshioplusplus/formats/ply.hpp"
#include "meshioplusplus/formats/stl.hpp"
#include "meshioplusplus/formats/vti.hpp"
#include "meshioplusplus/formats/vtk.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtp.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "meshioplusplus/formats/xyz.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/detail/provenance.hpp"

namespace meshioplusplus {
namespace {

/// The codec of a VTK XML file: the one asked for, or zlib for binary data where
/// the build has it, as the registry's plain writers choose.
detail::VtkCodec wopt_vtk_codec(const WriteOptions& rOptions, bool Binary) {
    if (rOptions.mCodecSet)
        return rOptions.mCodec;
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
    return Binary ? detail::VtkCodec::Zlib : detail::VtkCodec::None;
#else
    static_cast<void>(Binary);
    return detail::VtkCodec::None;
#endif
}

bool wopt_is_text_only(const std::string& rFormat);

/// Formats with both an ASCII and a binary variant reachable from here.
bool wopt_has_encoding_variants(const std::string& rFormat) {
    return rFormat == "abaqus_fil" || rFormat == "ansys" || rFormat == "flac3d" ||
           rFormat == "frd" || rFormat == "gmsh" || rFormat == "gmsh22" || rFormat == "openfoam" ||
           rFormat == "pcd" || rFormat == "ply" || rFormat == "stl" || rFormat == "vtk" ||
           rFormat == "vti" || rFormat == "vtu" || rFormat == "vtp" || rFormat == "xdmf" ||
           wopt_is_text_only(rFormat);
}

/// Text-only formats that still accept an explicit ASCII request.
///
/// "Write this as ASCII" is a perfectly sensible thing to ask of a text format
/// -- it is just the normal write -- so it succeeds, while a BINARY request
/// fails by name. Kept to the set the Python CLI's `ascii` verb also accepts
/// (`_cli/_ascii.py`), so the two CLIs agree on which files the verb handles.
bool wopt_is_text_only(const std::string& rFormat) {
    return rFormat == "mdpa";
}

/// Formats with a VTK-XML block codec.
bool wopt_has_codec(const std::string& rFormat) {
    return rFormat == "vti" || rFormat == "vtu" || rFormat == "vtp";
}

/// Formats whose polyhedra can share faces.
bool wopt_has_shared_faces(const std::string& rFormat) {
    return rFormat == "vtkhdf" || rFormat == "vtu";
}

/// Formats whose ASCII writer takes a float format string.
bool wopt_has_float_format(const std::string& rFormat) {
    return rFormat == "flac3d" || rFormat == "xyz";
}

}  // namespace

bool registry_write_supports(const std::string& rFormat, const WriteOptions& rOptions,
                             std::string& rWhy) {
    if (rOptions.mEncoding != WriteEncoding::Default && !wopt_has_encoding_variants(rFormat)) {
        rWhy = "format '" + rFormat + "' has no ASCII/binary variant to select";
        return false;
    }
    if (rOptions.mEncoding == WriteEncoding::RawAppended && rFormat != "vtu") {
        rWhy = "format '" + rFormat + "' has no raw appended encoding (only vtu does)";
        return false;
    }
    if (rOptions.mCodecSet) {
        if (rOptions.mCodec == detail::VtkCodec::LZF) {
            if (rFormat != "pcd") {
                rWhy = "LZF codec is supported only for pcd";
                return false;
            }
            if (rOptions.mEncoding == WriteEncoding::Ascii) {
                rWhy = "pcd LZF codec requires binary encoding, not ascii";
                return false;
            }
        } else if (rFormat == "openfoam") {
            // The case's files gzipped (`writeCompression on`): the deflate family's name here.
            if (rOptions.mCodec != detail::VtkCodec::Zlib &&
                rOptions.mCodec != detail::VtkCodec::None) {
                rWhy = "openfoam takes the zlib codec (gzip case files) or none";
                return false;
            }
        } else if (!wopt_has_codec(rFormat)) {
            rWhy = "format '" + rFormat + "' has no VTK block compression codec";
            return false;
        }
    }
    if (!rOptions.mFloatFormat.empty() && !wopt_has_float_format(rFormat)) {
        rWhy = "format '" + rFormat + "' takes no float-format string";
        return false;
    }
    if (rOptions.mShareFaces && !wopt_has_shared_faces(rFormat)) {
        rWhy = "format '" + rFormat + "' cannot share polyhedron faces (vtu and vtkhdf can)";
        return false;
    }
    return true;
}

void registry_write_ex(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                       const WriteOptions& rOptions) {
    const std::string fmt = resolve_write_format(rPath, rFormat);
    // Bound scope-less notes to this write -- see provenance_begin_write().
    detail::provenance_begin_write();

    // All-defaults goes straight through the registry, so the common path is
    // byte-for-byte what it always was (and picks up formats this file has no
    // parameterized entry for).
    const bool defaulted = rOptions.mEncoding == WriteEncoding::Default && !rOptions.mCodecSet &&
                           rOptions.mFloatFormat.empty() && !rOptions.mShareFaces;
    if (defaulted) {
        const auto& writers = registry_writers();
        const auto it = writers.find(fmt);
        if (it == writers.end()) {
            if (const char* p_missing = registry_compiled_out(fmt))
                throw WriteError("meshio++: cannot write '" + fmt + "': " + p_missing);
            throw WriteError("meshio++: no writer for format '" + fmt + "'");
        }
        it->second(rPath, rMesh);
        return;
    }

    std::string why;
    if (!registry_write_supports(fmt, rOptions, why))
        throw WriteError("meshio++: " + why);
    if (const char* p_missing = registry_compiled_out(fmt))
        throw WriteError("meshio++: cannot write '" + fmt + "': " + p_missing);
    detail::warn_integer_precision(fmt, rMesh);

    const bool appended = rOptions.mEncoding == WriteEncoding::RawAppended;
    // Sharing faces says nothing about the encoding, so it keeps the default, binary.
    const bool binary = rOptions.mEncoding == WriteEncoding::Binary || appended ||
                        (rOptions.mEncoding == WriteEncoding::Default && rOptions.mShareFaces);
    const std::string& r_ff =
        rOptions.mFloatFormat.empty() ? std::string(".16e") : rOptions.mFloatFormat;

    if (fmt == "abaqus_fil") {
        // ASCII is `*FILE FORMAT, ASCII`; binary is the 512-word block layout, little-endian.
        write_abaqus_fil(rPath, rMesh, binary);
    } else if (fmt == "ansys") {
        write_ansys(rPath, rMesh, binary);
    } else if (fmt == "flac3d") {
        write_flac3d(rPath, rMesh, r_ff, binary);
    } else if (fmt == "frd") {
        // ASCII is the long I10 form `ccx` writes; binary is the raw little-endian layout.
        FrdWriteOptions wopts;
        wopts.mBinary = binary;
        write_frd(rPath, rMesh, wopts);
    } else if (fmt == "gmsh") {
        write_gmsh41(rPath, rMesh, binary);
    } else if (fmt == "gmsh22") {
        write_gmsh22(rPath, rMesh, binary);
    } else if (fmt == "openfoam") {
        // Label/scalar width is Python/C++-only (OpenFoamWriteOptions), not
        // reachable from the generic ASCII/binary switch every other format
        // shares here; the codec selector carries the gzip switch -- see
        // doc/formats/openfoam.md.
        OpenFoamInfo info;
        OpenFoamWriteOptions wopts;
        wopts.mBinary = binary;
        // Zlib selects gzip-compressed case files (`writeCompression on`); none (or no
        // codec) writes plain ones.
        wopts.mCompress = rOptions.mCodecSet && rOptions.mCodec == detail::VtkCodec::Zlib;
        write_openfoam(rPath, rMesh, info, wopts);
    } else if (fmt == "pcd") {
        write_pcd(rPath, rMesh,
                  rOptions.mCodecSet ? PcdData::BinaryCompressed
                                     : (binary ? PcdData::Binary : PcdData::Ascii));
    } else if (fmt == "ply") {
        write_ply(rPath, rMesh, binary, /*skin=*/true);
    } else if (fmt == "stl") {
        write_stl(rPath, rMesh, binary, /*skin=*/true);
    } else if (fmt == "vtk") {
        write_vtk(rPath, rMesh, binary, /*v51=*/true);
    } else if (fmt == "vti") {
        const detail::VtkCodec codec = wopt_vtk_codec(rOptions, binary);
        write_vti_codec(rPath, rMesh, binary, codec);
    } else if (fmt == "vtu") {
        // Compression only exists in the binary encoding; an explicit codec on
        // an ASCII request would otherwise be silently dropped.
        const detail::VtkCodec codec = wopt_vtk_codec(rOptions, binary);
        if (appended)
            write_vtu_appended(rPath, rMesh, codec, rOptions.mShareFaces);
        else
            write_vtu_codec(rPath, rMesh, binary, codec, rOptions.mShareFaces);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    } else if (fmt == "vtkhdf") {
        write_vtkhdf(rPath, rMesh, /*GzipLevel=*/4, VtkhdfType::UnstructuredGrid, {},
                     rOptions.mShareFaces);
#endif
    } else if (fmt == "vtp") {
        const detail::VtkCodec codec = wopt_vtk_codec(rOptions, binary);
        write_vtp_codec(rPath, rMesh, binary, codec);
    } else if (fmt == "xdmf") {
        write_xdmf(rPath, rMesh, binary ? "HDF" : "XML");
    } else if (fmt == "xyz") {
        write_xyz(rPath, rMesh, rOptions.mFloatFormat);
    } else if (wopt_is_text_only(fmt)) {
        if (binary)
            throw WriteError("meshio++: format '" + fmt +
                             "' is text-only and has no binary variant");
        registry_write_ex(rPath, rMesh, fmt, WriteOptions{});  // the plain (ASCII) write
    } else {
        // registry_write_supports() vetted the combination, so this is a bug
        // in this file rather than user error.
        throw WriteError("meshio++: internal: no parameterized writer for '" + fmt + "'");
    }
}

}  // namespace meshioplusplus
