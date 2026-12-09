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

// System includes
#include <string>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/openvdb.hpp"
#include "meshioplusplus/providers.hpp"

namespace meshioplusplus {

namespace {

std::shared_ptr<const OpenVdbProvider> openvdb_require_provider() {
    auto p = openvdb_provider();
    if (!p)
        throw Unsupported(
            "OpenVDB (.vdb) format requires the OpenVDB provider: install "
            "'meshioplusplus-openvdb' (pip install meshioplusplus[openvdb]) or build "
            "with -DMESHIOPLUSPLUS_WITH_OPENVDB=ON");
    return p;
}

}  // namespace

Mesh read_openvdb(const std::string& rFilename) {
    auto p = openvdb_require_provider();
    if (!p->mRead)
        throw Unsupported("OpenVDB provider '" + p->mName + "' does not support reading");
    return p->mRead(rFilename);
}

void write_openvdb(const std::string& rFilename, const Mesh& rMesh) {
    auto p = openvdb_require_provider();
    if (!p->mWrite)
        throw Unsupported("OpenVDB provider '" + p->mName + "' does not support writing");
    p->mWrite(rFilename, rMesh);
}

}  // namespace meshioplusplus
