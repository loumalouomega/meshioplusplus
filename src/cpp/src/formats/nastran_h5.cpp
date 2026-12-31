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

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <algorithm>
#include <cstddef>
#include <iterator>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/nastran_h5.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/nastran_write_common.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/read_options.hpp"
#include "nastran_h5_internal.hpp"

namespace meshioplusplus {

using namespace detail::nh5_detail;  // NOLINT(google-build-using-namespace): the format's own units

Mesh read_nastran_h5(const std::string& rPath, const ReadOptions& rOpts) {
    detail::LibraryLock lock;
    const Nh5File file(rPath);
    Nh5ReadModel model = nh5_read_model(file, rOpts);
    if (file.mSteps.empty())
        rOpts.ResolveTimeStep(0);  // refuses anything but the first/last "step" of no steps
    else
        nh5_read_step(file, rOpts, model);
    return std::move(model.mMesh);
}

MeshMetadata read_nastran_h5_metadata(const std::string& rPath, const ReadOptions& /*rOpts*/) {
    detail::LibraryLock lock;
    const Nh5File file(rPath);
    // No header-only path: the model is read in full, with step 0's results.
    MeshMetadata meta = metadata_from_mesh(read_nastran_h5(rPath, ReadOptions{}));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "nastran_h5";
    meta.mTimeValues.clear();
    for (const Nh5Domain& d : file.mSteps)
        meta.mTimeValues.push_back(d.mTimeFreqEigr);
    return meta;
}

namespace {

void nh5w_warn_dropped(const Mesh& rMesh, const Nh5wModel& rModel,
                       const std::set<std::string>& rTaken) {
    static const char* const quiet_names[] = {
        "nastran:eid", "nastran:pid", "nastran:card", "nastran:c1", "nastran:c2",
        "nastran:x",   "nastran:g0",  "nastran:pin",  "nastran:w",  "nastran:k",
        "nastran:ge",  "nastran:s",   "nastran:b"};
    std::set<std::string> names;
    for (const std::string& n : rMesh.PointDataNames())
        if (!rTaken.count(n) && n != "nastran:cp" && n != "nastran:cd" && n != "nastran:nid")
            names.insert(n);
    for (const std::string& n : rMesh.CellDataNames())
        if (!rTaken.count(n) &&
            std::find(std::begin(quiet_names), std::end(quiet_names), n) == std::end(quiet_names))
            names.insert(n);
    for (const std::string& n : rMesh.FieldDataNames())
        if (n != kSequenceTimeKey && !std::string_view(n).starts_with("nastran:") &&
            !rTaken.count(n))
            names.insert(n);
    if (!names.empty()) {
        const std::string joined = detail::nastran_join(names);
        log::warn("Nastran HDF5: arrays without a place in the file are not written: {}", joined);
    }
    if (!rModel.Skipped().empty()) {
        const std::string joined = detail::nastran_join(rModel.Skipped());
        log::warn("Nastran HDF5: cell blocks with no element card are not written: {}", joined);
    }
    if (!rModel.Unwritten().empty()) {
        const std::string joined = detail::nastran_join(rModel.Unwritten());
        log::warn("Nastran HDF5: element cards with no table here are left out: {}", joined);
    }
}

void nh5w_assemble(const std::string& rPath, const Nh5wModel& rModel,
                   const std::vector<Nh5wStep>& rSteps) {
    detail::LibraryLock lock;
    h5::SilenceErrors quiet;
    h5::Hid file = h5::create_file(rPath);
    if (!file.Valid())
        nh5w_fail("could not create " + rPath);
    h5::write_attr_int_array(file, "SCHEMA", {20200});
    nh5w_write_model(file, rModel);
    nh5w_write_results(file, rModel, rSteps);
}

}  // namespace

void write_nastran_h5(const std::string& rPath, const Mesh& rMesh) {
    const detail::ProvenanceSlotlessWrite slotless;
    const Nh5wModel model(rMesh);
    std::set<std::string> taken;
    std::vector<Nh5wStep> steps;
    steps.push_back(nh5w_make_step(rMesh, model, nh5w_time_of(rMesh), 0, taken));
    nh5w_warn_dropped(rMesh, model, taken);
    nh5w_assemble(rPath, model, steps);
}

struct NastranH5SeriesWriter::Impl {
    std::string mPath;
    std::optional<Nh5wModel> mModel;
    std::vector<Nh5wStep> mSteps;
    bool mDone = false;
};

NastranH5SeriesWriter::NastranH5SeriesWriter(const std::string& rPath)
    : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mPath = rPath;
}

NastranH5SeriesWriter::~NastranH5SeriesWriter() = default;
NastranH5SeriesWriter::NastranH5SeriesWriter(NastranH5SeriesWriter&&) noexcept = default;
NastranH5SeriesWriter& NastranH5SeriesWriter::operator=(NastranH5SeriesWriter&&) noexcept = default;

void NastranH5SeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        nh5w_fail("series: the writer was moved from");
    Impl& s = *mpImpl;
    const std::size_t index = s.mSteps.size();
    if (!s.mModel) {
        s.mModel.emplace(rMesh);
    } else if (s.mModel->Signature() != detail::nastran_signature(rMesh)) {
        nh5w_fail("series: step " + std::to_string(index) +
                  "'s points or cells differ from the first step's; a results file holds one "
                  "model -- write one file per step with '{step}'");
    }
    std::set<std::string> taken;
    Nh5wStep step = nh5w_make_step(rMesh, *s.mModel, Time, index, taken);
    if (s.mSteps.empty()) {
        nh5w_warn_dropped(rMesh, *s.mModel, taken);
    } else if (step.mSignature != s.mSteps.front().mSignature) {
        nh5w_fail("series: step " + std::to_string(index) +
                  "'s result arrays differ from the first step's; a result table holds the same "
                  "members in every domain");
    }
    s.mSteps.push_back(std::move(step));
}

std::size_t NastranH5SeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps.size() : 0;
}

void NastranH5SeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mDone)
        return;
    if (mpImpl->mSteps.empty() || !mpImpl->mModel)
        nh5w_fail("series: no step was written to " + mpImpl->mPath);
    mpImpl->mDone = true;
    nh5w_assemble(mpImpl->mPath, *mpImpl->mModel, mpImpl->mSteps);
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
