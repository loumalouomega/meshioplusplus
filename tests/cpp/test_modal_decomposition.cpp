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
// Proper orthogonal and dynamic mode decomposition of a sequence (roadmap 15.8).

// System includes
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/lumped_measures.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::jiggled;
using math_mesh::Point;
using math_mesh::sample;

namespace {

constexpr double kSigma1 = 0.3, kSigma2 = 0.5, kOmega = 4.0, kDt = 0.05;

/// The wake benchmark of the roadmap: a mean and two decaying oscillations.
std::vector<double> wake(const Point& rP, double T) {
    const double f1 = std::sin(3.0 * rP[0]) * rP[1], f2 = std::cos(2.0 * rP[0]) + rP[1] * rP[1];
    const double a = std::exp(-kSigma1 * T) * std::cos(kOmega * T);
    const double b = std::exp(-kSigma2 * T) * std::sin(kOmega * T);
    return {1.0 + rP[1] + a * f1 + b * f2, 0.5 * a * f2 - b * f1};
}

SnapshotSource wake_source(const Mesh& rMesh, std::size_t Steps, int* pLive = nullptr) {
    SnapshotSource source;
    source.mNumSteps = Steps;
    for (std::size_t j = 0; j < Steps; ++j)
        source.mTimes.push_back(kDt * static_cast<double>(j));
    source.mVisit = [&rMesh, pLive](std::size_t j, const std::function<void(const Mesh&)>& rUse) {
        Mesh step = jiggled(rMesh, 0.0);
        sample(step, "u", 2,
               [&](const Point& rP) { return wake(rP, kDt * static_cast<double>(j)); });
        if (pLive != nullptr)
            ++*pLive;
        rUse(step);
    };
    return source;
}

Mesh plate() {
    return jiggled(rectangle({{12, 8}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle"), 0.03);
}

void check_pod(const Mesh& rMesh, const SequencePodResult& rPod, std::size_t Steps,
               double Accuracy) {
    const std::vector<double> mass = detail::lumped_point_measures(rMesh, 2);
    const std::size_t k = static_cast<std::size_t>(rPod.mNumModes), n = rMesh.NumPoints();
    std::vector<const double*> modes;
    for (std::size_t i = 0; i < k; ++i)
        modes.push_back(rPod.mMesh.PointData(kPodModePrefix + std::to_string(i)).As<double>());
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            double dot = 0.0;
            for (std::size_t p = 0; p < n * 2; ++p)
                dot += mass[p / 2] * modes[i][p] * modes[j][p];
            EXPECT_NEAR(dot, i == j ? 1.0 : 0.0, 1e-13);
        }
    // mean + sum a_k phi_k is the field again.
    const double* mean = rPod.mMesh.PointData(kPodMeanName).As<double>();
    const double* a = rPod.mMesh.FieldData(kPodCoefficientsName).As<double>();
    for (std::size_t j = 0; j < Steps; j += 17)
        for (std::size_t p = 0; p < n; ++p) {
            const std::vector<double> u =
                wake(math_mesh::point(rMesh, p), kDt * static_cast<double>(j));
            for (std::size_t c = 0; c < 2; ++c) {
                double v = mean[p * 2 + c];
                for (std::size_t i = 0; i < k; ++i)
                    v += a[j * k + i] * modes[i][p * 2 + c];
                EXPECT_NEAR(v, u[c], Accuracy);
            }
        }
}

}  // namespace

TEST(SequencePod, OrthonormalModesRebuildTheField) {
    const Mesh m = plate();
    const std::size_t steps = 200;
    for (const PodMethod method : {PodMethod::Snapshots, PodMethod::Randomized}) {
        int reads = 0;
        const SnapshotSource source = wake_source(m, steps, &reads);
        SequencePodOptions o;
        o.mField = "u";
        o.mMethod = method;
        const SequencePodResult r = sequence_pod(source, o);
        EXPECT_EQ(r.mMethod, method);
        EXPECT_EQ(r.mNumReads, reads);
        // Two oscillations about the mean, so two modes and no more.
        EXPECT_EQ(r.mNumModes, 2);
        EXPECT_NEAR(r.mCapturedEnergy, 1.0, 1e-12);
        check_pod(m, r, steps, 1e-11);
    }
}

TEST(SequencePod, TheTwoRoutesAgreeAndAShortRunIsReadOnce) {
    const Mesh m = plate();
    int reads = 0;
    const SnapshotSource source = wake_source(m, 40, &reads);
    SequencePodOptions o;
    o.mField = "u";
    const SequencePodResult a = sequence_pod(source, o);
    EXPECT_EQ(a.mMethod, PodMethod::Snapshots);
    EXPECT_EQ(reads, 40);
    o.mMethod = PodMethod::Randomized;
    o.mSeed = 7;
    const SequencePodResult b = sequence_pod(source, o);
    ASSERT_EQ(a.mNumModes, b.mNumModes);
    for (std::int64_t k = 0; k < a.mNumModes; ++k) {
        const std::string name = kPodModePrefix + std::to_string(k);
        for (std::size_t p = 0; p < m.NumPoints() * 2; ++p)
            EXPECT_NEAR(a.mMesh.PointData(name).As<double>()[p],
                        b.mMesh.PointData(name).As<double>()[p], 1e-10);
    }
}

TEST(SequencePod, CellFieldAndEuclideanProduct) {
    const Mesh m = plate();
    SnapshotSource source;
    source.mNumSteps = 6;
    source.mVisit = [&m](std::size_t j, const std::function<void(const Mesh&)>& rUse) {
        Mesh step = jiggled(m, 0.0);
        std::vector<double> v(m.Cells(0).NumCells());
        for (std::size_t c = 0; c < v.size(); ++c)
            v[c] = std::cos(static_cast<double>(c)) * static_cast<double>(j * j);
        step.AddCellData("p", {math_mesh::floats(v, {v.size()})});
        rUse(step);
    };
    SequencePodOptions o;
    o.mField = "p";
    o.mLocation = DataLocation::Cell;
    o.mMassWeighted = false;
    const SequencePodResult r = sequence_pod(source, o);
    EXPECT_EQ(r.mNumModes, 1);
    const NDArray& mode = r.mMesh.CellData("pod:mode_0", 0);
    double norm = 0.0;
    for (std::size_t c = 0; c < mode.Size(); ++c)
        norm += mode.As<double>()[c] * mode.As<double>()[c];
    EXPECT_NEAR(norm, 1.0, 1e-13);
    EXPECT_EQ(r.mMesh.FieldData(kPodTimesName).As<double>()[5], 5.0);
}

TEST(SequenceDmd, WakeRatesWithDelays) {
    // Each oscillation is one shape in one phase, so the plain map cannot carry
    // it; two stacked steps can.
    const Mesh m = plate();
    const SnapshotSource source = wake_source(m, 200);
    SequenceDmdOptions o;
    o.mField = "u";
    o.mDelays = 2;
    const SequenceDmdResult r = sequence_dmd(source, o);
    EXPECT_EQ(r.mRank, 5);
    EXPECT_EQ(r.mNumModes, 5);
    EXPECT_NEAR(r.mTimeStep, kDt, 1e-15);
    EXPECT_LT(r.mResidual, 1e-11);
    const double* growth = r.mMesh.FieldData(kDmdGrowthName).As<double>();
    const double* frequency = r.mMesh.FieldData(kDmdFrequenciesName).As<double>();
    int first = 0, second = 0, still = 0;
    for (std::size_t k = 0; k < 5; ++k) {
        if (std::abs(frequency[k]) < 1e-9) {
            EXPECT_NEAR(growth[k], 0.0, 1e-11);
            ++still;
            continue;
        }
        EXPECT_NEAR(std::abs(frequency[k]) * 2.0 * M_PI, kOmega, 1e-11);
        if (std::abs(growth[k] + kSigma1) < 1e-11)
            ++first;
        if (std::abs(growth[k] + kSigma2) < 1e-11)
            ++second;
    }
    EXPECT_EQ(still, 1);
    EXPECT_EQ(first, 2);
    EXPECT_EQ(second, 2);
}

TEST(SequenceDmd, ModesRebuildTheFieldAndPairsAreAdjacent) {
    const Mesh m = plate();
    const SnapshotSource source = wake_source(m, 60);
    SequenceDmdOptions o;
    o.mField = "u";
    o.mDelays = 2;
    const SequenceDmdResult r = sequence_dmd(source, o);
    const std::size_t k = static_cast<std::size_t>(r.mNumModes);
    const double* re = r.mMesh.FieldData("dmd:eigenvalues_real").As<double>();
    const double* im = r.mMesh.FieldData("dmd:eigenvalues_imag").As<double>();
    const double* b = r.mMesh.FieldData(kDmdAmplitudesName).As<double>();
    for (std::size_t j = 0; j < k; ++j)
        if (im[j] > 0.0) {
            ASSERT_LT(j + 1, k);
            EXPECT_EQ(im[j + 1], -im[j]);
            EXPECT_EQ(b[j + 1], b[j]);
        }
    for (const std::size_t step : {std::size_t{0}, std::size_t{31}})
        for (std::size_t p = 0; p < m.NumPoints() * 2; ++p) {
            std::complex<double> v = 0.0;
            for (std::size_t j = 0; j < k; ++j) {
                const std::string name = kDmdModePrefix + std::to_string(j);
                const std::complex<double> phi{r.mMesh.PointData(name + "_real").As<double>()[p],
                                               r.mMesh.PointData(name + "_imag").As<double>()[p]};
                v += b[j] * phi *
                     std::pow(std::complex<double>{re[j], im[j]}, static_cast<double>(step));
            }
            EXPECT_NEAR(v.real(),
                        wake(math_mesh::point(m, p / 2), kDt * static_cast<double>(step))[p % 2],
                        1e-10);
            EXPECT_NEAR(v.imag(), 0.0, 1e-10);
        }
}

TEST(SequenceDmd, SparsityDropsModes) {
    const Mesh m = plate();
    const SnapshotSource source = wake_source(m, 120);
    SequenceDmdOptions o;
    o.mField = "u";
    o.mDelays = 2;
    o.mSparsity = 0.6;
    const SequenceDmdResult r = sequence_dmd(source, o);
    EXPECT_GE(r.mNumModes, 1);
    EXPECT_LT(r.mNumModes, 5);
    EXPECT_EQ(r.mRank, 5);
}

TEST(ModalDecomposition, RefusesWhatItCannotUse) {
    const Mesh m = plate();
    SnapshotSource source = wake_source(m, 20);
    SequencePodOptions pod;
    EXPECT_THROW(sequence_pod(source, pod), std::invalid_argument);
    pod.mField = "missing";
    EXPECT_THROW(sequence_pod(source, pod), std::invalid_argument);
    SequenceDmdOptions dmd;
    dmd.mField = "u";
    dmd.mDelays = 19;
    EXPECT_THROW(sequence_dmd(source, dmd), std::invalid_argument);
    dmd.mDelays = 1;
    source.mTimes[7] += 0.01;
    EXPECT_THROW(sequence_dmd(source, dmd), std::invalid_argument);
    // A step of another size is refused by number.
    const Mesh other = rectangle({{2, 2}});
    const auto visit = source.mVisit;
    source.mVisit = [&](std::size_t j, const std::function<void(const Mesh&)>& rUse) {
        if (j == 3)
            rUse(other);
        else
            visit(j, rUse);
    };
    pod.mField = "u";
    try {
        sequence_pod(source, pod);
        FAIL();
    } catch (const std::invalid_argument& rError) {
        EXPECT_NE(std::string(rError.what()).find("step 3"), std::string::npos);
    }
}
