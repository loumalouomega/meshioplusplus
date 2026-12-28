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
 * @file operations/modal_decomposition.hpp
 * @brief Streaming modal decompositions of a time series: Proper Orthogonal
 * Decomposition (`sequence_pod`) and Dynamic Mode Decomposition
 * (`sequence_dmd`) of one field over the steps of a sequence (roadmap 15.8).
 *
 * Both work in the inner product of the mesh, `<a, b> = sum_i m_i a_i . b_i`
 * with `m_i` the lumped mass (each cell's measure shared equally among its
 * nodes, or the cell's own measure for a cell field), so a mode does not depend
 * on how finely a region is meshed. Every step must have the first step's
 * points and cells.
 *
 * ### POD
 *
 * `u(x, t_j) = mean(x) + sum_k a_k(t_j) phi_k(x)`, with mass-orthonormal modes
 * `phi_k` in descending order of the energy they hold. Two routes to the same
 * answer:
 *
 * - `Snapshots` (Sirovich 1987) diagonalises the `M x M` matrix of the inner
 *   products of the steps. It reads tiles of steps, two at a time, so a run
 *   longer than `mMaxSnapshots` is read about `M / mMaxSnapshots` times over.
 * - `Randomized` (Halko, Martinsson and Tropp 2011) sketches the range with
 *   `mNumModes + mOversampling` seeded Gaussian combinations, refines them with
 *   `mPowerIterations` more passes and projects: `2 + mPowerIterations` reads of
 *   each step however long the run is.
 *
 * `Auto` takes the snapshots up to four times `mMaxSnapshots` steps, and the
 * sketch past that. A run of at most `mMaxSnapshots` steps is read once and kept.
 *
 * ### DMD
 *
 * The linear map from each step to the next, `x_(j+1) = A x_j`, from its
 * action on the POD subspace (exact DMD, Tu et al. 2014): `u(x, t) = sum_k b_k
 * phi_k(x) mu_k^((t - t_0) / dt)`. The steps must be evenly spaced.
 *
 * A linear map can carry only as many oscillations as the snapshots have
 * independent directions: a standing wave `cos(w t) f(x)` has one and needs two.
 * `mDelays = d` stacks `d` consecutive steps into one state (time-delay
 * embedding), which gives such a signal the directions it is missing.
 *
 * The modes have unit mass norm and are rotated so that every amplitude `b_k`
 * is real and not negative; the amplitudes are the least-squares fit to every
 * step, and `mSparsity` selects among them (Jovanovic, Schmid and Nichols 2014).
 * A complex mode comes with its conjugate next to it, positive frequency first.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/sequence.hpp"

namespace meshioplusplus {

inline constexpr const char* kPodMeanName = "pod:mean";
/// Followed by the mode's index: `pod:mode_0`, `pod:mode_1`, ...
inline constexpr const char* kPodModePrefix = "pod:mode_";
inline constexpr const char* kPodSingularValuesName = "pod:singular_values";
inline constexpr const char* kPodEnergyName = "pod:energy_fraction";
inline constexpr const char* kPodCoefficientsName = "pod:time_coefficients";
inline constexpr const char* kPodTimesName = "pod:times";
inline constexpr const char* kDmdMeanName = "dmd:mean";
/// Followed by the mode's index and `_real` or `_imag`.
inline constexpr const char* kDmdModePrefix = "dmd:mode_";
inline constexpr const char* kDmdEigenvaluesName = "dmd:eigenvalues";
inline constexpr const char* kDmdGrowthName = "dmd:growth_rates";
inline constexpr const char* kDmdFrequenciesName = "dmd:frequencies";
inline constexpr const char* kDmdAmplitudesName = "dmd:amplitudes";

/**
 * @brief The steps a decomposition reads, one at a time and possibly several
 * times each. `snapshot_source` builds one from a sequence of files.
 */
struct SnapshotSource {
    /// How many steps there are.
    std::size_t mNumSteps = 0;
    /// The time of each step; empty numbers them 0, 1, 2, ...
    std::vector<double> mTimes;
    /// Calls the function with step `Index`, which need not outlive the call.
    std::function<void(std::size_t Index, const std::function<void(const Mesh&)>& rUse)> mVisit;
};

/// The source of a file sequence, reading only the array @p rField.
MESHIOPLUSPLUS_API SnapshotSource snapshot_source(const SequenceInput& rInput,
                                                  const std::string& rField);

/// How the POD subspace is found.
enum class PodMethod : std::uint8_t { Auto = 0, Snapshots = 1, Randomized = 2 };

/// Options for `sequence_pod`.
struct SequencePodOptions {
    /// The numeric array to decompose. Required.
    std::string mField;
    /// Where it lives: `Point` or `Cell`.
    DataLocation mLocation = DataLocation::Point;
    /// Modes to return; fewer when the run has fewer independent directions.
    int mNumModes = 10;
    /// Decompose the fluctuation about the temporal mean.
    bool mSubtractMean = true;
    /// Weigh by the lumped mass; false is the plain Euclidean product.
    bool mMassWeighted = true;
    PodMethod mMethod = PodMethod::Auto;
    /// Extra directions the sketch carries, and the passes that refine it.
    int mOversampling = 10;
    int mPowerIterations = 1;
    /// Seed of the Gaussian sketch.
    std::uint64_t mSeed = 0;
    /// The most steps held in memory at once (at least 2).
    int mMaxSnapshots = 64;
};

/// The modes and what they hold.
struct SequencePodResult {
    /// The first step's geometry with `pod:mean` and `pod:mode_<k>` at the
    /// field's location, and in `field_data` the singular values (`K`), the
    /// energy fractions (`K`), the time coefficients (`M x K`) and the times.
    Mesh mMesh;
    std::int64_t mNumSteps = 0;
    std::int64_t mNumModes = 0;
    /// The route taken (never `Auto`).
    PodMethod mMethod = PodMethod::Snapshots;
    /// Steps read, repeats included.
    std::int64_t mNumReads = 0;
    /// `sum_j |u_j - mean|^2`, and the share of it the modes hold.
    double mTotalEnergy = 0.0;
    double mCapturedEnergy = 0.0;
};

/// Options for `sequence_dmd`.
struct SequenceDmdOptions {
    /// The numeric array to decompose. Required.
    std::string mField;
    /// Where it lives: `Point` or `Cell`.
    DataLocation mLocation = DataLocation::Point;
    /// The rank of the linear map; 0 keeps every singular value above
    /// `mTolerance` times the largest.
    int mRank = 0;
    double mTolerance = 1e-10;
    /// Consecutive steps stacked into one state (at least 1).
    int mDelays = 1;
    /// Fit the fluctuation about the temporal mean, returned as `dmd:mean`.
    bool mSubtractMean = false;
    /// Weigh by the lumped mass; false is the plain Euclidean product.
    bool mMassWeighted = true;
    /// The l1 weight of the amplitudes, as a share of the one that removes
    /// every mode: 0 keeps all of them, values towards 1 fewer.
    double mSparsity = 0.0;
    /// The spacing of the steps; 0 takes it from their times.
    double mTimeStep = 0.0;
    /// As in `SequencePodOptions`. `mMaxDirections` bounds the POD subspace
    /// when `mRank` is 0.
    PodMethod mMethod = PodMethod::Auto;
    int mOversampling = 10;
    int mPowerIterations = 1;
    std::uint64_t mSeed = 0;
    int mMaxSnapshots = 64;
    int mMaxDirections = 64;
};

/// The dynamic modes.
struct SequenceDmdResult {
    /// The first step's geometry with `dmd:mode_<k>_real` and `_imag` at the
    /// field's location, by descending amplitude, and in `field_data`
    /// `dmd:eigenvalues_real` / `_imag` (`mu_k`), `dmd:growth_rates`
    /// (`ln|mu_k| / dt`), `dmd:frequencies` (`arg(mu_k) / (2 pi dt)`) and
    /// `dmd:amplitudes`, all of `K` values.
    Mesh mMesh;
    std::int64_t mNumSteps = 0;
    /// The rank of the linear map, and the modes kept.
    std::int64_t mRank = 0;
    std::int64_t mNumModes = 0;
    double mTimeStep = 0.0;
    std::int64_t mNumReads = 0;
    /// The relative error of the modes' reconstruction of every step within
    /// the POD subspace.
    double mResidual = 0.0;
};

/**
 * @brief The POD of one field over a sequence (see the file comment).
 * @throws std::invalid_argument on a missing or non-numeric field, fewer than
 *         two steps, a step whose points, cells or array shape differ from the
 *         first's, a value that is not finite, a field that never varies, or an
 *         option out of range.
 */
MESHIOPLUSPLUS_API SequencePodResult sequence_pod(const SnapshotSource& rSource,
                                                  const SequencePodOptions& rOptions);

/// `sequence_pod` over files.
MESHIOPLUSPLUS_API SequencePodResult sequence_pod(const SequenceInput& rInput,
                                                  const SequencePodOptions& rOptions);

/**
 * @brief The DMD of one field over a sequence (see the file comment).
 * @throws std::invalid_argument as `sequence_pod`, and when the steps are not
 *         evenly spaced or there are fewer than `mDelays + 2` of them.
 */
MESHIOPLUSPLUS_API SequenceDmdResult sequence_dmd(const SnapshotSource& rSource,
                                                  const SequenceDmdOptions& rOptions);

/// `sequence_dmd` over files.
MESHIOPLUSPLUS_API SequenceDmdResult sequence_dmd(const SequenceInput& rInput,
                                                  const SequenceDmdOptions& rOptions);

/// Parses `auto`, `snapshots` or `randomized`; throws on anything else.
MESHIOPLUSPLUS_API PodMethod pod_method_from_name(const std::string& rName);

/// The name `pod_method_from_name` parses.
MESHIOPLUSPLUS_API const char* pod_method_name(PodMethod Method);

}  // namespace meshioplusplus
