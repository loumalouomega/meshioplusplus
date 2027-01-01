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

// The runtime provider registry. See providers.hpp.

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <mutex>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/abi_version.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/profile_solid.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (private, not installed)
#include "detail/c_plugin_host.hpp"
#include "detail/dynlib.hpp"
#include "detail/thread_annotations.hpp"

namespace meshioplusplus {

namespace providers {

#ifdef MESHIOPLUSPLUS_HAS_OCCT
/// The OpenCASCADE provider this build compiled in (providers/occt/).
CadKernelProvider make_occt_provider();
/// Its profile solids (roadmap 7.7.4).
ProfileSolidProvider make_occt_profile_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETGEN
/// The Netgen provider this build compiled in (providers/netgen/).
TetMesherProvider make_netgen_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_MMG
/// The MMG provider this build compiled in (providers/mmg/).
RemesherProvider make_mmg_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_METIS
/// The METIS graph partitioner this build compiled in (providers/metis/).
GraphPartitionerProvider make_metis_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_SCOTCH
/// The Scotch graph partitioner this build compiled in (providers/scotch/).
GraphPartitionerProvider make_scotch_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_MANIFOLD
/// The Manifold surface boolean provider this build compiled in (providers/manifold/).
BooleanProvider make_manifold_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_OPENVDB
/// The OpenVDB (.vdb) sparse-volume provider this build compiled in (providers/openvdb/).
OpenVdbProvider make_openvdb_provider();
#endif
#ifdef MESHIOPLUSPLUS_HAS_PROJ
/// The PROJ coordinate reference system provider this build compiled in (providers/proj/).
CrsProvider make_proj_provider();
#endif

/// The external tetrahedral meshers found installed (`tetgen`, `gmsh`), run as
/// separate processes (detail/external_mesher.cpp); none in WebAssembly.
std::vector<TetMesherProvider> make_external_tet_meshers();
/// The external quad remeshers found installed (`quadriflow`, `instant_meshes`).
std::vector<QuadRemesherProvider> make_external_quad_remeshers();

}  // namespace providers

namespace {

/// One kind of provider: the registered one, whether its builtin has had its
/// turn (also set by an explicit unregister, which must stick), and every one
/// ever registered, because a version string handed out as a `const char*`
/// must outlive a later replacement. A handful at most.
template <class T>
struct ProviderSlot {
    std::shared_ptr<const T> mCurrent;
    std::vector<std::shared_ptr<const T>> mRetained;
    bool mBuiltinDone = false;

    void Set(std::shared_ptr<const T> pNew) {
        mRetained.push_back(pNew);
        mCurrent = std::move(pNew);
    }
};

struct ProvidersState {
    detail::AnnotatedMutex mMutex;
    ProviderSlot<CadKernelProvider> mCad MIO_GUARDED_BY(mMutex);
    ProviderSlot<TetMesherProvider> mTet MIO_GUARDED_BY(mMutex);
    ProviderSlot<RemesherProvider> mRemesher MIO_GUARDED_BY(mMutex);
    /// The named tetrahedral meshers (roadmap 7.7.2), by name; replaced ones
    /// stay in `mTet.mRetained`.
    std::map<std::string, std::shared_ptr<const TetMesherProvider>> mTetNamed
        MIO_GUARDED_BY(mMutex);
    /// The quad remeshers (roadmap 7.7.3), by name, and every one ever added.
    std::map<std::string, std::shared_ptr<const QuadRemesherProvider>> mQuad MIO_GUARDED_BY(mMutex);
    std::vector<std::shared_ptr<const QuadRemesherProvider>> mQuadRetained MIO_GUARDED_BY(mMutex);
    std::map<std::string, std::shared_ptr<const ViewerProvider>> mViewer MIO_GUARDED_BY(mMutex);
    std::vector<std::shared_ptr<const ViewerProvider>> mViewerRetained MIO_GUARDED_BY(mMutex);
    /// The profile-solid providers (roadmap 7.7.4), by name, and every one ever added.
    std::map<std::string, std::shared_ptr<const ProfileSolidProvider>> mProfile
        MIO_GUARDED_BY(mMutex);
    std::vector<std::shared_ptr<const ProfileSolidProvider>> mProfileRetained
        MIO_GUARDED_BY(mMutex);
    /// The graph partitioner providers (roadmap 9.7.1), by name.
    std::map<std::string, std::shared_ptr<const GraphPartitionerProvider>> mPartitioners
        MIO_GUARDED_BY(mMutex);
    std::vector<std::shared_ptr<const GraphPartitionerProvider>> mPartitionersRetained
        MIO_GUARDED_BY(mMutex);
    ProviderSlot<BooleanProvider> mBoolean MIO_GUARDED_BY(mMutex);
    ProviderSlot<CrsProvider> mCrs MIO_GUARDED_BY(mMutex);
    ProviderSlot<OpenVdbProvider> mOpenVdb MIO_GUARDED_BY(mMutex);
    bool mPartitionersBuiltinDone MIO_GUARDED_BY(mMutex) = false;
    bool mProfileBuiltinDone MIO_GUARDED_BY(mMutex) = false;
    bool mExternalDone MIO_GUARDED_BY(mMutex) = false;
};

ProvidersState& providers_state() {
    // Constructed on first use and never destroyed, so a query during static
    // destruction stays safe.
    static ProvidersState* const s_state = new ProvidersState;
    return *s_state;
}

// Set while this thread runs a plugin's registration function: a plugin fills an
// empty slot but never replaces a provider that is already there.
thread_local bool t_loading_plugin = false;

template <class T>
void slot_register(ProviderSlot<T> ProvidersState::*pSlot, T Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const T>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && (r_state.*pSlot).mCurrent)
        return;
    (r_state.*pSlot).Set(std::move(p_new));
}

template <class T>
void slot_unregister(ProviderSlot<T> ProvidersState::*pSlot) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    (r_state.*pSlot).mBuiltinDone = true;
    (r_state.*pSlot).mCurrent.reset();
}

template <class T>
std::shared_ptr<const T> slot_get(ProviderSlot<T> ProvidersState::*pSlot) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    return (r_state.*pSlot).mCurrent;
}

}  // namespace

void register_cad_kernel(CadKernelProvider Provider) {
    slot_register(&ProvidersState::mCad, std::move(Provider));
}
void unregister_cad_kernel() noexcept {
    slot_unregister(&ProvidersState::mCad);
}
std::shared_ptr<const CadKernelProvider> cad_kernel() noexcept {
    return slot_get(&ProvidersState::mCad);
}

void register_tet_mesher(TetMesherProvider Provider) {
    slot_register(&ProvidersState::mTet, std::move(Provider));
}
void unregister_tet_mesher() noexcept {
    slot_unregister(&ProvidersState::mTet);
}
std::shared_ptr<const TetMesherProvider> tet_mesher() noexcept {
    return slot_get(&ProvidersState::mTet);
}

void add_tet_mesher(TetMesherProvider Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const TetMesherProvider>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && r_state.mTetNamed.count(p_new->mName))
        return;
    r_state.mTet.mRetained.push_back(p_new);
    r_state.mTetNamed[p_new->mName] = std::move(p_new);
}

void remove_tet_mesher(const std::string& rName) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    r_state.mTetNamed.erase(rName);
}

std::shared_ptr<const TetMesherProvider> tet_mesher(const std::string& rName) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    // The default answers to its own name first, so a plugin's mesher that is
    // the default is the one `backend=<its name>` runs.
    if (r_state.mTet.mCurrent && r_state.mTet.mCurrent->mName == rName)
        return r_state.mTet.mCurrent;
    const auto it = r_state.mTetNamed.find(rName);
    return it == r_state.mTetNamed.end() ? nullptr : it->second;
}

void add_quad_remesher(QuadRemesherProvider Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const QuadRemesherProvider>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && r_state.mQuad.count(p_new->mName))
        return;
    r_state.mQuadRetained.push_back(p_new);
    r_state.mQuad[p_new->mName] = std::move(p_new);
}

void remove_quad_remesher(const std::string& rName) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    r_state.mQuad.erase(rName);
}

std::shared_ptr<const QuadRemesherProvider> quad_remesher(const std::string& rName) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    const auto it = r_state.mQuad.find(rName);
    return it == r_state.mQuad.end() ? nullptr : it->second;
}

void add_viewer(ViewerProvider Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const ViewerProvider>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && r_state.mViewer.count(p_new->mName))
        return;
    r_state.mViewerRetained.push_back(p_new);
    r_state.mViewer[p_new->mName] = std::move(p_new);
}

void remove_viewer(const std::string& rName) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    r_state.mViewer.erase(rName);
}

std::shared_ptr<const ViewerProvider> viewer(const std::string& rName) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    const auto it = r_state.mViewer.find(rName);
    return it == r_state.mViewer.end() ? nullptr : it->second;
}

std::vector<std::string> viewer_names() {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    std::vector<std::string> names;
    names.reserve(r_state.mViewer.size());
    for (const auto& r_entry : r_state.mViewer)
        names.push_back(r_entry.first);
    return names;
}

void add_profile_solid_provider(ProfileSolidProvider Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const ProfileSolidProvider>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && r_state.mProfile.count(p_new->mName))
        return;
    r_state.mProfileRetained.push_back(p_new);
    r_state.mProfile[p_new->mName] = std::move(p_new);
}

void remove_profile_solid_provider(const std::string& rName) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    r_state.mProfile.erase(rName);
}

std::shared_ptr<const ProfileSolidProvider> profile_solid_provider(
    const std::string& rName) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (rName.empty())
        return r_state.mProfile.empty() ? nullptr : r_state.mProfile.begin()->second;
    const auto it = r_state.mProfile.find(rName);
    return it == r_state.mProfile.end() ? nullptr : it->second;
}

std::vector<std::string> profile_solid_provider_names() {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    std::vector<std::string> names;
    names.reserve(r_state.mProfile.size());
    for (const auto& r_entry : r_state.mProfile)
        names.push_back(r_entry.first);
    return names;
}

std::vector<std::string> quad_remesher_names() {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    std::vector<std::string> names;
    names.reserve(r_state.mQuad.size());
    for (const auto& r_entry : r_state.mQuad)
        names.push_back(r_entry.first);
    return names;
}

void add_graph_partitioner(GraphPartitionerProvider Provider) {
    ProvidersState& r_state = providers_state();
    auto p_new = std::make_shared<const GraphPartitionerProvider>(std::move(Provider));
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    if (t_loading_plugin && r_state.mPartitioners.count(p_new->mName))
        return;
    r_state.mPartitionersRetained.push_back(p_new);
    r_state.mPartitioners[p_new->mName] = std::move(p_new);
}

void remove_graph_partitioner(const std::string& rName) noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    r_state.mPartitioners.erase(rName);
}

std::shared_ptr<const GraphPartitionerProvider> graph_partitioner(
    const std::string& rName) noexcept {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    const auto it = r_state.mPartitioners.find(rName);
    return it == r_state.mPartitioners.end() ? nullptr : it->second;
}

std::vector<std::string> graph_partitioner_names() {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    std::vector<std::string> names;
    names.reserve(r_state.mPartitioners.size());
    for (const auto& r_entry : r_state.mPartitioners)
        names.push_back(r_entry.first);
    return names;
}

void register_boolean_provider(BooleanProvider Provider) {
    slot_register(&ProvidersState::mBoolean, std::move(Provider));
}
void unregister_boolean_provider() noexcept {
    slot_unregister(&ProvidersState::mBoolean);
}
std::shared_ptr<const BooleanProvider> boolean_provider() noexcept {
    return slot_get(&ProvidersState::mBoolean);
}

void register_crs_provider(CrsProvider Provider) {
    slot_register(&ProvidersState::mCrs, std::move(Provider));
}
void unregister_crs_provider() noexcept {
    slot_unregister(&ProvidersState::mCrs);
}
std::shared_ptr<const CrsProvider> crs_provider() noexcept {
    return slot_get(&ProvidersState::mCrs);
}

void register_openvdb_provider(OpenVdbProvider Provider) {
    slot_register(&ProvidersState::mOpenVdb, std::move(Provider));
}
void unregister_openvdb_provider() noexcept {
    slot_unregister(&ProvidersState::mOpenVdb);
}
std::shared_ptr<const OpenVdbProvider> openvdb_provider() noexcept {
    return slot_get(&ProvidersState::mOpenVdb);
}

std::vector<std::string> tet_mesher_names() {
    register_builtin_providers();
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    std::vector<std::string> names;
    if (r_state.mTet.mCurrent)
        names.push_back(r_state.mTet.mCurrent->mName);
    for (const auto& r_entry : r_state.mTetNamed)
        names.push_back(r_entry.first);
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    return names;
}

void register_remesher(RemesherProvider Provider) {
    slot_register(&ProvidersState::mRemesher, std::move(Provider));
}
void unregister_remesher() noexcept {
    slot_unregister(&ProvidersState::mRemesher);
}
std::shared_ptr<const RemesherProvider> remesher() noexcept {
    return slot_get(&ProvidersState::mRemesher);
}

namespace {

/// The scan of MESHIOPLUSPLUS_PLUGIN_PATH runs once. Recursive, so that a plugin
/// asking for a provider while it registers (or from a static initialiser that
/// dlopen runs) does not wait on itself; the flag makes that nested call return
/// at once. Allocated and never freed, like providers_state(), so a provider
/// query during static destruction still finds it.
detail::AnnotatedRecursiveMutex& plugin_scan_mutex() {  // NOSONAR(cpp:S8462): see above
    static auto* const s_mutex =
        new detail::AnnotatedRecursiveMutex;  // NOSONAR(cpp:S8462,cpp:S8474)
    return *s_mutex;
}
// NOLINTNEXTLINE(cert-err58-cpp): only the thread-safety annotation names the mutex
bool g_plugins_scan_started MIO_GUARDED_BY(plugin_scan_mutex()) = false;
std::atomic<bool> g_plugins_scan_done{false};  // the lock-free fast path

/// Marks this thread as one that loads a plugin, for as long as it lives.
class PluginLoading {
public:
    PluginLoading() { t_loading_plugin = true; }
    ~PluginLoading() { t_loading_plugin = false; }
    PluginLoading(const PluginLoading&) = delete;
    PluginLoading& operator=(const PluginLoading&) = delete;
};

/// Runs the entry point of a plugin of the C contract (plugin_api.h). Returns
/// what went wrong, or nothing.
std::string plugin_init_c(mio_plugin_init_fn pInit) {
    std::array<char, 1024> message{};
    const PluginLoading loading;
    const std::int32_t status = pInit(&detail::c_plugin_host(), message.data(), message.size());
    message.back() = '\0';
    if (status == MIO_PLUGIN_OK)
        return {};
    return message[0] ? std::string(message.data())
                      : "its registration failed with status " + std::to_string(status);
}

using PluginAbiFn = int (*)();
using PluginRegisterFn = void (*)();

bool is_plugin_file(const std::filesystem::path& rPath) {
    const std::string name = rPath.filename().string();
    return name.starts_with("meshioplusplus_plugin_") ||
           name.starts_with("libmeshioplusplus_plugin_");
}

}  // namespace

// NOLINTNEXTLINE(bugprone-exception-escape): the outer catch (...) takes it all
bool load_plugin(const std::string& rPath, std::string* pError) noexcept {
    const auto fail = [&](const std::string& rWhy) {
        if (pError)
            *pError = rWhy;
        log::warn("plugin '{}' not loaded: {}", rPath, rWhy);
        return false;
    };
    try {
        if (!detail::dynlib_available())
            return fail("loading shared libraries is not available in this build");
        std::string error;
        detail::dynlib_export_host_symbols();
        void* p_lib = detail::dynlib_open(rPath, error);
        if (!p_lib)
            return fail(error);
        // A library that is opened stays open: its providers hold code from it, and
        // one that failed half-way may have registered some.
        if (const auto p_init = reinterpret_cast<mio_plugin_init_fn>(
                detail::dynlib_symbol(p_lib, MIO_PLUGIN_INIT_SYMBOL))) {
            const std::string why = plugin_init_c(p_init);
            return why.empty() ? true : fail(why);
        }
        const auto p_abi = reinterpret_cast<PluginAbiFn>(
            detail::dynlib_symbol(p_lib, "meshioplusplus_plugin_abi_version"));
        const auto p_register = reinterpret_cast<PluginRegisterFn>(
            detail::dynlib_symbol(p_lib, "meshioplusplus_register_plugin"));
        if (!p_abi || !p_register) {
            detail::dynlib_close(p_lib);
            return fail(
                "it exports neither mio_plugin_init_v1 nor meshioplusplus_plugin_abi_version / "
                "meshioplusplus_register_plugin");
        }
        const int abi = p_abi();
        if (abi != MESHIOPLUSPLUS_ABI_VERSION) {
            detail::dynlib_close(p_lib);
            return fail("it was built for ABI version " + std::to_string(abi) +
                        ", this library is " + std::to_string(MESHIOPLUSPLUS_ABI_VERSION));
        }
        try {
            const PluginLoading loading;
            p_register();
        } catch (...) {
            return fail("its registration threw");
        }
        return true;
    } catch (...) {
        return false;
    }
}

int load_plugins(const std::string& rPaths) noexcept {
    int loaded = 0;
    try {
#if defined(_WIN32)
        constexpr char kSeparator = ';';
#else
        constexpr char kSeparator = ':';
#endif
        std::size_t start = 0;
        while (start <= rPaths.size()) {
            std::size_t end = rPaths.find(kSeparator, start);
            if (end == std::string::npos)
                end = rPaths.size();
            const std::string entry = rPaths.substr(start, end - start);
            start = end + 1;
            if (entry.empty())
                continue;
            std::error_code ec;
            const std::filesystem::path path(entry);
            if (std::filesystem::is_directory(path, ec)) {
                std::vector<std::string> files;
                for (const auto& r_item : std::filesystem::directory_iterator(path, ec))
                    if (r_item.is_regular_file(ec) && is_plugin_file(r_item.path()) &&
                        r_item.path().extension() == detail::dynlib_extension())
                        files.push_back(r_item.path().string());
                std::sort(files.begin(), files.end());  // a stable order
                for (const std::string& r_file : files)
                    if (load_plugin(r_file))
                        ++loaded;
            } else if (load_plugin(entry)) {
                ++loaded;
            }
        }
    } catch (...) {
        // Ignored: what loaded so far is the answer of a function that cannot throw.
    }
    return loaded;
}

void register_compiled_in_providers() noexcept {
    ProvidersState& r_state = providers_state();
    const detail::AnnotatedLockGuard lock(r_state.mMutex);
    // A slot's builtin goes in once, and never over a provider already there.
    const auto install = [](auto& rSlot, auto&& Make) {
        if (rSlot.mBuiltinDone)
            return;
        rSlot.mBuiltinDone = true;
        if (rSlot.mCurrent)
            return;
        try {
            using Provider = std::decay_t<decltype(Make())>;
            rSlot.Set(std::make_shared<const Provider>(Make()));
        } catch (...) {
            // Ignored: a provider that cannot be made is not registered.
        }
    };
    (void)install;
#ifdef MESHIOPLUSPLUS_HAS_OCCT
    install(r_state.mCad, [] { return providers::make_occt_provider(); });
    if (!r_state.mProfileBuiltinDone) {
        r_state.mProfileBuiltinDone = true;
        try {
            auto p_new = std::make_shared<const ProfileSolidProvider>(
                providers::make_occt_profile_provider());
            if (!r_state.mProfile.count(p_new->mName)) {
                r_state.mProfileRetained.push_back(p_new);
                r_state.mProfile[p_new->mName] = std::move(p_new);
            }
        } catch (...) {
        }
    }
#else
    r_state.mCad.mBuiltinDone = true;
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETGEN
    install(r_state.mTet, [] { return providers::make_netgen_provider(); });
#else
    r_state.mTet.mBuiltinDone = true;
#endif
#ifdef MESHIOPLUSPLUS_HAS_MMG
    install(r_state.mRemesher, [] { return providers::make_mmg_provider(); });
#else
    r_state.mRemesher.mBuiltinDone = true;
#endif
#ifdef MESHIOPLUSPLUS_HAS_MANIFOLD
    install(r_state.mBoolean, [] { return providers::make_manifold_provider(); });
#else
    r_state.mBoolean.mBuiltinDone = true;
#endif
#ifdef MESHIOPLUSPLUS_HAS_PROJ
    install(r_state.mCrs, [] { return providers::make_proj_provider(); });
#else
    r_state.mCrs.mBuiltinDone = true;
#endif
#ifdef MESHIOPLUSPLUS_HAS_OPENVDB
    install(r_state.mOpenVdb, [] { return providers::make_openvdb_provider(); });
#else
    r_state.mOpenVdb.mBuiltinDone = true;
#endif
    // The compiled-in graph partitioners, by name; never over one of that name.
    if (!r_state.mPartitionersBuiltinDone) {
        r_state.mPartitionersBuiltinDone = true;
        const auto add_named = [&r_state](auto&& Make) {
            try {
                auto p_new = std::make_shared<const GraphPartitionerProvider>(Make());
                if (r_state.mPartitioners.count(p_new->mName))
                    return;
                r_state.mPartitionersRetained.push_back(p_new);
                r_state.mPartitioners[p_new->mName] = std::move(p_new);
            } catch (...) {
                // Ignored: as above.
            }
        };
        (void)add_named;
#ifdef MESHIOPLUSPLUS_HAS_METIS
        add_named([] { return providers::make_metis_provider(); });
#endif
#ifdef MESHIOPLUSPLUS_HAS_SCOTCH
        add_named([] { return providers::make_scotch_provider(); });
#endif
    }
    // The installed external meshers, by name only: they never become the
    // default, so `backend=auto` keeps meaning Netgen, else the octree.
    if (!r_state.mExternalDone) {
        r_state.mExternalDone = true;
        try {
            for (TetMesherProvider& r_p : providers::make_external_tet_meshers()) {
                if (r_state.mTetNamed.count(r_p.mName))
                    continue;
                auto p_new = std::make_shared<const TetMesherProvider>(std::move(r_p));
                r_state.mTet.mRetained.push_back(p_new);
                r_state.mTetNamed[p_new->mName] = std::move(p_new);
            }
            for (QuadRemesherProvider& r_p : providers::make_external_quad_remeshers()) {
                if (r_state.mQuad.count(r_p.mName))
                    continue;
                auto p_new = std::make_shared<const QuadRemesherProvider>(std::move(r_p));
                r_state.mQuadRetained.push_back(p_new);
                r_state.mQuad[p_new->mName] = std::move(p_new);
            }
        } catch (...) {
            // Ignored: as above.
        }
    }
}

void register_builtin_providers() noexcept {
    register_compiled_in_providers();
    // Then the plugins, once and outside the registry lock (a plugin registers
    // through it). Concurrent callers wait here until the scan is done, so none
    // sees a slot a plugin is about to fill; a nested call on the scanning
    // thread passes straight through.
    if (g_plugins_scan_done.load())
        return;
    // Recursive on purpose: re-entered by a plugin, see plugin_scan_mutex().
    const detail::AnnotatedLockGuard scan_lock(plugin_scan_mutex());  // NOSONAR(cpp:S8462)
    if (g_plugins_scan_started)
        return;  // done meanwhile, or this thread's own plugin is asking
    g_plugins_scan_started = true;
    const char* p_paths = std::getenv("MESHIOPLUSPLUS_PLUGIN_PATH");
    if (p_paths && *p_paths)
        load_plugins(p_paths);
    g_plugins_scan_done.store(true);
}

}  // namespace meshioplusplus
