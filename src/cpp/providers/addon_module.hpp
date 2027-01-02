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

// The Python module of an add-on wheel: importing it registers a provider with
// the base wheel's shared core. Only Python's limited API is used, so one
// extension serves every CPython from 3.11 on (`abi3`); no mesh and no argument
// ever crosses this boundary.

// Before every standard header, as Python asks.
#include <Python.h>

// System includes
#include <exception>

// Project includes
#include "meshioplusplus/version.hpp"

namespace meshioplusplus {

namespace providers {

/**
 * @brief Runs @p pRegister and names the versions on the module
 * @param pModule The module being imported
 * @param pRegister The function that registers the provider
 * @param pVersionAttribute The attribute that holds the library's version
 * @param pLibraryVersion The version of the library the provider wraps
 * @return 0, or -1 with an ImportError set when the registration throws
 */
inline int exec_addon_module(PyObject* pModule, void (*pRegister)(), const char* pVersionAttribute,
                             const char* pLibraryVersion) {
    try {
        pRegister();
    } catch (const std::exception& rError) {
        PyErr_SetString(PyExc_ImportError, rError.what());
        return -1;
    } catch (...) {
        PyErr_SetString(PyExc_ImportError, "the provider's registration failed");
        return -1;
    }
    if (PyModule_AddStringConstant(pModule, "__version__", MESHIOPLUSPLUS_VERSION_STRING) != 0)
        return -1;
    return PyModule_AddStringConstant(pModule, pVersionAttribute, pLibraryVersion);
}

}  // namespace providers

}  // namespace meshioplusplus

// The slot a free-threaded build needs to leave the GIL off; the limited API of
// 3.11 does not know it, and a build with the GIL does not need it.
#ifdef Py_GIL_DISABLED
#define MESHIOPLUSPLUS_ADDON_GIL_SLOT {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#else
#define MESHIOPLUSPLUS_ADDON_GIL_SLOT
#endif

/**
 * @brief Defines the extension module of an add-on
 * @param Name The module's name, `_occt` for example
 * @param Doc Its docstring
 * @param Register The function that registers the provider, `void()`
 * @param VersionAttribute The attribute that holds the library's version
 * @param LibraryVersion The version of the library the provider wraps
 */
#define MESHIOPLUSPLUS_ADDON_MODULE(Name, Doc, Register, VersionAttribute, LibraryVersion)        \
    static int mio_addon_exec(PyObject* pModule) {                                                \
        return meshioplusplus::providers::exec_addon_module(pModule, Register, VersionAttribute,  \
                                                            LibraryVersion);                      \
    }                                                                                             \
    static PyModuleDef_Slot mio_addon_slots[] = {                                                 \
        {Py_mod_exec, reinterpret_cast<void*>(&mio_addon_exec)},                                  \
        MESHIOPLUSPLUS_ADDON_GIL_SLOT{0, nullptr}};                                               \
    static PyModuleDef mio_addon_def = {PyModuleDef_HEAD_INIT, #Name,   Doc,     0,      nullptr, \
                                        mio_addon_slots,       nullptr, nullptr, nullptr};        \
    PyMODINIT_FUNC PyInit_##Name(void) {                                                          \
        return PyModuleDef_Init(&mio_addon_def);                                                  \
    }
