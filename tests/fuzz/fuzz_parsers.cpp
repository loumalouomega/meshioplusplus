//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

/**
 * @file fuzz_parsers.cpp
 * @brief libFuzzer harness for user-supplied text parsers (roadmap 3.12.5):
 * pipeline JSON (`parse_pipeline_json`) and option/encoding parsers.
 */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/pipeline.hpp"

extern "C" int LLVMFuzzerTestOneInput(const uint8_t* pData, size_t Size) {
    if (Size == 0 || Size > (1U << 18)) {
        return 0;
    }
    const std::string text(reinterpret_cast<const char*>(pData), Size);
    try {
        const auto pipe = meshioplusplus::parse_pipeline_json(text);
        (void)pipe.mSteps.size();
    } catch (const meshioplusplus::ReadError&) {
    } catch (const std::invalid_argument&) {
    } catch (const std::runtime_error&) {
    } catch (const std::exception& exc) {
        std::fprintf(stderr, "meshio++ pipeline_json fuzz finding: %s\n", exc.what());
        std::abort();
    }
    return 0;
}
