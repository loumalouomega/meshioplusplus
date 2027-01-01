#!/bin/bash -eu
# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# OSS-Fuzz build script (doc/fuzzing.md): one fuzz target per native
# reader, as copies of the single harness named meshioplusplus_fuzz_read_<fmt>
# (the harness takes its format from its own name). $CC/$CXX/$CFLAGS and
# $LIB_FUZZING_ENGINE come from the OSS-Fuzz environment. No local sanitizer
# defaults override the sanitizer selected by OSS-Fuzz.
BUILD="$WORK/meshioplusplus-build"
cmake -S "$SRC/meshioplusplus" -B "$BUILD" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF -DMESHIOPLUSPLUS_BUILD_TESTS=OFF \
    -DMESHIOPLUSPLUS_BUILD_C_API=ON -DMESHIOPLUSPLUS_BUILD_FUZZERS=ON \
    -DMESHIOPLUSPLUS_FUZZING_ENGINE="$LIB_FUZZING_ENGINE" \
    -DMESHIOPLUSPLUS_WITH_HDF5=OFF -DMESHIOPLUSPLUS_WITH_NETCDF=OFF \
    -DMESHIOPLUSPLUS_WITH_GIDPOST=OFF -DMESHIOPLUSPLUS_WITH_BZIP2=OFF \
    -DMESHIOPLUSPLUS_ZLIB_STATIC=ON -DMESHIOPLUSPLUS_PARALLEL_BACKEND=SEQ
cmake --build "$BUILD" --parallel "${JOBS:-4}" \
    --target meshioplusplus_fuzz_read meshioplusplus_fuzz_replay meshioplusplus_fuzz_seeds \
             meshioplusplus_fuzz_mesh_cad_surface meshioplusplus_fuzz_triangulate_polygon_2d \
             meshioplusplus_fuzz_adapt_volume meshioplusplus_fuzz_roundtrip \
             meshioplusplus_fuzz_pipeline_json meshioplusplus_fuzz_mcp meshioplusplus_fuzz_c_api \
             meshioplusplus_fuzz_op_clean meshioplusplus_fuzz_op_repair \
             meshioplusplus_fuzz_op_convert_cells meshioplusplus_fuzz_op_decimate \
             meshioplusplus_fuzz_op_diagnose meshioplusplus_fuzz_op_extract_surface \
             meshioplusplus_fuzz_op_split_non_manifold meshioplusplus_fuzz_op_fill_holes \
             meshioplusplus_fuzz_op_fix_cell_orientation meshioplusplus_fuzz_op_stitch \
             meshioplusplus_fuzz_op_remove_degenerate_faces \
             meshioplusplus_fuzz_op_repair_ladder meshioplusplus_fuzz_op_wrap \
             meshioplusplus_fuzz_op_tetrahedralize
# A failed registry enumeration must fail the build, not silently publish an
# empty target set: bash does not propagate process-substitution exit status.
"$BUILD/meshioplusplus_fuzz_replay" -list-formats > "$WORK/meshioplusplus-formats.txt"
while IFS= read -r fmt; do
    grep -qx "$fmt" "$SRC/meshioplusplus/tools/fuzz/not_fuzzed.txt" && continue
    cp "$BUILD/meshioplusplus_fuzz_read" "$OUT/meshioplusplus_fuzz_read_$fmt"
    [ -f "$SRC/meshioplusplus/tools/fuzz/dicts/$fmt.dict" ] &&
        cp "$SRC/meshioplusplus/tools/fuzz/dicts/$fmt.dict" "$OUT/meshioplusplus_fuzz_read_$fmt.dict"
    # A format without a dictionary must not leave the loop with status 1.
    true
done < "$WORK/meshioplusplus-formats.txt"
for op in mesh_cad_surface triangulate_polygon_2d adapt_volume \
          roundtrip pipeline_json mcp c_api \
          op_clean op_repair op_convert_cells op_decimate op_diagnose op_extract_surface \
          op_tetrahedralize; do
    cp "$BUILD/meshioplusplus_fuzz_$op" "$OUT/meshioplusplus_fuzz_$op"
done
"$BUILD/meshioplusplus_fuzz_seeds" "$WORK/generated-seeds"
python3 "$SRC/meshioplusplus/tools/fuzz/oss-fuzz/package_seeds.py" \
    "$SRC/meshioplusplus/tests/fuzz/regressions" "$OUT" --generated "$WORK/generated-seeds"
