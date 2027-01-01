<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 7. SonarCloud findings {#sonarcloud-findings}

*Admission: what SonarCloud's rules report beyond duplication, grouped by rule ([sonarcloud.io](https://sonarcloud.io/project/issues?id=loumalouomega_meshioplusplus)). Configuration: `sonar-project.properties` and `.github/workflows/sonarcloud.yml`.*

- **7.1 Close the last findings in the tetrahedral mesher, then confirm on a `master` scan.** The scan of 31 December 2026 (`master` at `fae96f1`) listed 44 open findings, with reliability E and security D on new code; every other condition passed. All but nine are fixed, or closed with a reason, in the tree: destructors that could throw (`selafin.cpp`, `tet_poly.cpp`), a division by zero for rows without components (`block_writer.cpp`), unchecked optionals (`ensight.cpp`, `vtu.cpp`), and false positives. Left, in the files that the work on 23.15 is changing: cpp:S836 in `detail/tet_flips.cpp` (`ev` of `kEdges`), cpp:S912 in `detail/tet_plc.cpp` (`++made > limit`) and `detail/tet_unflatten.cpp` (`patch.mAlive[at++]`), cpp:S8379 on the mutable scratch of `TetPlc` and `TufPatch`, and whatever that work adds. Then query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan: both ratings read A and no unrecorded issue remains. **S**
- **7.4 Make the gates required.** *(Repo admin)* The checks that `master` requires are listed in [static analysis](../static_analysis.md#required-checks), read from the repository settings. Two changes are due there. The two Python 3.10 test jobs of that list no longer exist once the change that drops Python 3.10 is merged, and a pull request waits for ever on a required check that never reports. And once 7.1 shows both ratings green, add `SonarCloud Code Analysis`. The duplication ratchet needs no entry of its own: the same gate holds new code to 3% duplicated lines, and `tools/dup_report.py` is a local report with no CI job. **S**

---

---

[← Back to Roadmap overview](../roadmap.md)
