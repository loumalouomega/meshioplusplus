<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 7. SonarCloud findings {#sonarcloud-findings}

*Admission: what SonarCloud's rules report beyond duplication, grouped by rule ([sonarcloud.io](https://sonarcloud.io/project/issues?id=loumalouomega_meshioplusplus)). Configuration: `sonar-project.properties` and `.github/workflows/sonarcloud.yml`.*

- **7.1 Confirm the quality gate on a `master` scan.** The scan of 1 January 2027 (`master` at `da609f6`, before this branch) listed 44 open findings, with reliability E and security D on new code; every other condition passed. All 44 are fixed, or closed with a reason, in the tree. Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan: both ratings read A and no unrecorded issue remains. **S**
- **7.4 Make the gates required.** *(Repo admin)* The checks that `master` requires are listed in [static analysis](../static_analysis.md#required-checks), read from the repository settings. Two changes are due there. The two Python 3.10 test jobs of that list no longer exist once the change that drops Python 3.10 is merged, and a pull request waits for ever on a required check that never reports. And once 7.1 shows both ratings green, add `SonarCloud Code Analysis`. The duplication ratchet needs no entry of its own: the same gate holds new code to 3% duplicated lines, and `tools/dup_report.py` is a local report with no CI job. **S**

---

---

[← Back to Roadmap overview](../roadmap.md)
