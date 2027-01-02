<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 7. SonarCloud findings {#sonarcloud-findings}

*Admission: what SonarCloud's rules report beyond duplication, grouped by rule ([sonarcloud.io](https://sonarcloud.io/project/issues?id=loumalouomega_meshioplusplus)). Configuration: `sonar-project.properties` and `.github/workflows/sonarcloud.yml`.*

- **7.1 Confirm the quality gate on a `master` scan.** The scan of 1 January 2027 (`master` at `da609f6`, before this branch) listed 44 open findings, with reliability E and security D on new code; every other condition passed. All 44 are fixed, or closed with a reason, in the tree. Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan: both ratings read A and no unrecorded issue remains. **S**
- **7.4 Make the gates required.** *(Repo admin)* The checks that `master` requires are listed in [static analysis](../static_analysis.md#required-checks), read from the repository settings. One visit to the branch protection settings closes this item and the last step of three others. **S**
  - **7.4.1 Remove the two Python 3.10 checks, first.** `test (macos-latest, 3.10)` and `test (windows-latest, 3.10)` are still required (read on 2 January 2027), and the branch that drops Python 3.10 has no such jobs. A pull request waits for ever on a required check that never reports, so that branch cannot merge, auto-merge included, until they are removed. **XS**
  - **7.4.2 Add what is green and not required.** `tidy-diff` (3.5.3), CodeQL once its alerts are read (3.10.3) and the internal link check (3.16.1). A workflow with a `paths` filter reports nothing when it does not run, so a required one has to start always and decide inside ([3.35.3](./03_quality_of_implementation.md#ci-that-finishes)). **XS**
  - **7.4.3 Add `SonarCloud Code Analysis`** once 7.1 shows both ratings green. The duplication ratchet needs no entry of its own: the same gate holds new code to 3% duplicated lines, and `tools/dup_report.py` is a local report with no CI job. **XS**

---

[← Back to Roadmap overview](../roadmap.md)
