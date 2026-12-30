<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 7. SonarCloud findings {#sonarcloud-findings}

*Admission: what SonarCloud's rules report beyond duplication, grouped by rule ([sonarcloud.io](https://sonarcloud.io/project/issues?id=loumalouomega_meshioplusplus)). Configuration: `sonar-project.properties` and `.github/workflows/sonarcloud.yml`.*

- **7.1 Confirm the 45 fixes on the next `master` SonarCloud scan.** Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan and verify that `new_reliability_rating` and `new_security_rating` read A and 0 unrecorded issues remain (unblocking 7.4). **S**
- **7.3 Nothing catches a stale built viewer page.** The `viewer-web` job of `.github/workflows/ci.yml` runs `build:embed` and compares only the size of the result with the committed `src/python/meshioplusplus/_viewer_assets/viewer.html` (at most 10% drift), so a small change to `src/viewer` can leave the embedded page behind, as it did once. Add a check of its content (a byte comparison is not reproducible across npm patch releases, so compare something that is), or commit the page from a scheduled job. 4.6 and 4.12 need the rebuild too. **S**
- **7.4 Make the gates required.** *Verify first* in the repository settings (not readable from the tree): the quality gate of `sonarcloud.yml` and the `tools/dup_report.py` ratchet are advisory until named as required status checks on `master`; 3.5 and 3.10 already say "required" for their own gates. List the gates that are required today in [static analysis](../static_analysis.md) and make the Sonar gate and the duplication ratchet required once 7.1 confirms the two failing ratings are green (the other conditions already pass). **S**

---

---

[← Back to Roadmap overview](../roadmap.md)
