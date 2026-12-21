<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 7. SonarCloud findings {#sonarcloud-findings}

*Admission: what SonarCloud's rules report beyond duplication, grouped by rule ([sonarcloud.io](https://sonarcloud.io/project/issues?id=loumalouomega_meshioplusplus)). Configuration: `sonar-project.properties` and `.github/workflows/sonarcloud.yml`.*

- **7.1 Confirm the 45 fixes on the next `master` SonarCloud scan.** Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan and verify that `new_reliability_rating` and `new_security_rating` read A and 0 unrecorded issues remain (unblocking 7.4). **S**
- **7.2 Keep the coverage condition measured.** `sonarcloud.yml` now fails (rather than warning) when no `coverage-reports` artifact is found on a `master` push; confirm on the next `master` run. **S**
- **7.3 The viewer's built page is stale.** `src/viewer/src/features/shell.ts` line 39 sets the splitter's `aria-valuenow` when it moves, but the committed `src/python/meshioplusplus/_viewer_assets/viewer.html` holds the attribute once, the static one: its minified `setWidth` predates the change. Rebuilding needs the WebAssembly package (`npm run build:embed` in `src/viewer`, then copy `dist-embed/index.html` over the asset, `src/viewer/README.md` lines 44–108). CI's only check is a size drift of at most 10% (`ci.yml` lines 2171–2190), which cannot see this: add to the `viewer-web` job, which builds the package anyway, a step that runs `build:embed` and fails when the result differs from the committed asset (or commits it from a scheduled job), so the embedded page cannot fall behind again. 4.6 and 4.12 need the rebuild too. **S**
- **7.4 Make the gates required.** *Verify first* in the repository settings (not readable from the tree): the quality gate of `sonarcloud.yml` and the `tools/dup_report.py` ratchet are advisory until named as required status checks on `master`; 3.5 and 3.10 already say "required" for their own gates. List the gates that are required today in [static analysis](../static_analysis.md) and make the Sonar gate and the duplication ratchet required once 7.1 confirms the two failing ratings are green (the other conditions already pass). **S**

---

---

[← Back to Roadmap overview](../roadmap.md)
