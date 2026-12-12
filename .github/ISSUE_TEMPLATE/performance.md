---
name: Performance issue
about: Report a slow operation, a regression, or excessive memory use
title: "[PERF]"
labels: Needs triage
assignees: ""
---

**What is slow, or uses too much memory?**
The operation or format (for example `read_nastran`, `decimate_volume`) and what you expected.

**Input**
Mesh size (points and cells), format, and a small file or generator script if you can share one.

**Measurements**
Wall time and peak memory, the number of threads, and the parallel backend if you know it (SEQ, OpenMP, TBB). If it is a regression, the last version that was fast.

**Diagnose**
```
pip freeze | grep meshioplusplus
```
