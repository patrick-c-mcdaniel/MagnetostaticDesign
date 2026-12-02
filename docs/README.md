# Project documentation

This folder holds the user documentation (`index.md`, `quickstart.md`, `examples.md`,
`api/`, built into a site with `mkdocs build` from the repository root) and the documents
tracking the MATLAB → Python rewrite, one per phase.

| Phase | Document | Status |
|---|---|---|
| 1. Understand the existing MATLAB code | [01_findings.md](01_findings.md) | done |
| 2. Requirements for the Python version | [02_requirements.md](02_requirements.md) | decisions recorded |
| 3. Incremental plan with validation steps | [03_plan.md](03_plan.md) | done; each milestone's results are recorded there |
| 4. Execution | one branch per plan step; milestone summary notebooks in `examples/milestones/` | M0 to M6 done (v0.1.0) |

Unresolved discrepancies between Python, COMSOL and the thesis: [mismatches.md](mismatches.md).

Decisions are recorded in the phase docs and summarized in [`../CLAUDE.md`](../CLAUDE.md).
