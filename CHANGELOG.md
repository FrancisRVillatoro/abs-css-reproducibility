# Changelog

## v1.1.0 - 2026-12-03

- Adds verification/dcds_uniform_v1_1_0/, the 412-file self-contained verification supplement.
- Preserves the original producer, exact meshes and all 377 central interval-evidence files.
- Includes recorded clean-reproduction results, independent rational coverage and arithmetic auditors, execution logs and English instructions.
- Records current implementation qualifications and the precise boundary-problem scope.
- Adds repro/code/dcds_uniform_figure1.py, which draws the illustrative Figure 1 of the manuscript and checks the closed form of G(p, 0); its curves are not part of the certificate.
- States in README.md which sections of the current manuscript correspond to the appendices named in the supplement guide.
- Updates release metadata and the package auditor; regenerates the complete integrity manifest.
- Performs no new production calculation and leaves the v1.0.0 tag and historical PDE data unchanged.

## v1.0.0 — 2026-10-10 (public release candidate)

- Repacks audited S1 evidence as **code and data only**; explicitly excludes manuscript/supplement sources and rendered figures.
- Preserves the original B1–B7 programs and data byte-for-byte.
- Keeps the recomputed interval spectral evidence and B5 refinements from revision r1.
- Redirects figure generation to ignored `outputs/figures/` and removes LaTeX supplement generation.
- Adds GitHub and Zenodo software citation metadata, license, manifest, and WSL publishing instructions.
- Does not rerun or alter the scientific PDE and interval computations at packaging time.
