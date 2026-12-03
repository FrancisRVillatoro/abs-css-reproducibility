# Absolute CSS: reproducibility code and data

**Version:** 1.1.0 · **Release type:** software and research data · **Date:** 2026-12-03  
**Author:** Francisco R. Villatoro (Universidad de Málaga)

This repository contains **source code, numerical data, finite spectral certificates,
scientific verification scripts and provenance metadata** for research on absolute
Cooper–Shepard–Sodano compactons. Version 1.1.0 adds the complete verification
supplement for the uniform imaginary-axis exclusion result. Earlier simulation
data and their recorded scope remain available for traceability.

**The paper itself is intentionally NOT part of this repository or the Zenodo deposit.**
There is no manuscript PDF, LaTeX source, submitted article, editorial correspondence
or typeset supplementary paper. Plots can be regenerated locally into an ignored folder;
no plot PDF or PNG is committed to the public release.

## Uniform imaginary-axis certificate (v1.1.0)

Start with [the verification README](verification/dcds_uniform_v1_1_0/README.txt).
This self-contained folder includes the original verifier and exact meshes,
recorded clean-rerun evidence, independent coverage and arithmetic auditors,
execution records, English instructions and implementation qualifications.
The associated theorem is F1(p, Omega) > 0 for every p in [1,2] and every
real Omega != 0 in the normalized regular pressure boundary problem.
It does not establish an evolution, semigroup generation or dynamical stability.

The guide in that folder names the parts of the computer-assisted proof as
Appendices A.1 to A.4 of the manuscript. In the current version of the
manuscript they are Sections 3.1 and 3.2 (series, tail bounds and intermediate
frequencies), Section 3.3 (low frequencies), Sections 3.4 and 3.5 (Liouville-WKB
cone) and Appendix B (arithmetic model). The coverage audit is described in
Section 3.6.

The 377 central evidence files are unchanged from v1.0.0. The new material
documents the clean reproduction and its independent checks; it is not a
new parameter scan. The 412-file folder is included directly in the git tree
and therefore in the versioned source archive.

For an exact coverage audit using only the Python standard library:

~~~bash
cd verification/dcds_uniform_v1_1_0
python3 independent_audits/independent_coverage_audit.py evidence_regenerated --out /tmp/css_coverage_v1_1_0.json
~~~

The expected report has all_pass: true. This command checks the stored
enclosures and their coverage; the folder README gives the separate command
for a fresh complete recomputation. Read VERIFIER_SCOPE.txt for the precise
scope of each check. The repository-wide workflows below also retain the
historical PDE data and postprocessing.

Figure 1 of the associated manuscript is drawn by
[repro/code/dcds_uniform_figure1.py](repro/code/dcds_uniform_figure1.py). It sums the
same Frobenius series in binary64 arithmetic, compares the values with 40-digit
sums, with the recorded 75-digit regression values and, at zero frequency, with
the closed form of G(p, 0) proved in the manuscript, and writes the two panels
to outputs/dcds_figure1/, which is not part of the deposit:

~~~bash
python3 repro/code/dcds_uniform_figure1.py
~~~

The curves illustrate the theorem and are not part of the certificate.

## Contents

| Path | Contents |
| --- | --- |
| verification/dcds_uniform_v1_1_0/ | Self-contained uniform-exclusion certificate, clean-rerun evidence and independent auditors |
| repro/code/dcds_uniform_figure1.py | Script that draws Figure 1 of the uniform-exclusion manuscript |
| `repro/code/` | Reproducers and auditors for rigorous spectral verification and numerical postprocessing; B5 extension drivers, interval C backend |
| `repro/inputs/` | Exact rational parameter/frequency subdivision meshes and provenance |
| `repro/results/spectral/` | Recomputed low/direct/WKB finite evidence, primitive tests and coverage audits |
| `repro/results/b5/` | Additional CSS and RH spatial refinement calculations, including recorded unsuccessful attempts |
| `repro/results/analysis/` | Source-derived CSVs, verified diagnostics and figure-plotting data |
| `repro/results/verification_logs/` | Recorded verification logs (not a substitute for a new local rerun) |
| `evidence/` | The extracted **original B1–B7 numerical archives**, with their programs, raw fields, reports and CSVs. Original data bytes are preserved. |
| `EXECUTION_LEDGER.json` | Provenance of additional calculations; failed RH attempts explicitly distinguished from accepted runs |
| `ORIGINAL_ARCHIVE_SHA256.json` | Original B1–B7 archive SHA-256 digests |
| `SOURCE_PROVENANCE.json` | Exact provenance of the repackage and non-scientific output-path adjustments |
| `SHA256SUMS.txt` | SHA-256 manifest for the committed release files; check **before** regenerating outputs |

### Historical reports

The original B1–B7 evidence contains historical reports and preliminary interpretations.
Some were superseded by the final revisions. They are retained **verbatim for traceability**,
not as competing claims. Use the current finite numerical evidence and the recorded controls.

## Reproducing in WSL (Ubuntu or Debian)

The directed floating-point audit expects **Linux x86-64 LP64** with a C compiler that
respects IEC 60559 binary64 directed rounding and shared `libmpfr.so.6` (MPFR 4.2.2
was used to produce this version). **Run this in WSL Linux, not native Windows Python.**

Requirements for Debian/Ubuntu (installed via your operating system, when needed):
`gcc`, `libmpfr6`, `python3`, `python3-venv`, and `git`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r repro/requirements.txt
python scripts/audit_package.py
```

Full scientific verification using the stored PDE fields:

```bash
python repro/code/reproduce.py --workers 3
```

Faster mode: **verify stored spectral coverage, without recomputing the 46,185 interval rectangles**:

```bash
python repro/code/reproduce.py --workers 3 --skip-spectral
```

To repeat the additional **B5 PDE simulations** as well (significantly longer):

```bash
python repro/code/reproduce.py --workers 3 --rerun-pde
```

The default rebuilds the finite interval certificate, checks symbolic and numerical
identities, postprocesses the original and new PDE data, and regenerates plots in
`outputs/figures/`. **It does not generate any manuscript or typeset supplement.**
The original benchmark evidence in `evidence/` is never overwritten.

> **Important:** `reproduce.py` overwrites certain *tracked numerical result files* in
> `repro/results/` during regeneration; that is expected and may make `git status`
> show modifications. Run in a disposable copy if you want to preserve a clean checkout.
> `SHA256SUMS.txt` describes the deposited release *before* such regeneration.

## Rigorous numerical evidence

The finite proof includes 70 low-frequency exponent boxes, 46,185 direct
parameter–frequency rectangles, and 125 high-frequency WKB cone verifications.
The corrected high-frequency enclosure handles the entire angle interval,
including its limiting value at zero. The directed-arithmetic backend includes
binary64/MPFR primitives, checks, exact rational test inputs and high-precision
spot checks. The mathematical meaning of the certificate is explained in the
associated research article; this repository carries the **independent finite
evidence and executable audit**, not the article.

The B5 results include three spatial resolutions for viscosity 0.003,
three for 0.001, and four for 0.0003. Spatial differences are empirical
resolution diagnostics, **not rigorous PDE error bounds**, and the results
do not establish a regularisation-independent long-time scattering limit.

The additional B5 computations were executed in a separate Linux x86-64
working container, **not on the Picasso supercomputer**. That distinction is
recorded in `EXECUTION_LEDGER.json` and `repro/ENVIRONMENT.json`.

## Checking integrity

```bash
python repro/code/check_manifest.py
python scripts/audit_package.py
```

The first command checks the SHA-256 hashes of the exact released files.
The second verifies that this checkout is **code/data-only**, checks the
historical B1–B7 SHA-256 metadata and all submitted new-run ledger hashes,
and validates the Zenodo/GitHub metadata. Neither command needs the internet.

## Citation and release policy

The current source snapshot is prepared for **v1.1.0**. Its public release page is
https://github.com/FrancisRVillatoro/abs-css-reproducibility/releases/tag/v1.1.0
once the release has been published. Zenodo assigns a new version DOI when it
archives that release; no v1.1.0 DOI is assigned or guessed in these sources.

The original **v1.0.0** certificate is archived at
https://doi.org/10.5281/zenodo.23279032. That DOI identifies the previous version,
not the independent-audit additions in v1.1.0.

Both releases contain code, data, certificates and provenance. Manuscript and
editorial files are excluded. The v1.0.0 tag remains frozen. Later metadata
updates on main do not alter an archived release or its source tag.
