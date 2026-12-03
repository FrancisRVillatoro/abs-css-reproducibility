VERIFICATION SUPPLEMENT
Uniform imaginary-axis exclusion for a compacton pressure boundary problem
Francisco R. Villatoro
28 November 2026

Purpose
-------
This supplement contains the original executable verifier, exact input meshes,
regenerated interval evidence and independent auditors for the theorem

  F1(p, Omega) > 0 for all p in [1, 2] and all real Omega != 0.

F1 is the sign functional of the normalized regular pressure branch defined
in the accompanying manuscript. The analytical reductions, recurrence estimates
and invariant-cone argument are proved in the paper, especially Appendix A.
These files supply the finite computation that completes that proof.
No evolution-generation or stability conclusion is asserted.

Contents
--------
source_certificate/       Original producer, exact meshes and source license.
evidence_regenerated/     Recorded low-, finite- and high-frequency evidence.
independent_audits/       Coverage, arithmetic, environment and symbolic auditors.
provenance/               Source and clean-reproduction provenance.
logs/                     Recorded verification logs.
reproducir_certificado.py Driver for a fresh reproduction.
resultado_certificado.json Recorded final certificate summary.

The finite evidence contains 70 low-frequency boxes, 46,185 finite-frequency
rectangles and 125 WKB certificates, including 256,000 remainder cells.
There are 377 central files: low.csv, direct_all.csv, 125 direct CSV files,
125 WKB JSON files and 125 remainder CSV files. Three other JSON files record
aggregate, primitive and point checks. The 377 central files agreed byte for
byte with the original certificate in the recorded clean reproduction and
are preserved without modification in this supplement.

Package integrity
-----------------
From this directory, verify the supplied manifest before running optional
checks that rewrite their own recorded JSON:

  sha256sum --quiet -c SHA256SUMS.txt

The manifest covers all supplied files except itself. No error output and
exit status zero indicate matching bytes. This is an integrity check, not
a verification of the mathematical theorem.

Quick audit of stored evidence
------------------------------
From the directory containing reproducir_certificado.py:

  python3 independent_audits/independent_coverage_audit.py evidence_regenerated --out coverage_local.json

This needs only the Python standard library. A successful report has all_pass:
true. It checks exact rational coverage, strict finite positivity, Taylor-tail
prerequisites, conservative cone inequalities, aggregation of remainder cells
and agreement of the aggregate direct CSV with the individual files. It does
not reevaluate the producer's recurrence or WKB-remainder enclosures.

The auditor counts 376 independent proof files. It separately checks
direct_all.csv as a redundant aggregate, bringing the central-file count to 377.

Fresh full reproduction
-----------------------
Use Linux x86-64 with LP64, gcc, CPython 3, NumPy, SymPy, mpmath and the MPFR
shared runtime library. The recorded environment is detailed in
provenance/rerun_environment.json: CPython 3.12.14, NumPy 2.3.5, SymPy 1.14.0,
gcc 14.2.0. MPFR 4.2.2 is recorded in the independent primitive audit JSON.
Native Windows Python is outside the supported ABI;
WSL Linux x86-64 is appropriate.

  python3 reproducir_certificado.py --workers 3 --output fresh_reproduction

Choose a new output directory. The driver refuses to overwrite an existing one.
It copies the original producer and exact input meshes, compiles the C backend,
recomputes every interval, runs the original checks and independent coverage
auditor, and compares central output files with the supplied reference evidence.
Stored numerical bounds are not used as inputs to the recomputation.

Inspect fresh_reproduction/phase2_reproduction_summary.json. In the recorded
arithmetic environment the expected values are:

  all_numerical_checks_passed: true
  coverage: true
  core_files: 377
  core_files_byte_identical_to_delivered_evidence: 377

Inspect the last two values explicitly: the driver reports byte differences
but does not treat them as a separate automatic failure condition. Execution
logs appear in fresh_reproduction/audit_logs/. Byte identity across different
compiler and runtime versions is not promised.

Additional arithmetic and symbolic checks
----------------------------------------
Use a disposable copy of this supplement because the following optional command
builds binaries and rewrites its own audit JSON. It requires g++ with C++17
support. Run Python without optimization:

  env -u PYTHONOPTIMIZE python3 independent_audits/run_extra_checks.py

Recorded results include 40,000 exact-rational tests of C primitives, 7,319
rational conversions, 3,000 MPFR endpoint comparisons, floating-point environment
checks and symbolic identities. Point checks in the original verifier are
regression tests; uniform coverage comes from intervals and analytical estimates.

Proof-to-file guide
-------------------
Appendix A.1: iv_problem, major, tailbound and iv_solve in interval_core.c;
coeffs and Problem.solve in spectral_verify.py; direct/*.csv and direct_all.csv.

Appendix A.2: iv_low in interval_core.c, Problem.low in spectral_verify.py,
and low.csv.

Appendix A.3: high in spectral_verify.py, iv_wkb_bound in interval_core.c,
and high/p_*.json with high/p_*_remainder.csv.

Appendix A.4: directed binary64 primitives in interval_core.c and directed MPFR
endpoints in mpfr_bounds.py. Independent primitive and environment controls
are in independent_audits/arithmetic/ and fenv_binary64_test.cpp.

The coverage auditor is independent_audits/independent_coverage_audit.py.
Symbolic and point controls are check_analytic_reductions.py and
source_certificate/repro/code/check_symbolic_and_points.py.

Scope and implementation qualifications
---------------------------------------
See VERIFIER_SCOPE.txt. In particular, the quick audit is not an independent
recomputation of all recurrence and remainder enclosures; MPFR precision checks
use the same MPFR implementation; and the original producer is written for
the documented arithmetic environment and bounded certificate inputs.
Those qualifications remain part of this supplement.

Provenance and license
----------------------
The original source and data are identified in the paper by version 1.0.0,
DOI https://doi.org/10.5281/zenodo.23279032, and commit
532047a9ff213397c0cb71f9bd0735dd328b7e68.
The public versioned source is also available at
https://github.com/FrancisRVillatoro/abs-css-reproducibility/releases/tag/v1.0.0
The original archive MD5 is f4410ef957bfca37b7745ec72aa1611e.
The source license is preserved in source_certificate/LICENSE.

Logs and provenance files describe the completed clean reproduction. Paths and
times in them are historical records, not results from the reader's computer.
The complete source/data deposit includes earlier PDE simulations; those data
are not needed for this certificate.

This review supplement retains 409 original files selected from the 429-file
verification dossier. Omitted items are historical repository snapshots,
redundant comparison logs/results and internal working notes. The scientific
limitations from those notes are retained in VERIFIER_SCOPE.txt. All executable
auditors, the original producer, exact meshes and 377 central evidence files
are preserved. The complete dossier retains all original files for traceability.

