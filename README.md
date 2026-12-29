# iaea3d-continuous-pde-bounds v1.0.0

**Anders Houlberg** · ORCID 0009-0001-5943-3957 · anders@ainders.dk

Local computer-assisted enclosure of the continuous principal eigenvalue for ANL-7416 Supplement 2, BSS-11-A1. The numerical certificate concerns the stated diffusion model. It makes no prediction about operating reactors. See the [paper](paper/main.pdf), [proof](PROOF.md), [data](SOURCE.md) and [prior art](PRIOR_ART.md).

| Robin coefficient | n | Lower | Upper | Absolute width in pcm | Coarse/fine |
|---|---:|---:|---:|---:|---:|
| 0.4692 primary | 8 | 1.0289527941 | 1.0292056594 | 25.28653 | |
| 0.4692 primary | 16 | 1.0290641700 | 1.0290843479 | 2.01779 | 12.53179 |
| 1/2 separate | 8 | 1.0289480227 | 1.0292021045 | 25.40818 | |
| 1/2 separate | 16 | 1.0290598173 | 1.0290801965 | 2.03792 | 12.46770 |

One pcm here is an absolute change of 0.00001 in k. The fine intervals overlap by 1.60265 pcm. The continuous comparison proves strict ordering, k(0.4692) > k(1/2), independently of the meshes. No size of the strict shift is certified.

## Complete local replay

Run from the unmodified release on little-endian macOS arm64 with Apple clang++ supporting C++20 and the elementwise nearbyint builtin, CommonCrypto, Swift with PDFKit, cached Tectonic 0.17.0, Python 3.12 and the packages pinned in requirements.txt. The six tool binaries in lean/tools.tsv are checked by SHA-256. Defaults for LEAN_BIN and IAEA_DEPS are the local v4.36.0 toolchain bin directory and ~/venvs/iaea3d. All dependencies must already be present. No package manager, network, external directory, absolute project path or raw scan is used.

```sh
OMP_NUM_THREADS=4 ./verify_all.sh
```

The six stages check the inventory, run four Lean checks, compile and run the controls, reproduce the paper twice, regenerate all numerical records, then repeat the inventory check. All build output goes to a private temporary directory. Each numerical subprocess runs separately. The log gives elapsed seconds and peak RSS in bytes from macOS time -l. Original witness generation is excluded from replay. Compare the manifest digest with an independently held copy before relying on the inventory. Self-consistency alone does not establish provenance.

## What is checked

* **A** uses a map, rational condensed matrices, packed 64-column panels with compensated integer rounding, a shared oriented normal face, exact signed 128-bit sums and Python fractions. The entire computation is repeated with ASan and UBSan on the C++ checkers. All builds define NDEBUG.
* **B** uses nested width profiles, a 29-coordinate rational matrix with scalar condensation, a distinct elimination order, 48-column integer panels, explicit normal comparisons between neighbors and exact signed 128-bit sums. Arb encloses the weighted sums, square roots and quadratic root at 256 bits. Each verifier reconstructs geometry, matrix, fluxes, integration and endpoint decisions from its own sources. Neither imports the other's code. Both must reproduce all 436 keyed rows per case and the same outward scalar bounds and ticks.
* The index mesh is independent of both integration meshes. Both implementations count 89,013 negatives against an allowance of 89,013 at k₀ = 1.021 for each law. The local element has one constraint. Counts and final pivots are stored in records. The two orderings and scales yield different final pivots.
* Lean 4.36.0 checks 21 named theorems with import Init, a fresh check and two external kernels. The export allows only propext and Quot.sound. See the last section of PROOF.md for the analytic and computational trust boundary. The 18,755,584-cell fine integration and large inertia computation remain external.
* The controls exercise malformed records and altered numerical, proof and paper inputs. Some faults, including asymmetric fields and nonzero axis flux, are unrepresentable in the packed format. The fault harness invokes the production invariants on those corrupt in-memory values.

## Verification scope

Two independent exact implementations (A and B) were developed in the same project with shared design access; a blind, different-author, paper-only reimplementation remains open.

No Linux x86-64 host was available for a measured second-platform replay. The script `audit/linux_numeric.sh` is provided for a numerical cross-check on Linux x86-64 with Clang, OpenSSL, GNU time and the pinned Python dependencies; it has not been executed on Linux. Exhaustive external literature checking and independent peer review remain open. No priority claim is made. AI assistance included implementation, analysis, tests and drafting; see the disclosure in the paper.
