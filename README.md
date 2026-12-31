# iaea3d-continuous-pde-bounds v2.0.0

**Anders Houlberg** · ORCID 0009-0001-5943-3957 · anders@ainders.dk

Local computer-assisted enclosure of the continuous principal eigenvalue and certified quantitative Robin boundary-law shift for ANL-7416 Supplement 2, BSS-11-A1. The numerical certificate concerns the stated diffusion model. It makes no prediction about operating reactors. See the [paper](paper/main.pdf), [proof](PROOF.md), [data](SOURCE.md) and [prior art](PRIOR_ART.md).

| Robin coefficient | n | Lower | Upper | Absolute width in pcm | Coarse/fine |
|---|---:|---:|---:|---:|---:|
| 0.4692 primary | 8 | 1.0289527941 | 1.0292056594 | 25.28653 | |
| 0.4692 primary | 16 | 1.0290641700 | 1.0290843479 | 2.01779 | 12.53179 |
| 1/2 separate | 8 | 1.0289480227 | 1.0292021045 | 25.40818 | |
| 1/2 separate | 16 | 1.0290598173 | 1.0290801965 | 2.03792 | 12.46770 |

One pcm here is an absolute change of 0.00001 in k. Although the two fine intervals overlap by 1.60265 pcm, reserving the fast-group Robin boundary energy in the auxiliary coercivity certificate yields direct boundary-trace error bounds and proves the **certified quantitative continuous-PDE shift theorem** on the exact same frozen `.i40` witnesses:

```
k(0.4692) - k(1/2) > 1.517073 × 10⁻⁶ = 0.1517073 pcm > 0.15 pcm
```

## Complete local replay

Run from the unmodified release on little-endian macOS arm64 with Apple clang++ supporting C++20 and the elementwise nearbyint builtin, CommonCrypto, Swift with PDFKit (or Poppler `pdftotext -layout` where installed), cached Tectonic 0.17.0, Python 3.12 and the packages pinned in `requirements.txt`. The six tool binaries in `lean/tools.tsv` are checked by SHA-256. Defaults for `LEAN_BIN` and `IAEA_DEPS` are the local v4.36.0 toolchain bin directory and `~/venvs/iaea3d`. All dependencies must already be present. No package manager, network, external directory, absolute project path or raw scan is used.

```sh
OMP_NUM_THREADS=4 ./verify_all.sh
```

The six stages check the inventory (ignoring a top-level `.git` directory if present), run four Lean checks (three independent kernels), compile and run all negative controls, reproduce the paper twice byte-identically, regenerate all numerical records (reserved-boundary-energy matrices and inertia counts, single-law residuals, cross-law boundary integrals with direct exact-rational A = B comparison and 256-bit Arb containment, and outward-rounded endpoints and quantitative shift), then repeat the inventory check. All C++ workers honor `OMP_NUM_THREADS` clamped to `[1, 4]` (default `4`). All build output goes to a private temporary directory. Each numerical subprocess runs separately. The log gives elapsed seconds and peak RSS in bytes from macOS `time -l`. Original witness generation is excluded from replay; all 118 `witness/*.i40` files are bit-for-bit identical to v1.0.0. Compare the manifest digest with an independently held copy before relying on the inventory. Self-consistency alone does not establish provenance.

## What is checked

* **A** uses a map, rational condensed reserved-boundary-energy matrices, packed 64-column panels with compensated integer rounding, a shared oriented normal face, exact 2D shifted Legendre modal cross-law boundary integration, exact signed 128-bit sums and Python fractions. The entire C++ computation (inertia, residuals, and cross-law boundary integration) is repeated with ASan and UBSan. All builds define `NDEBUG`.
* **B** uses nested width profiles, a 29-coordinate rational reserved-boundary-energy matrix with scalar condensation, a distinct elimination order, 48-column integer panels, explicit normal comparisons between neighbors, direct 2D tensor-product Q₂ nodal mass cross-law boundary integration, and exact signed 128-bit sums. Arb encloses the weighted sums, square roots, quadratic root, two-ball lower bound, and quantitative shift at 256 bits. Each verifier reconstructs geometry, matrix, fluxes, integration, cross-law traces, and endpoint/shift decisions from its own sources. Neither imports the other's code. Both must reproduce all 436 keyed residual rows per case, exact cross-law boundary integrals, and the exact same 5-line `bounds.tsv`.
* The index mesh is independent of both integration meshes. Removing only the fast-group Robin boundary term from the auxiliary coercivity certificate leaves both implementations counting 89,013 negatives against an allowance of 89,013 at k₀ = 1.021 for each law, with strictly positive final border pivots (A: `4186884278` / `4186018000`; B: `147636636947` / `147610415738`), proving the strengthened coercivity inequality b_{k,γ}(u,u) ≥ (k−k₀)Aγ[u] + k₀γ‖Tr u‖²_{L²(Γ)} on W.
* Lean 4.36.0 checks 26 named theorems (including `shiftJoined`, which applies `shiftCert` directly to `shiftLowerBound`) with `import Init`, `set_option autoImplicit false`, a fresh `leanchecker` check, and two external kernels (`nanoda_bin` and `con-ron --verified`). The export allows only `propext` and `Quot.sound`. See the last section of `PROOF.md` for the exact theorem statements and the analytic and computational trust boundary. The elementary real-variable deductions, 18,755,584-cell fine integration, 288,768-face cross-law integration, and large inertia computation remain external.
* The controls exercise malformed records and altered numerical, reserved-inertia, trace-bound, cross-law, quantitative-shift, proof, and paper inputs. Some faults, including asymmetric fields and nonzero axis flux, are unrepresentable in the packed format. The fault harness invokes the production invariants on those corrupt in-memory values.

## Verification scope

Two independent exact implementations (A and B) were developed in the same project with shared design access; a blind, different-author, paper-only reimplementation remains open.

No Linux x86-64 host was available for a measured second-platform replay. The script `audit/linux_numeric.sh` is provided for a numerical cross-check on Linux x86-64 with Clang, OpenSSL, GNU time and the pinned Python dependencies; it has not been executed on Linux. Exhaustive external literature checking and independent peer review remain open. No priority claim is made. AI assistance included implementation, analysis, tests and drafting; see the disclosure in the paper.
