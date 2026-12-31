# Data layout and reproduction

## Witness archive

The self-contained release includes the exact same 118 little-endian signed int40 chunks as v1.0.0, totaling 3,828,698,640 bytes. The largest is 44,678,720 bytes. Each is listed separately in MANIFEST.sha256. A source-only repository can omit witness/ and retain the manifest. A companion data archive should contain the witness/ subtree with these exact names. Extract it under the release root before running verify_all.sh. A source-only copy cannot pass the full replay. No archive or remote service is contacted by the script.

Names are n_gamma_chunk.i40, with gamma in ten-thousandths and chunk numbers starting at zero. Each chunk covers up to sixteen consecutive Q₂ nodal planes, starting at an even plane. For plane z, enumerate y from 0 to 34n, then x from y to 34n. Store a node if it belongs to the closed occupied footprint. On this downward-closed map the cell immediately below and to the left, clipped at the axes, decides membership. Each record is four signed five-byte two's-complement integers in x,p,y,q field order. Divide nodes by 2³⁶. After an odd plane store the cell potentials of layer (z−1)/2 in the analogous y-major order with x≥y, omitting absent cells. Divide potentials by 2⁴⁴. Reconstruct the other half by transposition without changing field order. There is no z reflection. The centres are frozen in the residual headers.

The supplied chunks are the verification inputs. For provenance only, generator/pack.cpp converts the four floating-point pair files (hashes in generator/PAIRS.sha256) in a separate working directory. It rounds the shared fields, solves a graph balance problem, and stores the rounded cell potentials. From a working directory containing copies or read-only symlinks to the pairs, set REL to the absolute path of this release and use

```sh
shasum -a 256 -c "$REL/generator/PAIRS.sha256"
clang++ -O3 -std=c++20 -ffp-contract=off "$REL/generator/pack.cpp" -o pack
mkdir witness
for n in 8 16; do
  for g in 4692 5000; do ./pack "$n" "$g" "$PWD/witness" || exit 1; done
done
grep '  witness/' "$REL/MANIFEST.sha256" | shasum -a 256 -c -
```

This optional packing step uses much more memory and can depend on floating-point behavior. The compact witnesses themselves avoid any reliance on reproducing that solver. Exact deterministic normal regeneration, with no disk face file, is specified in PROOF.md. A uses three nodal planes, two transformed slabs, two axial face planes and the current lateral faces. B holds three transformed slabs and compares both incident normal arrays explicitly.

## Closed numerical records

The file prefix A or B identifies the checker, followed by gamma in ten-thousandths (or `cross` for the fine cross-law boundary integral). A `.mat` file is a newline-terminated ASCII header and exactly 148120 payload bytes for the reserved-boundary-energy local element form (fast-group Robin omitted on exposed faces; thermal Robin and negative trilinear boundary terms retained). Order is zone, volume then x-low, x-high, y-low, y-high, z-low, z-high blocks, then rows and columns. Each block contains 23 by 23 little-endian signed int64 entries. Within a block the variables are the two groups of seven means (cell then faces), eight trilinear nodes with x bit fastest and one border. A `.idx` file is one canonical ASCII line. Both headers bind type, checker, `reserved`, cutoff in thousandths, gamma, horizontal and axial subdivisions (3,4), SHA-256 of SOURCE.md and the 11 counts below. The index appends orbit count, active dimension, trilinear dimension, negative count, scaled border pivot and maximum front. Compiled body digests prevent relabeling. Both rational builders regenerate the payloads.

A `.8` or `.16` residual file begins with type, checker, cutoff, gamma, n, centre in 10⁻¹⁰ units and the source digest. Next is counts followed by 11 integers, the 436 unique ordered rows described in PROOF.md, and an end marker. The signed six-value rows use x², p², xp, yq, xq, py for products, x,p,y,q for individual norms and fast,thermal for combined norms. Unused slots are zero. The only possible Robin keys are lateral zone 4 and axial zones 4 and 5.

The cross-law boundary files `Across.16` and `Bcross.16` begin with `cross`, checker (`A` or `B`), cutoff (`1021`), `4692`, `5000`, `16`, and the source digest, followed by `counts 165376 123392`. `Across.16` lists 18 ordered modal rows `(zone, face_type, weight, x'p, x'^2, p^2)` for `(zone, face_type) ∈ {(4,4),(4,5),(5,5)}` and `weight ∈ {1,3,5,9,15,25}` (denominator `36²·2⁷²·weight`). `Bcross.16` lists 3 ordered direct nodal mass rows `(zone, face_type, x'p, x'^2, p^2)` (denominator `900·2⁷²`). Both end with `end`. The accepted bytes for every record are fixed by `a/pins` or `b/pins` and the full release manifest. Both endpoint/shift computations consume the regenerated records. No saved record is a substitute for redoing its calculation.

The 11 counts are the five zone populations followed by interior faces, lateral Robin faces, axial Robin faces, axis faces, partial tips at 280 and full rod lower tips at 20. All are quarter totals before diagonal folding.

| Mesh | Zones 1–5 | Interior | Lateral | Axial | Axes | Partial | Full |
|---|---|---:|---:|---:|---:|---:|---:|
| 3,4 | 34272 67968 6084 56052 468 | 484611 | 7752 | 4338 | 7752 | 36 | 81 |
| 8 | 487424 966656 86528 797184 6656 | 6976576 | 41344 | 30848 | 41344 | 256 | 576 |
| 16 | 3899392 7733248 692224 6377472 53248 | 56039680 | 165376 | 123392 | 165376 | 1024 | 2304 |

The two fine residuals each cover 18,755,584 cells and 288,768 Robin faces; the cross-law boundary integrators cover all 288,768 Robin faces. Every crossing at the partial tip is interior. The three-dimensional count has no special edge or corner terms.
