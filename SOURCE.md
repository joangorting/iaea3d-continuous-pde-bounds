# Source Specification Freeze — 3D IAEA PWR Benchmark (ANL-7416 BSS-11-A1)

Public scan `https://corephysics.com/benchmarks/anl7416_benchmark11.pdf`, SHA-256
`39c69bec80154ed3fbcc6c2a2e970b0e80fb9a92cd97f91fcce82953b54b229a`.
ANL-7416 Supplement 2, BSS-11 figures 1–2 and Problem 11-A1, printed pages 277–280 (PDF sheets 5–8). Checked against the scan. Use the printed decimals exactly. No axial buckling. Length in cm, D in cm, other constants in inverse cm.

|Region|D1|D2|S|abs1|b = abs2|F = nu f2|
|---|---:|---:|---:|---:|---:|---:|
|1 fuel 1|1.5|0.4|0.02|0.01|0.08|0.135|
|2 fuel 2|1.5|0.4|0.02|0.01|0.085|0.135|
|3 fuel 2 + rod|1.5|0.4|0.02|0.01|0.13|0.135|
|4 reflector|2.0|0.3|0.04|0|0.01|0|
|5 reflector + rod|2.0|0.3|0.04|0|0.055|0|

Fast removal a = abs1 + S. Fast fission zero. Quarter map north to south, left to right, at z = 190. Both axes have cuts at 0,10,30,50,70,90,110,130,150,170. Dots are absent.

```
4444.....
111444...
2211144..
22221144.
32223114.
222222144
222222114
222222214
322232214
```

Take the interior of the closed union. Extrude this footprint through 0–380. Below 20 everything is 4. From 20 to 360 use the map with assembly 18 (30–50 on both axes) switched from 2 to 3 above 280. Above 360 all rod footprints (map 3 and assembly 18) are 5, all else 4. Full rods have quarter centres in {0,80}². Quarter area 24100, active fuel section 17700, giving 177 full assemblies on reflecting. Retain the stepped 20 cm radial reflector and both axial reflectors. No z reflection. Zero normal derivative on both axes. Exploit x,y interchange by identifying reflected variables on the quarter, including diagonally cut orbits. Both groups have D ∂n u + γu = 0 on all exposed surfaces. Primary γ = 1173/2500 (p. 280 finite-difference reading). Separate γ = 1/2 (P1 zero inward partial current u/4 + D ∂n u/2 = 0). No attribution of either implementation to VENTURE.
