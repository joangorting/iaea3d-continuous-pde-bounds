# Literature and Benchmark Comparisons

The target is a guaranteed interval for the continuous principal multiplication factor of three-dimensional ANL-7416 problem 11-A1 under a specified Robin coefficient. A second question is whether the two chosen coefficients lead to distinct radii.

## Benchmark source

[ANL-7416 Supplement 2, BSS-11](https://corephysics.com/benchmarks/anl7416_benchmark11.pdf), 1977, figures on printed pp. 277–278, data on p. 280 and the VENTURE extrapolation on pp. 283 and 285. The public scan has SHA-256 `39c69bec80154ed3fbcc6c2a2e970b0e80fb9a92cd97f91fcce82953b54b229a`. The PDF scan itself is not bundled; all page readings were verified directly against the pinned scan.

The five-place VENTURE extrapolated value **1.02903** (pp. 283, 285) lies below both fine intervals. Subtracting that printed value from the primary endpoints gives 3.41700 and 5.43479 pcm. For the half law the differences are 2.98173 and 5.01965 pcm. Even allowing half a last printed unit (0.5 pcm) leaves the intervals disjoint from that rounding bin. An extrapolation in squared mesh spacing carries no guaranteed error bound here, and no boundary-law attribution or correction of VENTURE is claimed.

## Published numerical comparisons

Published nodal, finite-element and neural-network results on 3D IAEA BSS-11-A1 include:

* **Jadna Mara Santos Mendes, Sérgio Barros Paixão and Sergio de Oliveira Vellozo**, "New 3D Diffusion Code Based on The Nodal Polynomial Expansion", *Brazilian Journal of Radiation Sciences* 08-03A (2020), 01–12, DOI `10.15392/bjrs.v8i3A.1489` ([Table 2](https://www.bjrs.org.br/revista/index.php/REVISTA/en/article/download/1489/665/7972#page=9)): ARROTA and NESTLE report **1.02899**, and IQSBOX reports **1.02911**. That 12 pcm pair spans both fine enclosures; some other rows in the same table lie outside that span.
* **Abdelfattah Y. Soliman**, "Validation of COMSOL Multiphysics® for PWR Power Distribution via 3D IAEA PWR Benchmark Problem", *Proceedings of the 2017 COMSOL Conference in Rotterdam* ([p. 3](https://www.comsol.com/paper/download/442091/soliman%20_paper.pdf#page=3)): reports **1.02934** (COMSOL 5.2), above both fine upper endpoints.
* **Seamplex FeenoX 3D IAEA example**, "Neutron diffusion" ([Section 2](https://www.seamplex.com/feenox/examples/neutron_diffusion.html), specifying $\gamma = 0.4692$): reports **1.02918** (quarter-core) and **1.02912** (eighth-core), both above both fine upper endpoints.
* **Kui Hu, Xiaoyu Wang, Peng Zhang, Yunhuang Zhang, Zhiyuan Feng, Xiang Xiao, Yuan Xu and Yuan Yuan**, "A weak-form discrete physical-residual PINN method for solving multigroup neutron diffusion equations", *Frontiers in Energy Research* 14 (2026), 2005399, DOI `10.3389/fenrg.2026.2005399` ([full text](https://www.frontiersin.org/journals/energy-research/articles/10.3389/fenrg.2026.2005399/full)): reports **1.02896692** for the final PINN stage in **Table 6** (Table 7 prints **1.0289669** and a 3.67 pcm difference) and **1.0290036** for same-mesh $Q_1$ FEM in **Section 3.3**.

Code versions, boundary treatments, mesh resolutions and discretization errors across these external studies have not been reconciled here; any discrepancy cannot be assigned to a single cause here.

## Earlier mathematical work

Related mathematical literature includes:

* David B. Reister, "Optimum Eigenvalue Bounds for Neutron Diffusion and Transport Theory", [*Nuclear Science and Engineering* 51 (1973), 316–323](https://doi.org/10.13182/NSE73-A26608) (DOI `10.13182/NSE73-A26608`), on two-sided multigroup eigenvalue bounds.
* Patrick Ciarlet, Minh Hieu Do and François Madiot, "*A posteriori* error estimates for mixed finite element discretizations of the Neutron Diffusion equations", [*ESAIM: Mathematical Modelling and Numerical Analysis* 57 (2023), 1–27](https://doi.org/10.1051/m2an/2022078) (DOI `10.1051/m2an/2022078`, 2022 online), on guaranteed diffusion error estimators.
* Yonah Conjungo Taumhas, Geneviève Dusson, Virginie Ehrlacher, Tony Lelièvre and François Madiot, "Reduced basis method for non-symmetric eigenvalue problems: application to the multigroup neutron diffusion equations", [*arXiv:2307.05978*](https://arxiv.org/abs/2307.05978) (2023), on nonsymmetric reduced-basis eigenvalue error estimation.

The 2D IAEA problem (11-A2) is a distinct problem: its axial buckling, coercivity cutoff and numerical separation cannot be transferred to 3D 11-A1.

This document summarizes the benchmark source and comparison literature verified for this release. It does not constitute an exhaustive literature search or establish priority; independent peer review remains open.
