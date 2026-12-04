# A Mechano-Electrochemical Phase-Field Model for Lithium Dendrite Evolution

**M.Tech. Thesis** — Department of Materials Engineering, Indian Institute of Science (IISc) Bengaluru  
**Author:** Syed Muhammed Arifulla Hussaini | **Advisor:** Prof. Abhik Choudhury (May 2026)

---

## Overview
`phaseFieldElectroMechano` is a custom **coupled 4-field phase-field solver** built in **OpenFOAM v8 (C++)** using the **Finite Volume Method (FVM)**. It resolves transient dendritic electrodeposition alongside electrodeposition-induced volumetric expansion (eigenstrain) and mechanical stress localization under plane-strain linear elasticity.

## Governing Physics (Grand Potential Formulation)
1. **Phase-Field Evolution ($\xi$):** Modified Allen–Cahn equation with surface-energy anisotropy $a(\mathbf{n})$, nonlinear **Butler–Volmer kinetics**, and elastic strain-energy coupling ($\partial f_{\text{els}}/\partial \xi$).
2. **Ion Transport ($\mu$):** Chemical-potential-based Nernst–Planck diffusion with susceptibility factor $\chi$ and phase-interpolated diffusivity.
3. **Electrostatics ($\phi$):** Charge-conservation Poisson equation $\nabla \cdot (\sigma_{\text{eff}}(\xi)\nabla\phi) = nFC_m^s\,\partial\xi/\partial t$.
4. **Mechanical Equilibrium ($\mathbf{u}, \boldsymbol{\sigma}$):** Iterative solid-displacement solver ($\nabla \cdot \boldsymbol{\sigma} = 0$) driven by Vegard/eigenstrain $\varepsilon_{ij}^* = \Lambda_i h(\xi)\delta_{ij}$ and phase-interpolated Lamé parameters.

## Simulation Setup
- **Domain & Mesh:** $200 \times 200\ \mu\text{m}$ 2D cell discretized on a **$400 \times 400$ structured grid** ($\Delta x = \Delta y = 1$, non-dimensionalized) with a $5\ \mu\text{m}$ Li nucleation protuberance.
- **Linear Solvers:** Tuned `GAMG`, `PCG`, and `PBiCGStab` solvers, relaxation factors, and discretization schemes for stable multiphysics convergence.

## Key Parametric Studies & Findings
| Parameter | Range Investigated | Key Physical Finding |
| :--- | :--- | :--- |
| **Anisotropy Strength ($\delta$)** | $0.01 - 0.10$ | Higher $\delta$ produces sharper tips and pronounced side-branching; lower $\delta$ yields rounded morphologies. |
| **Overpotential ($\eta$)** | $-0.35\text{ V}$ to $-0.45\text{ V}$ | Transitions from stable planar growth ($-0.35\text{ V}$) to unstable tip-dominated dendritic branching ($-0.45\text{ V}$). |
| **$\text{Li}^+$ Diffusivity ($D_l$)** | $0.79 - 3.197 \times 10^{-10}\text{ m}^2\text{ s}^{-1}$ | Lower diffusivity amplifies concentration polarization and accelerates needle-like dendritic growth. |
| **Electrolyte Modulus ($E_e$)** | $0.5, 1.0, 2.0\text{ GPa}$ ($E_{\text{Li}} = 7.8\text{ GPa}$) | Stiffer electrolytes suppress lateral branching but induce a **"wedge effect"**, sharply localizing von Mises stress ($\sigma_{eq}$) at the advancing dendrite tip. |
| **Poisson's Ratio ($\nu_e$)** | $0.2, 0.3, 0.4$ | Higher $\nu_e$ broadens the mechanically affected zone and redistributes interfacial stress. |

## Stack
`OpenFOAM v8 (C++)` · `Finite Volume Method (FVM)` · `ParaView` · `Linux (Ubuntu)`
