# exact_benchmarks

Analytical Exact Solutions for Rigid Pendulum, \(\nabla B\) Drift, and Toroidal Gyromotion (Zero-Dependency C & Standard Python).

This repository provides completely self-contained reference implementations of analytical exact solutions in classical mechanics and plasma physics. Designed as high-precision benchmarks for numerical ODE/PDE integrators (such as Runge–Kutta–Fehlberg schemes), all codes rely **strictly on standard libraries** (`gcc` with `<math.h>`, and standard Python `math` with zero third-party dependencies such as GSL, NumPy, or SciPy).

## Overview of the Four Benchmark Themes

1. **`01_rigid_pendulum/` — Rigid Pendulum Exact Solution**:
   * Solves $\frac{d^2\Phi}{d\theta^2} + \sin\Phi = 0$ ($\theta = \omega_0 t$) across both libration ($m > 1$) and rotation ($0 < m < 1$) regimes using complete/incomplete elliptic integrals $K(m), F(\phi \mid m)$ and Jacobi elliptic functions $\mathrm{sn}, \mathrm{cn}, \mathrm{dn}$ computed via the arithmetic–geometric mean (AGM).
2. **`02_grad_b_drift/` — Exact $\nabla B$ Drift in a Linear Magnetic Gradient**:
   * Exact trajectory $(x(\theta), y(\theta))$, cycle-averaged drift velocity $V_D / V_0$, and weak-field-side mean displacement $\langle \overline{x(t,\Phi_0)} \rangle_{\Phi_0} = \rho_0^2 / L_B$ for a charged particle starting at the origin $(0,0)$ in $B_Z(x) = (1 - x/L_B)B_0$ with $\varepsilon = r_L / L_B$ and clockwise-positive phase angle $\Phi$ from the $y$-axis:
     $$\frac{V_D}{V_0} = 1 - \frac{2}{m}\left(1 - \frac{E(m)}{K(m)}\right) \quad (0 < m < 1), \qquad \frac{V_D}{V_0} = \frac{2E(1/m)}{K(1/m)} - 1 \quad (m > 1)$$
   * Captures the exact drift reversal point at $m \approx 1.210406$ and recovers the guiding-center approximation $V_D / V_0 \approx -m/8 = -\varepsilon/2$ as $m \to 0$.
3. **`03_tokamak_rz/` — Exact Integral & Canonical Hamiltonian Solution in Axisymmetric Toroidal Magnetic Fields ($R$-$Z$-$\varphi$)**:
   * Formulates gyromotion in $B_\varphi(R) = B_0 R_0 / R$ as a 1D canonical Hamiltonian system with generalized coordinate $\Phi$, conjugate momentum $R = R_0 \cos\chi_0 / \cos\chi$, and conserved $Z$-canonical momentum (Hamiltonian):
     $$H(\chi, \Phi) \equiv v_0 \sin\chi \cos\Phi + v_B \ln R = \text{const} \quad \Longleftrightarrow \quad \ln\frac{\cos\chi}{\cos\chi_0} = \varepsilon(\sin\chi\cos\Phi - \sin\chi_0\cos\Phi_0)$$
   * Solves $\chi(\Phi)$ via Newton–Raphson iteration, evaluates exact 3D trajectories $(\theta, R/R_0, Z/R_0, \varphi)$ via composite Gauss–Legendre / Simpson quadrature, and tracks machine-precision conservation errors in both kinetic energy $|\Delta E_{\mathrm{kin}}/E_0|$ and canonical $Z$-momentum $|\Delta H|$.
4. **`04_bessel_pitch/` — Exact Series Solution at Pitch Angle $\chi_0 = \pi/2$**:
   * Evaluates the exact time evolution $-\omega_0 t$, radial excursion $R(t)/R(0)$, vertical drift $Z(t)$, exact cyclotron period $T = e^{\varepsilon\cos\Phi_0} I_0(\varepsilon) T_0$, exact drift velocity $V_D = -(I_1(\epsilon)/I_0(\epsilon)) V_0$, and initial-phase-averaged radial shift $\langle \overline{R} \rangle_{\Phi_0} = R_0 I_0(2\varepsilon) \simeq R_0 + \rho_0^2 / R_0$ using modified Bessel functions of the first kind $I_n(\varepsilon)$ via Miller's backward recurrence.

## Repository Structure

```text
exact_benchmarks/
├── Makefile                 # Builds all C benchmark executables (-lm only)
├── README.md                # Documentation and mathematical formulations
├── CITATION.cff             # Citation metadata for GitHub / Zenodo
├── LICENSE                  # GNU General Public License v3.0 (GPL-3.0)
├── 01_rigid_pendulum/       # Theme 1: pendulum_exact.c, pendulum_exact.py
├── 02_grad_b_drift/         # Theme 2: grad_b_exact.c, grad_b_exact.py, plot_grad_b.plt
├── 03_tokamak_rz/           # Theme 3: tokamak_rz_exact.c, tokamak_rz_exact.py, plot_tokamak_3d.plt, plot_tokamak_errors.plt
└── 04_bessel_pitch/         # Theme 4: bessel_pitch_exact.c, bessel_pitch_exact.py
```

## Requirements

* **C Implementation**: `gcc` (or any ANSI/C99 compiler with standard `<math.h>`).
* **Python Implementation**: Python 3.x (uses only the built-in `math` module).
* **Visualization (Optional)**: `gnuplot` (for `.plt` scripts).

## Building and Running

Compile all C executables from the repository root:

```bash
make all
```

Run both the C and standard Python implementations to generate reference `.dat` tables:

```bash
./01_rigid_pendulum/pendulum_exact && python3 01_rigid_pendulum/pendulum_exact.py
./02_grad_b_drift/grad_b_exact     && python3 02_grad_b_drift/grad_b_exact.py
./03_tokamak_rz/tokamak_rz_exact   && python3 03_tokamak_rz/tokamak_rz_exact.py
./04_bessel_pitch/bessel_pitch_exact && python3 04_bessel_pitch/bessel_pitch_exact.py
```

To clean compiled binaries and generated data files:

```bash
make clean
```

## Author, Citation & License

* **Author**: Shun-ichi Oikawa (及川 俊一), Invited Teacher, Faculty of Engineering, Hokkaido University, Sapporo 060-8628, Japan
* **Contact**: oikawa@qe.eng.hokudai.ac.jp
* **ORCID**: https://orcid.org
* **Zenodo Archive**: DOI 10.5281/zenodo.25508411
* **License**: GNU General Public License v3.0 (GPL-3.0) — see the `LICENSE` file for details.
