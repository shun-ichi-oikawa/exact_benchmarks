import math

def bessel_in_table(n_max, x):
    if x == 0.0:
        return [1.0] + [0.0] * n_max
    m_start = n_max + int(20 + 2.5 * abs(x))
    vals = [0.0] * (m_start + 2)
    vals[m_start] = 1e-30
    for k in range(m_start, 0, -1):
        vals[k - 1] = (2.0 * k / x) * vals[k] + vals[k + 1]
    norm = vals[0] + 2.0 * sum(vals[2 : m_start + 1 : 2])
    scale = math.exp(x) / norm
    return [v * scale for v in vals[: n_max + 1]]

def main():
    eps = 0.2
    Phi0 = 0.0
    N_terms = 25

    I_tbl = bessel_in_table(N_terms + 2, eps)
    I0, I1 = I_tbl[0], I_tbl[1]
    exp_factor = math.exp(eps * math.cos(Phi0))
    T_ratio = exp_factor * I0
    VD_V0 = -I1 / I0

    with open("04_bessel_pitch/bessel_pitch_orbit_py.dat", "w") as f:
        f.write(f"# eps = {eps:.6f}, Phi0 = {Phi0:.6f}, T/T0 = {T_ratio:.10f}, VD/V0 = {VD_V0:.10f}\n")
        f.write("# Phi  omega0*t  R/R0  (Z0-Z)/rho0\n")
        N_pts = 400
        Phi_max = 6.0 * math.pi
        for i in range(N_pts + 1):
            Phi = Phi0 + (Phi_max - Phi0) * i / N_pts
            sum_t = I0 * (Phi - Phi0)
            for k in range(1, N_terms + 1):
                sum_t += 2.0 * I_tbl[k] * (math.sin(k * Phi) - math.sin(k * Phi0)) / k
            omega0_t = -exp_factor * sum_t

            G = 0.0
            for n in range(1, N_terms + 1):
                G += ((I_tbl[n - 1] + I_tbl[n + 1]) / n) * (math.sin(n * Phi) - math.sin(n * Phi0))
            R_R0 = math.exp(eps * (math.cos(Phi0) - math.cos(Phi)))
            dZ_rho0 = I0 * exp_factor * ((math.sin(Phi) - math.sin(Phi0)) + ((Phi - Phi0) * I1 + G) / I0)
            f.write(f"{Phi:.10e} {omega0_t:.10e} {R_R0:.10e} {dZ_rho0:.10e}\n")
    print(f"Saved 04_bessel_pitch/bessel_pitch_orbit_py.dat (T/T0 = {T_ratio:.8f}, VD/V0 = {VD_V0:.8f})")

if __name__ == "__main__":
    main()
