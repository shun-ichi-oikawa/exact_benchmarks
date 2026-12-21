import math

def solve_chi(Phi, eps, chi0, Phi0):
    c0, s0 = math.cos(chi0), math.sin(chi0)
    rhs0 = eps * s0 * math.cos(Phi0)
    chi = chi0
    for _ in range(50):
        c, s = math.cos(chi), math.sin(chi)
        f = math.log(c / c0) - eps * s * math.cos(Phi) + rhs0
        if abs(f) < 1e-15:
            break
        df = -math.tan(chi) - eps * c * math.cos(Phi)
        chi -= f / df
    return chi

def simpson_integrate(func, a, b, n=40):
    if a == b:
        return 0.0
    if n % 2 == 1:
        n += 1
    h = (b - a) / n
    total = func(a) + func(b)
    for i in range(1, n):
        w = 4.0 if i % 2 == 1 else 2.0
        total += w * func(a + i * h)
    return total * h / 3.0

def main():
    eps = 0.05
    chi0 = math.pi / 3.0
    Phi0 = 0.0
    c0, s0 = math.cos(chi0), math.sin(chi0)
    H0 = s0 * math.cos(Phi0)

    def f_theta(Phi):
        chi = solve_chi(Phi, eps, chi0, Phi0)
        c, s = math.cos(chi), math.sin(chi)
        return (c0 * s) / (c * (s + eps * c * c * math.cos(Phi)))

    def f_Z(Phi):
        chi = solve_chi(Phi, eps, chi0, Phi0)
        c, s = math.cos(chi), math.sin(chi)
        return eps * (c0 * s * s * math.cos(Phi)) / (c * (s + eps * c * c * math.cos(Phi)))

    def f_phi(Phi):
        chi = solve_chi(Phi, eps, chi0, Phi0)
        c, s = math.cos(chi), math.sin(chi)
        return eps * (s * math.cos(Phi)) / (s + eps * c * c * math.cos(Phi))

    with open("03_tokamak_rz/tokamak_rz_exact_py.dat", "w") as f:
        f.write(f"# eps = {eps:.6f}, chi0 = {chi0:.6f}, Phi0 = {Phi0:.6f}\n")
        f.write("# Phi  theta  R/R0  Z/R0  phi  X/R0  Y/R0  dE_kin  dH_canonical\n")
        N = 400
        Phi_max = 10.0 * math.pi
        theta = Z_R0 = phi_tor = 0.0
        prev_Phi = Phi0
        for i in range(N + 1):
            Phi = Phi0 + (Phi_max - Phi0) * i / N
            if i > 0:
                theta += simpson_integrate(f_theta, prev_Phi, Phi, 40)
                Z_R0 += simpson_integrate(f_Z, prev_Phi, Phi, 40)
                phi_tor += simpson_integrate(f_phi, prev_Phi, Phi, 40)
            chi = solve_chi(Phi, eps, chi0, Phi0)
            R_R0 = math.exp(eps * (s0 * math.cos(Phi0) - math.sin(chi) * math.cos(Phi)))
            X_R0 = R_R0 * math.cos(phi_tor)
            Y_R0 = R_R0 * math.sin(phi_tor)

            VR = -math.sin(chi) * math.sin(Phi)
            Vphi = math.cos(chi)
            VZ = math.sin(chi) * math.cos(Phi)
            dE_kin = (VR * VR + Vphi * Vphi + VZ * VZ) - 1.0
            H_val = math.sin(chi) * math.cos(Phi) + math.log(R_R0) / eps
            dH_can = H_val - H0

            f.write(f"{Phi:.10e} {theta:.10e} {R_R0:.10e} {Z_R0:.10e} {phi_tor:.10e} {X_R0:.10e} {Y_R0:.10e} {dE_kin:.10e} {dH_can:.10e}\n")
            prev_Phi = Phi
    print("Saved 03_tokamak_rz/tokamak_rz_exact_py.dat (with dE_kin & dH_canonical)")

if __name__ == "__main__":
    main()
