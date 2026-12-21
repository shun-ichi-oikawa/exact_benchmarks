import math

def agm_ellint_ke(m):
    a, b = 1.0, math.sqrt(1.0 - m)
    c_sum = 0.5 * m
    power = 1.0
    while abs(a - b) > 1e-15 * a:
        a_next = 0.5 * (a + b)
        b_next = math.sqrt(a * b)
        c = 0.5 * (a - b)
        power *= 2.0
        c_sum += power * c * c
        a, b = a_next, b_next
    K = 0.5 * math.pi / a
    E = K * (1.0 - c_sum)
    return K, E

def jacobi_elliptic(u, m):
    if m == 0.0:
        return math.sin(u), math.cos(u), 1.0, u
    a = [1.0]
    b = [math.sqrt(1.0 - m)]
    c = [math.sqrt(m)]
    while abs(c[-1]) > 1e-15:
        an, bn = a[-1], b[-1]
        a.append(0.5 * (an + bn))
        b.append(math.sqrt(an * bn))
        c.append(0.5 * (an - bn))
    n = len(a) - 1
    phi = (2.0 ** n) * a[n] * u
    for i in range(n, 0, -1):
        phi = 0.5 * (phi + math.asin((c[i] / a[i]) * math.sin(phi)))
    sn = math.sin(phi)
    cn = math.cos(phi)
    dn = math.sqrt(max(0.0, 1.0 - m * sn * sn))
    return sn, cn, dn, phi

def main():
    dPhi0 = 1.5
    m = 4.0 / (dPhi0 * dPhi0)
    k2 = 1.0 / m
    k = math.sqrt(k2)
    K, _ = agm_ellint_ke(k2)
    T_norm = (2.0 / math.pi) * K
    E0 = 0.5 * dPhi0 * dPhi0

    with open("01_rigid_pendulum/pendulum_libration_py.dat", "w") as f:
        f.write(f"# Libration: m = {m:.10f}, k^2 = {k2:.10f}, T/T0 = {T_norm:.10f}\n")
        f.write("# theta  Phi  dPhi_dtheta  Energy_err\n")
        N = 400
        theta_max = 2.0 * math.pi * T_norm
        for i in range(N + 1):
            theta = theta_max * i / N
            sn, cn, dn, _ = jacobi_elliptic(theta, k2)
            Phi = 2.0 * math.asin(k * sn)
            dPhi = 2.0 * k * cn
            E = 0.5 * dPhi * dPhi + (1.0 - math.cos(Phi))
            f.write(f"{theta:.10e} {Phi:.10e} {dPhi:.10e} {E - E0:.10e}\n")
    print(f"Saved 01_rigid_pendulum/pendulum_libration_py.dat (T/T0 = {T_norm:.8f})")

if __name__ == "__main__":
    main()
