import math
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "01_rigid_pendulum"))
from pendulum_exact import agm_ellint_ke, jacobi_elliptic

def incomplete_ellint_fe(phi, m):
    if phi == 0.0:
        return 0.0, 0.0
    sign = 1.0 if phi > 0 else -1.0
    phi = abs(phi)
    nodes = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
              0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363)
    weights = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
               0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)
    n_sub = max(4, int(phi / 0.2) + 1)
    h = phi / n_sub
    F_val, E_val = 0.0, 0.0
    for i in range(n_sub):
        mid = (i + 0.5) * h
        half = 0.5 * h
        for x, w in zip(nodes, weights):
            t = mid + half * x
            s = math.sin(t)
            d = math.sqrt(1.0 - m * s * s)
            F_val += w * half / d
            E_val += w * half * d
    return sign * F_val, sign * E_val

def main():
    eps = 0.1
    Phi0 = 0.0
    s0 = math.sin(0.5 * Phi0)
    m = (4.0 * eps) / (1.0 + 4.0 * eps * s0 * s0)
    u0, E0 = incomplete_ellint_fe(0.5 * Phi0, m)
    factor = math.sqrt(4.0 * eps / m)

    with open("02_grad_b_drift/grad_b_orbit_py.dat", "w") as f:
        f.write(f"# eps = {eps:.6f}, Phi0 = {Phi0:.6f}, m = {m:.6f}\n")
        f.write("# theta  Phi  Vx/V0  Vy/V0  x/rL  y/rL\n")
        N = 600
        theta_max = 6.0 * math.pi
        for i in range(N + 1):
            theta = theta_max * i / N
            u = u0 + math.sqrt(eps / m) * theta
            sn, cn, dn, half_Phi = jacobi_elliptic(u, m)
            Phi = 2.0 * half_Phi
            Vx, Vy = math.sin(Phi), math.cos(Phi)
            x_rL = (1.0 - factor * dn) / eps
            _, E_val = incomplete_ellint_fe(half_Phi, m)
            y_rL = (factor / eps) * ((1.0 - 2.0 / m) * math.sqrt(eps / m) * theta + (2.0 / m) * (E_val - E0))
            f.write(f"{theta:.10e} {Phi:.10e} {Vx:.10e} {Vy:.10e} {x_rL:.10e} {y_rL:.10e}\n")

    with open("02_grad_b_drift/grad_b_drift_curve_py.dat", "w") as f:
        f.write("# m  VD/V0_exact  VD/V0_approx(-m/8)\n")
        for i in range(1, 501):
            mv = 5.0 * i / 500.0
            if abs(mv - 1.0) < 1e-6:
                continue
            if mv < 1.0:
                K, E = agm_ellint_ke(mv)
                vd = 1.0 - (2.0 / mv) * (1.0 - E / K)
            else:
                K, E = agm_ellint_ke(1.0 / mv)
                vd = (2.0 * E / K) - 1.0
            f.write(f"{mv:.10e} {vd:.10e} {-mv / 8.0:.10e}\n")
    print("Saved 02_grad_b_drift/grad_b_orbit_py.dat and grad_b_drift_curve_py.dat")

if __name__ == "__main__":
    main()
