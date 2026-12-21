#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double solve_chi(double Phi, double eps, double chi0, double Phi0) {
    double s0 = sin(chi0);
    double rhs0 = eps * s0 * cos(Phi0);
    double chi = chi0;
    for (int iter = 0; iter < 50; iter++) {
        double c = cos(chi), s = sin(chi);
        double f = log(c / c0) - eps * s * cos(Phi) + rhs0;
        if (fabs(f) < 1e-15) break;
        double df = -tan(chi) - eps * c * cos(Phi);
        chi -= f / df;
    }
    return chi;
}

static void integrate_step(double a, double b, double eps, double chi0, double Phi0,
                           double *d_theta, double *d_Z, double *d_phi) {
    static const double nodes[8] = {
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
    };
    static const double weights[8] = {
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763
    };
    double c0 = cos(chi0);
    double mid = 0.5 * (a + b), half = 0.5 * (b - a);
    double st = 0.0, sz = 0.0, sp = 0.0;
    for (int j = 0; j < 8; j++) {
        double Phi = mid + half * nodes[j];
        double chi = solve_chi(Phi, eps, chi0, Phi0);
        double c = cos(chi), s = sin(chi);
        double denom = s + eps * c * c * cos(Phi);
        st += weights[j] * half * (c0 * s) / (c * denom);
        sz += weights[j] * half * eps * (c0 * s * s * cos(Phi)) / (c * denom);
        sp += weights[j] * half * eps * (s * cos(Phi)) / denom;
    }
    *d_theta += st;
    *d_Z += sz;
    *d_phi += sp;
}

int main(void) {
    double eps = 0.05;
    double chi0 = M_PI / 3.0;
    double Phi0 = 0.0;
    double s0 = sin(chi0);
    double H0 = s0 * cos(Phi0); /* Since R(0)/R0 = 1, ln(R/R0) = 0 */

    FILE *fp = fopen("03_tokamak_rz/tokamak_rz_exact.dat", "w");
    fprintf(fp, "# eps = %.6f, chi0 = %.6f, Phi0 = %.6f\n", eps, chi0, Phi0);
    fprintf(fp, "# Phi  theta  R/R0  Z/R0  phi  X/R0  Y/R0  dE_kin  dH_canonical\n");

    int N = 400;
    double Phi_max = 10.0 * M_PI;
    double theta = 0.0, Z_R0 = 0.0, phi_tor = 0.0;
    double prev_Phi = Phi0;
    for (int i = 0; i <= N; i++) {
        double Phi = Phi0 + (Phi_max - Phi0) * i / N;
        if (i > 0) {
            integrate_step(prev_Phi, Phi, eps, chi0, Phi0, &theta, &Z_R0, &phi_tor);
        }
        double chi = solve_chi(Phi, eps, chi0, Phi0);
        double R_R0 = exp(eps * (s0 * cos(Phi0) - sin(chi) * cos(Phi)));
        double X_R0 = R_R0 * cos(phi_tor);
        double Y_R0 = R_R0 * sin(phi_tor);

        /* Velocity components normalized by v0: VR = -sin(chi)*sin(Phi), Vphi = cos(chi), VZ = sin(chi)*cos(Phi) */
        double VR = -sin(chi) * sin(Phi);
        double Vphi = cos(chi);
        double VZ = sin(chi) * cos(Phi);
        double dE_kin = (VR * VR + Vphi * Vphi + VZ * VZ) - 1.0;

        /* Canonical Z-momentum (Hamiltonian H = sin(chi)*cos(Phi) + (1/eps)*ln(R/R0)) */
        double H_val = sin(chi) * cos(Phi) + log(R_R0) / eps;
        double dH_can = H_val - H0;

        fprintf(fp, "%.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n",
                Phi, theta, R_R0, Z_R0, phi_tor, X_R0, Y_R0, dE_kin, dH_can);
        prev_Phi = Phi;
    }
    fclose(fp);
    printf("Saved 03_tokamak_rz/tokamak_rz_exact.dat (with dE_kin & dH_canonical)\n");
    return 0;
}
