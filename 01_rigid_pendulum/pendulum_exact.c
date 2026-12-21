#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void agm_ellint_ke(double m, double *K, double *E) {
    double a = 1.0, b = sqrt(1.0 - m);
    double c_sum = 0.5 * m, power = 1.0;
    while (fabs(a - b) > 1e-15 * a) {
        double a_next = 0.5 * (a + b);
        double b_next = sqrt(a * b);
        double c = 0.5 * (a - b);
        power *= 2.0;
        c_sum += power * c * c;
        a = a_next; b = b_next;
    }
    *K = 0.5 * M_PI / a;
    *E = (*K) * (1.0 - c_sum);
}

static void jacobi_elliptic(double u, double m, double *sn, double *cn, double *dn) {
    if (m == 0.0) {
        *sn = sin(u); *cn = cos(u); *dn = 1.0;
        return;
    }
    double a[32], b[32], c[32];
    a[0] = 1.0; b[0] = sqrt(1.0 - m); c[0] = sqrt(m);
    int n = 0;
    while (fabs(c[n]) > 1e-15 && n < 30) {
        a[n + 1] = 0.5 * (a[n] + b[n]);
        b[n + 1] = sqrt(a[n] * b[n]);
        c[n + 1] = 0.5 * (a[n] - b[n]);
        n++;
    }
    double phi = ldexp(1.0, n) * a[n] * u;
    for (int i = n; i >= 1; i--) {
        phi = 0.5 * (phi + asin((c[i] / a[i]) * sin(phi)));
    }
    *sn = sin(phi);
    *cn = cos(phi);
    double d2 = 1.0 - m * (*sn) * (*sn);
    *dn = (d2 > 0.0) ? sqrt(d2) : 0.0;
}

int main(void) {
    double dPhi0 = 1.5;
    double m = 4.0 / (dPhi0 * dPhi0);
    double k2 = 1.0 / m;
    double k = sqrt(k2);
    double K, E_comp;
    agm_ellint_ke(k2, &K, &E_comp);
    double T_norm = (2.0 / M_PI) * K;

    FILE *fp = fopen("01_rigid_pendulum/pendulum_libration.dat", "w");
    fprintf(fp, "# Libration: m = %.10f, k^2 = %.10f, T/T0 = %.10f\n", m, k2, T_norm);
    fprintf(fp, "# theta  Phi  dPhi_dtheta  Energy_err\n");

    double E0 = 0.5 * dPhi0 * dPhi0;
    int N = 400;
    double theta_max = 2.0 * M_PI * T_norm;
    for (int i = 0; i <= N; i++) {
        double theta = theta_max * i / N;
        double sn, cn, dn;
        jacobi_elliptic(theta, k2, &sn, &cn, &dn);
        double Phi = 2.0 * asin(k * sn);
        double dPhi = 2.0 * k * cn;
        double E = 0.5 * dPhi * dPhi + (1.0 - cos(Phi));
        fprintf(fp, "%.10e %.10e %.10e %.10e\n", theta, Phi, dPhi, E - E0);
    }
    fclose(fp);
    printf("Saved 01_rigid_pendulum/pendulum_libration.dat (T/T0 = %.8f)\n", T_norm);
    return 0;
}
