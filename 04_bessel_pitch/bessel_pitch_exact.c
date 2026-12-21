#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void bessel_in_table(int n_max, double x, double *out) {
    if (x == 0.0) {
        out[0] = 1.0;
        for (int i = 1; i <= n_max; i++) out[i] = 0.0;
        return;
    }
    int m_start = n_max + 30;
    double vals[128];
    if (m_start >= 126) m_start = 126;
    vals[m_start + 1] = 0.0;
    vals[m_start] = 1e-30;
    for (int k = m_start; k >= 1; k--) {
        vals[k - 1] = (2.0 * k / x) * vals[k] + vals[k + 1];
    }
    double norm = vals[0];
    for (int k = 2; k <= m_start; k += 2) norm += 2.0 * vals[k];
    double scale = exp(x) / norm;
    for (int i = 0; i <= n_max; i++) out[i] = vals[i] * scale;
}

int main(void) {
    double eps = 0.2;
    double Phi0 = 0.0;
    int N_terms = 25;
    double I_tbl[32];
    bessel_in_table(N_terms + 2, eps, I_tbl);

    double I0 = I_tbl[0], I1 = I_tbl[1];
    double exp_factor = exp(eps * cos(Phi0));
    double T_ratio = exp_factor * I0;
    double VD_V0 = -I1 / I0;

    FILE *fp = fopen("04_bessel_pitch/bessel_pitch_orbit.dat", "w");
    fprintf(fp, "# eps = %.6f, Phi0 = %.6f, T/T0 = %.10f, VD/V0 = %.10f\n", eps, Phi0, T_ratio, VD_V0);
    fprintf(fp, "# Phi  omega0*t  R/R0  (Z0-Z)/rho0\n");

    int N_pts = 400;
    double Phi_max = 6.0 * M_PI;
    for (int i = 0; i <= N_pts; i++) {
        double Phi = Phi0 + (Phi_max - Phi0) * i / N_pts;
        double sum_t = I0 * (Phi - Phi0);
        for (int k = 1; k <= N_terms; k++) {
            sum_t += 2.0 * I_tbl[k] * (sin(k * Phi) - sin(k * Phi0)) / k;
        }
        double omega0_t = -exp_factor * sum_t;

        double G = 0.0;
        for (int n = 1; n <= N_terms; n++) {
            G += ((I_tbl[n - 1] + I_tbl[n + 1]) / n) * (sin(n * Phi) - sin(n * Phi0));
        }
        double R_R0 = exp(eps * (cos(Phi0) - cos(Phi)));
        double dZ_rho0 = I0 * exp_factor * ((sin(Phi) - sin(Phi0)) + ((Phi - Phi0) * I1 + G) / I0);

        fprintf(fp, "%.10e %.10e %.10e %.10e\n", Phi, omega0_t, R_R0, dZ_rho0);
    }
    fclose(fp);
    printf("Saved 04_bessel_pitch/bessel_pitch_orbit.dat (T/T0 = %.8f, VD/V0 = %.8f)\n", T_ratio, VD_V0);
    return 0;
}
