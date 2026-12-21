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

static void jacobi_elliptic(double u, double m, double *sn, double *cn, double *dn, double *am) {
    if (m == 0.0) {
        *sn = sin(u); *cn = cos(u); *dn = 1.0; *am = u;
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
    *am = phi;
    *sn = sin(phi);
    *cn = cos(phi);
    double d2 = 1.0 - m * (*sn) * (*sn);
    *dn = (d2 > 0.0) ? sqrt(d2) : 0.0;
}

static void incomplete_ellint_fe(double phi, double m, double *F_val, double *E_val) {
    if (phi == 0.0) { *F_val = 0.0; *E_val = 0.0; return; }
    double sign = (phi > 0.0) ? 1.0 : -1.0;
    phi = fabs(phi);
    static const double nodes[8] = {
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
    };
    static const double weights[8] = {
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763
    };
    int n_sub = (int)(phi / 0.2) + 4;
    double h = phi / n_sub;
    double fv = 0.0, ev = 0.0;
    for (int i = 0; i < n_sub; i++) {
        double mid = (i + 0.5) * h, half = 0.5 * h;
        for (int j = 0; j < 8; j++) {
            double s = sin(mid + half * nodes[j]);
            double d = sqrt(1.0 - m * s * s);
            fv += weights[j] * half / d;
            ev += weights[j] * half * d;
        }
    }
    *F_val = sign * fv;
    *E_val = sign * ev;
}

int main(void) {
    double eps = 0.1, Phi0 = 0.0;
    double s0 = sin(0.5 * Phi0);
    double m = (4.0 * eps) / (1.0 + 4.0 * eps * s0 * s0);
    double u0, E0;
    incomplete_ellint_fe(0.5 * Phi0, m, &u0, &E0);
    double factor = sqrt(4.0 * eps / m);

    FILE *fp = fopen("02_grad_b_drift/grad_b_orbit.dat", "w");
    fprintf(fp, "# eps = %.6f, Phi0 = %.6f, m = %.6f\n", eps, Phi0, m);
    fprintf(fp, "# theta  Phi  Vx/V0  Vy/V0  x/rL  y/rL\n");

    int N = 600;
    double theta_max = 6.0 * M_PI;
    for (int i = 0; i <= N; i++) {
        double theta = theta_max * i / N;
        double u = u0 + sqrt(eps / m) * theta;
        double sn, cn, dn, half_Phi;
        jacobi_elliptic(u, m, &sn, &cn, &dn, &half_Phi);
        double Phi = 2.0 * half_Phi;
        double x_rL = (1.0 - factor * dn) / eps;
        double F_val, E_val;
        incomplete_ellint_fe(half_Phi, m, &F_val, &E_val);
        double y_rL = (factor / eps) * ((1.0 - 2.0 / m) * sqrt(eps / m) * theta + (2.0 / m) * (E_val - E0));
        fprintf(fp, "%.10e %.10e %.10e %.10e %.10e %.10e\n", theta, Phi, sin(Phi), cos(Phi), x_rL, y_rL);
    }
    fclose(fp);

    FILE *fd = fopen("02_grad_b_drift/grad_b_drift_curve.dat", "w");
    fprintf(fd, "# m  VD/V0_exact  VD/V0_approx(-m/8)\n");
    for (int i = 1; i <= 500; i++) {
        double mv = 5.0 * i / 500.0;
        if (fabs(mv - 1.0) < 1e-6) continue;
        double K, E, vd_exact;
        if (mv < 1.0) {
            agm_ellint_ke(mv, &K, &E);
            vd_exact = 1.0 - (2.0 / mv) * (1.0 - E / K);
        } else {
            agm_ellint_ke(1.0 / mv, &K, &E);
            vd_exact = (2.0 * E / K) - 1.0;
        }
        fprintf(fd, "%.10e %.10e %.10e\n", mv, vd_exact, -mv / 8.0);
    }
    fclose(fd);
    printf("Saved 02_grad_b_drift/grad_b_orbit.dat and grad_b_drift_curve.dat\n");
    return 0;
}
