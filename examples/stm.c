#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "odeslv.h"

#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif


struct parameters {
    double mass, l_f, l_r, inertia_z;
    double pky1, pky2, fz0;
    double static_loads[4];             // wheel individual static loads [N]
    double c_alpha[2];                  // cornering stiffness front and rear [N/rad]

    // scaling
    double lambda_fz0, lambda_ky;       // scale factor of nominal (rated) load
} bmw5;

// din iso 7401 step input
// start (0.54 s) and end (0.72 s) of the ramp are multiples of every step size,
// otherwise the kinks limit the order of ode4
static const double t_start = 0.54;     // [s]
static const double dt_10_90 = 0.144;   // <= 0.15 s, the whole ramp takes 0.18 s
static const double t_end = 1.8;        // [s]
static const double u_target = 0.02464; // target steering angle at front axle [rad]
static const double v_x = 22.2222;      // longitudinal velocity [m/s]

// step sizes in ms, all of them divide 180 ms and so also t_start, the end of the ramp and t_end
static const int dt_ms[] = {
    1, 2, 3, 4, 5, 6,
    10, 20, 30, 45, 60,
    90, 180
};

void stm(double t, const double x[], double dx[], double u[], void *parameters);
double calc_delta(double t, double target);
void calc_cornering_stiff(void *parameters);
int simulate(double dt, const char *path);
void system_matrix(double v, double a[2][2], const struct parameters *p);
void eigenvalues(double a[2][2], double complex lambda[2]);
int write_stability(const char *path);

// wall clock time in seconds with high resolution
static double now_s(void) {
#ifdef _WIN32
    static double inv_freq = 0.0;
    LARGE_INTEGER count;
    if (inv_freq == 0.0) {
        LARGE_INTEGER freq;
        QueryPerformanceFrequency(&freq);
        inv_freq = 1.0 / (double)freq.QuadPart;
    }
    QueryPerformanceCounter(&count);
    return (double)count.QuadPart * inv_freq;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
#endif
}

// every step is repeated N_REP times from the same start state for the timing,
// because a single step is shorter than the resolution of the timer
#define N_REP 100

typedef void (*solver_fn)(ode_function, double *, double *, double *, int, double *, void *);

// mean computation time of one step of a fixed step solver [s]
static double time_fixed(solver_fn solver, double time, const double x[3], double u[], double dt) {
    double xtmp[3], tt, dtt;
    const double t0 = now_s();
    for (int r = 0; r < N_REP; r++) {
        memcpy(xtmp, x, sizeof(xtmp));
        tt = time;
        dtt = dt;
        solver(stm, &tt, xtmp, u, 3, &dtt, &bmw5);
    }
    return (now_s() - t0) / N_REP;
}

// mean computation time of ode45 to reach the next output time [s]
static double time_ode45(double t_from, double t_next, const double x[3], double dt_start, double u[]) {
    double xtmp[3], tt, h, dts;
    const double t0 = now_s();
    for (int r = 0; r < N_REP; r++) {
        memcpy(xtmp, x, sizeof(xtmp));
        tt = t_from;
        dts = dt_start;
        while (t_next - tt > 1e-9) {
            h = fmin(dts, t_next - tt);
            ode45(stm, &tt, xtmp, u, 3, &h, &bmw5);
            dts = h;
        }
    }
    return (now_s() - t0) / N_REP;
}

int main(void) {
    bmw5.mass = 1600.004;
    bmw5.l_f = 1.466;
    bmw5.l_r = 1.509;
    bmw5.pky1 = -25.376280505938563;
    bmw5.pky2 = 2.0604900161557698;
    bmw5.fz0 = 5350.0;
    bmw5.static_loads[0] = 3921.3656;
    bmw5.static_loads[1] = 3921.3656;
    bmw5.static_loads[2] = 3922.1269;
    bmw5.static_loads[3] = 3922.1267;
    bmw5.inertia_z = 2986.624;

    // linear tyre behavior
    bmw5.lambda_fz0 = 1.0;
    bmw5.lambda_ky = 1.0;

    calc_cornering_stiff(&bmw5);

    const int n = (int)(sizeof(dt_ms) / sizeof(dt_ms[0]));
    for (int i = 0; i < n; i++) {
        char path[128];
        snprintf(path, sizeof(path), "examples/results/stm_dt%03d.csv", dt_ms[i]);

        if (simulate(dt_ms[i] / 1000.0, path) != 0) {return EXIT_FAILURE;}
        printf("dt = %3d ms -> %s\n", dt_ms[i], path);
    }

    if (write_stability("examples/results/stm_stability.csv") != 0) {return EXIT_FAILURE;}

    return EXIT_SUCCESS;
}

// runs all solvers with a fixed output interval dt and writes one csv file
// every row holds the state at time t and the computation time of the step that led to it
int simulate(double dt, const char *path) {
    // states: yaw rate [rad/s], sideslip angle [rad], velocity [m/s]
    double xk_ode1[] = {0.0, 0.0, v_x};
    double xk_ode2[] = {0.0, 0.0, v_x};
    double xk_ode4[] = {0.0, 0.0, v_x};
    double xk_ode45[] = {0.0, 0.0, v_x};

    double dt_fixed = dt;               // ode1 to ode4 do not change it
    double dt45 = dt;                   // adaptive step size of ode45 [s]
    double t45 = 0.0;
    double u[] = {u_target};
    double cpu[4] = {0.0, 0.0, 0.0, 0.0};   // mean computation time of the last step [s]

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return 1;
    }

    // header (no spaces after the commas, so matlab keeps the variable names)
    fprintf(file, "time,delta,"
                  "yaw_rate_ode1,yaw_rate_ode2,yaw_rate_ode4,yaw_rate_ode45,"
                  "beta_ode1,beta_ode2,beta_ode4,beta_ode45,"
                  "cpu_ode1,cpu_ode2,cpu_ode4,cpu_ode45\n");

    // last output time stays <= t_end
    const int steps = (int)floor(t_end / dt + 1e-9);

    for (int k = 0; k <= steps; k++) {
        const double time = k * dt;

        // one row per time step
        fprintf(file, "%.6f,%.10f,%.16f,%.16f,%.16f,%.16f,%.16f,%.16f,%.16f,%.16f",
                time, calc_delta(time, u[0]),
                xk_ode1[0], xk_ode2[0], xk_ode4[0], xk_ode45[0],
                xk_ode1[1], xk_ode2[1], xk_ode4[1], xk_ode45[1]);

        if (k == 0) {
            fprintf(file, ",0,0,0,0\n");    // no step yet, computation time is 0
        } else {
            fprintf(file, ",%.9e,%.9e,%.9e,%.9e\n", cpu[0], cpu[1], cpu[2], cpu[3]);
        }

        if (k == steps) {break;}

        const double t_next = (k + 1) * dt;

        // computation time, measured before the actual step
        cpu[0] = time_fixed(ode1, time, xk_ode1, u, dt);
        cpu[1] = time_fixed(ode2, time, xk_ode2, u, dt);
        cpu[2] = time_fixed(ode4, time, xk_ode4, u, dt);
        cpu[3] = time_ode45(t45, t_next, xk_ode45, dt45, u);

        // each solver advances its own copy of the time
        double t;
        t = time; ode1(stm, &t, xk_ode1, u, 3, &dt_fixed, &bmw5);
        t = time; ode2(stm, &t, xk_ode2, u, 3, &dt_fixed, &bmw5);
        t = time; ode4(stm, &t, xk_ode4, u, 3, &dt_fixed, &bmw5);

        // ode45 takes as many steps as needed to reach the next output time
        while (t_next - t45 > 1e-9) {
            double h = fmin(dt45, t_next - t45);
            ode45(stm, &t45, xk_ode45, u, 3, &h, &bmw5);
            dt45 = h;
        }
    }

    fclose(file);
    return 0;
}

// system matrix of the states yaw rate and sideslip angle at the velocity v
void system_matrix(double v, double a[2][2], const struct parameters *p) {
    a[0][0] = -(p->c_alpha[0] * pow(p->l_f, 2) + p->c_alpha[1] * pow(p->l_r, 2)) / (v * p->inertia_z);
    a[0][1] = -(p->c_alpha[0] * p->l_f - p->c_alpha[1] * p->l_r) / p->inertia_z;
    a[1][0] = -1.0 - (p->c_alpha[0] * p->l_f - p->c_alpha[1] * p->l_r) / (pow(v, 2) * p->mass);
    a[1][1] = -(p->c_alpha[0] + p->c_alpha[1]) / (v * p->mass);
}

// eigenvalues of a 2x2 matrix from trace and determinant
void eigenvalues(double a[2][2], double complex lambda[2]) {
    const double tr = a[0][0] + a[1][1];
    const double det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    const double complex root = csqrt(0.25 * tr * tr - det);

    lambda[0] = 0.5 * tr + root;
    lambda[1] = 0.5 * tr - root;
}

// stability function R(z) of an explicit runge kutta method with order = stages (1 to 4), z = lambda * dt
static double complex stability_function(int order, double complex z) {
    double complex sum = 1.0, term = 1.0;
    for (int i = 1; i <= order; i++) {
        term *= z / i;
        sum += term;
    }
    return sum;
}

// largest |R(lambda * dt)| of both eigenvalues, the solver is stable if it is < 1
static double amplification(int order, const double complex lambda[2], double dt) {
    return fmax(cabs(stability_function(order, lambda[0] * dt)),
                cabs(stability_function(order, lambda[1] * dt)));
}

// stability limit: first step size at which |R| reaches 1 [s]
static double dt_limit(int order, const double complex lambda[2]) {
    const double step = 1e-4, dt_end = 10.0;
    double lo = 0.0, hi = step;

    while (amplification(order, lambda, hi) < 1.0) {
        lo = hi;
        hi += step;
        if (hi > dt_end) {return INFINITY;}
    }
    for (int i = 0; i < 50; i++) {
        const double mid = 0.5 * (lo + hi);
        if (amplification(order, lambda, mid) < 1.0) {lo = mid;} else {hi = mid;}
    }
    return lo;
}

// writes eigenvalues, |R| and the stability limit of the fixed step solvers, one row per step size
int write_stability(const char *path) {
    static const int order[3] = {1, 2, 4};      // ode1, ode2, ode4
    double a[2][2], dt_max[3];
    double complex lambda[2];

    system_matrix(v_x, a, &bmw5);
    eigenvalues(a, lambda);

    printf("\nv = %.2f m/s\n", v_x);
    for (int i = 0; i < 2; i++) {
        printf("lambda%d = %.4f %+.4fi 1/s\n", i + 1, creal(lambda[i]), cimag(lambda[i]));
    }
    for (int j = 0; j < 3; j++) {
        dt_max[j] = dt_limit(order[j], lambda);
        printf("ode%d: stable for dt < %.2f ms\n", order[j], dt_max[j] * 1000.0);
    }

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return 1;
    }

    fprintf(file, "step_size,lambda1_re,lambda1_im,lambda2_re,lambda2_im,"
                  "R_ode1,R_ode2,R_ode4,dt_max_ode1,dt_max_ode2,dt_max_ode4\n");

    const int n = (int)(sizeof(dt_ms) / sizeof(dt_ms[0]));
    for (int i = 0; i < n; i++) {
        const double dt = dt_ms[i] / 1000.0;
        fprintf(file, "%.6f,%.10f,%.10f,%.10f,%.10f", dt,
                creal(lambda[0]), cimag(lambda[0]), creal(lambda[1]), cimag(lambda[1]));
        for (int j = 0; j < 3; j++) {fprintf(file, ",%.10f", amplification(order[j], lambda, dt));}
        fprintf(file, ",%.10f,%.10f,%.10f\n", dt_max[0], dt_max[1], dt_max[2]);
    }

    fclose(file);
    return 0;
}

// linear single track model
void stm(double t, const double x[], double dx[], double u[], void *parameters) {
    struct parameters *p = (struct parameters *)parameters;

    double a[2][2];
    system_matrix(x[2], a, p);

    // input matrix
    double b11 = p->c_alpha[0] * p->l_f / p->inertia_z;
    double b21 = p->c_alpha[0] / (x[2] * p->mass);

    const double delta = calc_delta(t, u[0]);

    dx[0] = a[0][0] * x[0] + a[0][1] * x[1] + b11 * delta;     // yaw acceleration [rad/s^2]
    dx[1] = a[1][0] * x[0] + a[1][1] * x[1] + b21 * delta;     // sideslip angle velocity [rad/s]
    dx[2] = 0.0;                                       // longitudinal acceleration
}

// ramp from 0 to the target steering angle, starting at t_start
double calc_delta(double t, double target) {
    if (t <= t_start) {return 0.0;}

    const double slope = 0.8 * target / dt_10_90;       // 10 % to 90 % in dt_10_90
    return fmin(slope * (t - t_start), target);
}

void calc_cornering_stiff(void *parameters) {
    struct parameters *p = (struct parameters *)parameters;
    double ky[4];

    for (int i = 0; i < 4; i++) {
        ky[i] = p->pky1 * p->fz0 * sin(2 * atan(p->static_loads[i] / (p->pky2 * p->fz0 * p->lambda_fz0))) * p->lambda_ky;
    }

    p->c_alpha[0] = -(ky[0] + ky[1]);
    p->c_alpha[1] = -(ky[2] + ky[3]);
}