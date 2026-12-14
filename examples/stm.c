#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "odeslv.h"


struct parameters {
    double mass, l_f, l_r, inertia_z;
    double pky1, pky2, fz0;
    double static_loads[4];             // wheel individual static loads [N]
    double c_alpha[2];                  // cornering stiffness front and rear [N/rad]

    // scaling
    double lambda_fz0, lambda_ky;       // scale factor of nominal (rated) load
} bmw5;

// din iso 7401 step input
static const double t_start = 2.0;      // [s]
static const double dt_10_90 = 0.1;     // <= 0.15 s

void stm(double t, const double x[], double dx[], double u[], void *parameters);
double calc_delta(double t, double target);
void calc_cornering_stiff(void *parameters);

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

    // states: yaw rate [rad/s], sideslip angle [rad], velocity [m/s]
    double xk_ode1[] = {0.0, 0.0, 22.2222};
    double xk_ode2[] = {0.0, 0.0, 22.2222};
    double xk_ode4[] = {0.0, 0.0, 22.2222};
    double xk_ode45[] = {0.0, 0.0, 22.2222};

    const double t_end = 5.0;           // [s]
    double dt = 0.001;                  // fixed step size and output interval [s]
    double dt45 = dt;                   // adaptive step size of ode45 [s]
    double t45 = 0.0;
    double u[] = {0.02464};             // target steering angle at front axle [rad]

    FILE *file = fopen("examples/results/stm_dt001.csv", "w");
    if (file == NULL) {
        perror("could not open results.csv");
        return EXIT_FAILURE;
    }

    // header
    fprintf(file, "time,delta,"
                  "yaw_rate_ode1, yaw_rate_ode2, yaw_rate_ode4, yaw_rate_ode45,"
                  "beta_ode1, beta_ode2, beta_ode4, beta_ode45\n");

    const int steps = (int)lround(t_end / dt);

    for (int k = 0; k <= steps; k++) {
        const double time = k * dt;

        // one row per time step
        fprintf(file, "%.6f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n",
                time, calc_delta(time, u[0]),
                xk_ode1[0], xk_ode2[0], xk_ode4[0], xk_ode45[0],
                xk_ode1[1], xk_ode2[1], xk_ode4[1], xk_ode45[1]);

        if (k == steps) {break;}

        // each solver advances its own copy of the time
        double t;
        t = time; ode1(stm, &t, xk_ode1, u, 3, &dt, &bmw5);
        t = time; ode2(stm, &t, xk_ode2, u, 3, &dt, &bmw5);
        t = time; ode4(stm, &t, xk_ode4, u, 3, &dt, &bmw5);

        // ode45 takes as many steps as needed to reach the next output time
        const double t_next = (k + 1) * dt;
        while (t_next - t45 > 1e-9) {
            double h = fmin(dt45, t_next - t45);
            ode45(stm, &t45, xk_ode45, u, 3, &h, &bmw5);
            dt45 = h;
        }
    }

    fclose(file);
    return EXIT_SUCCESS;
}

// linear single track model
void stm(double t, const double x[], double dx[], double u[], void *parameters) {
    struct parameters *p = (struct parameters *)parameters;

    // system matrix
    double a11 = -(p->c_alpha[0] * pow(p->l_f, 2) + p->c_alpha[1] * pow(p->l_r, 2)) / (x[2] * p->inertia_z);
    double a12 = -(p->c_alpha[0] * p->l_f - p->c_alpha[1] * p->l_r) / p->inertia_z;
    double a21 = -1.0 - (p->c_alpha[0] * p->l_f - p->c_alpha[1] * p->l_r) / (pow(x[2], 2) * p->mass);
    double a22 = -(p->c_alpha[0] + p->c_alpha[1]) / (x[2] * p->mass);

    // input matrix
    double b11 = p->c_alpha[0] * p->l_f / p->inertia_z;
    double b21 = p->c_alpha[0] / (x[2] * p->mass);

    const double delta = calc_delta(t, u[0]);

    dx[0] = a11 * x[0] + a12 * x[1] + b11 * delta;     // yaw acceleration [rad/s^2]
    dx[1] = a21 * x[0] + a22 * x[1] + b21 * delta;     // sideslip angle velocity [rad/s]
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