#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "odeslv.h"

// free vibration of a damped single mass oscillator
// m * x'' + c * x' + k * x = 0
// the exact solution is known, so the error of every solver can be calculated

struct parameters {
    double mass;        // [kg]
    double damping;     // [Ns/m]
    double stiffness;   // [N/m]
};

static const double x_0 = 0.1;      // initial displacement [m], initial velocity is 0
static const double dt = 0.01;      // step size, output interval for ode45 [s]
static const int steps = 200;       // simulated time: 2 s

// states: x[0] = displacement [m], x[1] = velocity [m/s]
static void sdof(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    const struct parameters *p = (const struct parameters *)parameters;

    dx[0] = x[1];
    dx[1] = -(p->damping * x[1] + p->stiffness * x[0]) / p->mass;
}

// exact displacement, only valid for weak damping (c^2 < 4 * m * k)
static double exact(double t, const struct parameters *p) {
    const double delta = p->damping / (2.0 * p->mass);                          // decay rate [1/s]
    const double omega_d = sqrt(p->stiffness / p->mass - delta * delta);        // damped angular frequency [rad/s]

    return x_0 * exp(-delta * t) * (cos(omega_d * t) + delta / omega_d * sin(omega_d * t));
}

int main(void) {
    struct parameters p = {.mass = 1.0, .damping = 2.0, .stiffness = 100.0};

    const char *path = "examples/results/sdof.csv";
    const char *name[4] = {"ode1", "ode2", "ode4", "ode45"};

    double x[4][2] = {{x_0, 0.0}, {x_0, 0.0}, {x_0, 0.0}, {x_0, 0.0}};  // one state vector per solver
    double t[4] = {0.0, 0.0, 0.0, 0.0};
    double h = dt;                  // step size of the fixed step solvers, stays constant
    double h45 = dt;                // step size of ode45, adapted in every step
    double max_error[4] = {0.0, 0.0, 0.0, 0.0};

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return EXIT_FAILURE;
    }

    fprintf(file, "time,exact,ode1,ode2,ode4,ode45\n");
    fprintf(file, "%.4f,%.10f,%.10f,%.10f,%.10f,%.10f\n", 0.0, x_0, x_0, x_0, x_0, x_0);

    for (int i = 1; i <= steps; i++) {
        const double t_next = i * dt;

        ode1(sdof, &t[0], x[0], NULL, 2, &h, &p);
        ode2(sdof, &t[1], x[1], NULL, 2, &h, &p);
        ode4(sdof, &t[2], x[2], NULL, 2, &h, &p);

        // ode45 takes as many steps as needed to reach the next output time
        while (t_next - t[3] > 1e-9) {
            h45 = fmin(h45, t_next - t[3]);
            ode45(sdof, &t[3], x[3], NULL, 2, &h45, &p);
        }

        const double x_exact = exact(t_next, &p);
        fprintf(file, "%.4f,%.10f", t_next, x_exact);
        for (int j = 0; j < 4; j++) {
            fprintf(file, ",%.10f", x[j][0]);
            max_error[j] = fmax(max_error[j], fabs(x[j][0] - x_exact));
        }
        fprintf(file, "\n");
    }

    fclose(file);

    printf("solver   largest error [m]\n");
    for (int j = 0; j < 4; j++) {printf("%-6s   %.1e\n", name[j], max_error[j]);}

    return EXIT_SUCCESS;
}
