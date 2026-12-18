#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "odeslv.h"

// lorenz attractor
// two trajectories with almost the same start show how small differences grow in a chaotic system
//
// equations and parameters:
// E. N. Lorenz, Deterministic Nonperiodic Flow,
// Journal of the Atmospheric Sciences 20 (2), 1963, pages 130-141

struct lorenz_parameters {
    double sigma, rho, beta;
};

static const double t_end = 50.0;       // simulated time
static const double dt_out = 0.01;      // output interval
static const double offset = 1e-8;      // initial distance between both trajectories

// states: x[0] to x[2] = first trajectory, x[3] to x[5] = second trajectory
// both are solved as one system, so they always use the same step size
static void lorenz(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    const struct lorenz_parameters *p = (const struct lorenz_parameters *)parameters;

    for (int i = 0; i < 6; i += 3) {
        dx[i] = p->sigma * (x[i + 1] - x[i]);
        dx[i + 1] = x[i] * (p->rho - x[i + 2]) - x[i + 1];
        dx[i + 2] = x[i] * x[i + 1] - p->beta * x[i + 2];
    }
}

static double distance(const double x[]) {
    return sqrt(pow(x[3] - x[0], 2) + pow(x[4] - x[1], 2) + pow(x[5] - x[2], 2));
}

int main(void) {
    struct lorenz_parameters p = {.sigma = 10.0, .rho = 28.0, .beta = 8.0 / 3.0};
    const char *path = "examples/results/lorenz.csv";

    double x[6] = {1.0, 1.0, 1.0, 1.0 + offset, 1.0, 1.0};
    double t = 0.0;
    double dt = dt_out;                 // adaptive step size of ode45
    double t_split = -1.0;              // first output time with a distance above 1
    const int steps = (int)round(t_end / dt_out);

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return EXIT_FAILURE;
    }

    fprintf(file, "time,x1,y1,z1,x2,y2,z2,distance\n");

    for (int k = 0; k <= steps; k++) {
        const double t_out = k * dt_out;

        // ode45 takes as many steps as needed to reach the next output time
        while (t_out - t > 1e-9) {
            dt = fmin(dt, t_out - t);
            ode45(lorenz, &t, x, NULL, 6, &dt, &p);
        }

        const double d = distance(x);
        if (t_split < 0.0 && d > 1.0) {t_split = t_out;}

        fprintf(file, "%.4f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.6e\n",
                t_out, x[0], x[1], x[2], x[3], x[4], x[5], d);
    }

    fclose(file);
    printf("initial distance: %.0e\n", offset);
    if (t_split >= 0.0) {printf("distance above 1 at t = %.2f\n", t_split);}

    return EXIT_SUCCESS;
}
