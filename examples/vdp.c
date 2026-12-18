#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "odeslv.h"

// phase portrait of the van der pol oscillator
// many trajectories are started on a grid, all of them end up on the same limit cycle

static const double t_end = 15.0;       // simulated time per trajectory [s]
static const double dt_out = 0.05;      // output interval [s]
static const double x_max = 5.0;        // start points lie between -x_max and x_max
static const int n_grid = 24;           // start points per axis

// states: x[0] = position, x[1] = velocity
static void vdp(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    const double mu = *(const double *)parameters;

    dx[0] = x[1];
    dx[1] = mu * (1.0 - x[0] * x[0]) * x[1] - x[0];
}

// simulates one trajectory and appends it to the csv file
static void simulate(FILE *file, int id, double x0, double v0, double mu) {
    double x[2] = {x0, v0};
    double t = 0.0;
    double dt = dt_out;                 // adaptive step size of ode45 [s]
    const int steps = (int)round(t_end / dt_out);

    fprintf(file, "%d,%.4f,%.8f,%.8f\n", id, t, x[0], x[1]);

    for (int k = 1; k <= steps; k++) {
        const double t_next = k * dt_out;

        // ode45 takes as many steps as needed to reach the next output time
        while (t_next - t > 1e-9) {
            dt = fmin(dt, t_next - t);
            ode45(vdp, &t, x, NULL, 2, &dt, &mu);
        }

        fprintf(file, "%d,%.4f,%.8f,%.8f\n", id, t, x[0], x[1]);
    }
}

int main(void) {
    const double mu = 0.63;             // damping, the limit cycle is a circle for mu -> 0
    const char *path = "examples/results/vdp.csv";

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return EXIT_FAILURE;
    }

    fprintf(file, "trajectory,time,x,v\n");

    int id = 0;
    const double spacing = 2.0 * x_max / (n_grid - 1);
    for (int i = 0; i < n_grid; i++) {
        for (int j = 0; j < n_grid; j++) {
            simulate(file, id++, -x_max + i * spacing, -x_max + j * spacing, mu);
        }
    }

    fclose(file);
    printf("mu = %.2f, %d trajectories -> %s\n", mu, id, path);

    return EXIT_SUCCESS;
}
