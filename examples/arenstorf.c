#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "odeslv.h"

// arenstorf orbit: periodic orbit of a satellite around earth and moon
// restricted three body problem in a rotating frame, earth and moon stay fixed on the x axis
// units: distance earth - moon = 1, one orbit of the moon = 2 * pi
//
// equations and initial values:
// E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary Differential Equations I,
// 2nd edition, Springer 1993, page 129

struct parameters {
    double mu;              // mass of the moon relative to the total mass
    long evaluations;       // counts the calls of the right-hand side
};

static const double period = 17.0652165601579625588917206249;
static const double x_0 = 0.994;                                // start close to the moon
static const double vy_0 = -2.00158510637908252240537862224;

// states: x[0], x[1] = position, x[2], x[3] = velocity
static void arenstorf(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    struct parameters *p = (struct parameters *)parameters;
    p->evaluations++;

    const double mu = p->mu;
    const double mu_e = 1.0 - mu;                               // relative mass of the earth
    const double d_e = pow(hypot(x[0] + mu, x[1]), 3);          // earth is at x = -mu
    const double d_m = pow(hypot(x[0] - mu_e, x[1]), 3);        // moon is at x = 1 - mu

    dx[0] = x[2];
    dx[1] = x[3];
    dx[2] = x[0] + 2.0 * x[3] - mu_e * (x[0] + mu) / d_e - mu * (x[0] - mu_e) / d_m;
    dx[3] = x[1] - 2.0 * x[2] - mu_e * x[1] / d_e - mu * x[1] / d_m;
}

// after one period the satellite has to be back at the start, so the distance to it is the error
static void print_result(const char *name, long steps, long evaluations, const double x[]) {
    printf("%-6s   %6ld   %11ld   %.1e\n", name, steps, evaluations, hypot(x[0] - x_0, x[1]));
}

int main(void) {
    const char *path = "examples/results/arenstorf.csv";
    struct parameters p = {.mu = 0.012277471, .evaluations = 0};

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
        return EXIT_FAILURE;
    }

    printf("solver    steps   evaluations   distance to start\n");

    // ode45 chooses the step size, every accepted step is one row
    double x[4] = {x_0, 0.0, 0.0, vy_0};
    double t = 0.0;
    double dt = 1e-4;               // first attempt, adapted in every step
    long steps = 0;

    fprintf(file, "time,step_size,x,y,vx,vy\n");
    fprintf(file, "%.12f,%.12f,%.12f,%.12f,%.12f,%.12f\n", t, 0.0, x[0], x[1], x[2], x[3]);

    while (period - t > 1e-9) {
        const double t_last = t;
        dt = fmin(dt, period - t);
        ode45(arenstorf, &t, x, NULL, 4, &dt, &p);
        steps++;
        fprintf(file, "%.12f,%.12f,%.12f,%.12f,%.12f,%.12f\n", t, t - t_last, x[0], x[1], x[2], x[3]);
    }
    fclose(file);
    print_result("ode45", steps, p.evaluations, x);

    // ode4 needs far more steps, because the step size has to fit the closest approach
    const long n[] = {1000, 10000, 30000};
    for (int i = 0; i < 3; i++) {
        double xk[4] = {x_0, 0.0, 0.0, vy_0};
        double h = period / (double)n[i];
        t = 0.0;
        p.evaluations = 0;

        for (long k = 0; k < n[i]; k++) {ode4(arenstorf, &t, xk, NULL, 4, &h, &p);}
        print_result("ode4", n[i], p.evaluations, xk);
    }

    return EXIT_SUCCESS;
}
