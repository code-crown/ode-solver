#include <math.h>
#include "odeslv.h"
#include <stdlib.h>

// forward euler
void ode1(ode_function fun, double *t, double xk[], double u[], int dim, double *dt, void *parameters) {
    double k1[dim];

    fun(*t, xk, k1, u, parameters);

    for(int i = 0; i < dim; i++) {
        xk[i] += *dt * k1[i];
    }

    *t += *dt;
}

// heun
void ode2(ode_function fun, double *t, double xk[], double u[], int dim, double *dt, void *parameters) {
    double k1[dim], k2[dim];
    double xk_temp[dim];

    fun(*t, xk, k1, u, parameters);

    for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + 0.5 * k1[i] * (*dt);}
    fun(*t + *dt, xk_temp, k2, u, parameters);

    for(int i = 0; i < dim; i++) {
        xk[i] += (*dt) * (0.5 * k1[i] + 0.5 * k2[i]);
    }

    *t += *dt;
}

// 4th order runge kutta
void ode4(ode_function fun, double *t, double xk[], double u[], int dim, double *dt, void *parameters) {
    double k1[dim], k2[dim], k3[dim], k4[dim];
    double xk_temp[dim];

    fun(*t, xk, k1, u, parameters);

    for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + 0.5 * *dt * k1[i];}
    fun(*t + 0.5 * *dt, xk_temp, k2, u, parameters);

    for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + 0.5 * *dt * k2[i];}
    fun(*t + 0.5 * *dt, xk_temp, k3, u, parameters);

    for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + *dt * k3[i];}
    fun(*t + *dt, xk_temp, k4, u, parameters);

    for(int i = 0; i < dim; i++) {
        xk[i] += (*dt/6.00) * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]);
    }

    *t += *dt;
}

// dormand prince
void ode45(ode_function fun, double *t, double xk[], double u[], int dim, double *dt, void *parameters) {
    double k1[dim], k2[dim], k3[dim], k4[dim], k5[dim], k6[dim], k7[dim];
    double xk_temp[dim];
    const double atol = 1e-6, rtol = 1e-5; // absolute and relative tolerance
    const double dt_min = 1e-12;           // smallest allowed step size

    fun(*t, xk, k1, u, parameters); // k1 stays the same for retries

    while (1) {
        const double h = *dt; // step size of the current attempt

        // k2
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * (0.2 * k1[i]);}
        fun(*t + 0.2 * h, xk_temp, k2, u, parameters);

        // k3
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * (0.075 * k1[i] + 0.225 * k2[i]);}
        fun(*t + 0.3 * h, xk_temp, k3, u, parameters);

        // k4
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * ((44.0/45.0) * k1[i] - (56.0/15.0) * k2[i] + (32.0/9.0) * k3[i]);}
        fun(*t + 0.8 * h, xk_temp, k4, u, parameters);

        // k5
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * ((19372.0/6561.0) * k1[i] - (25360.0/2187.0) * k2[i] + (64448.0/6561.0) * k3[i] - (212.0/729.0) * k4[i]);}
        fun(*t + (8.0/9.0) * h, xk_temp, k5, u, parameters);

        // k6
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * ((9017.0/3168.0) * k1[i] - (355.0/33.0) * k2[i] + (46732.0/5247.0) * k3[i] + (49.0/176.0) * k4[i] - (5103.0/18656.0) * k5[i]);}
        fun(*t + h, xk_temp, k6, u, parameters);

        // 5th order solution, also the input for k7
        for(int i = 0; i < dim; i++) {xk_temp[i] = xk[i] + h * ((35.0/384.0) * k1[i] + (500.0/1113.0) * k3[i] + (125.0/192.0) * k4[i] - (2187.0/6784.0) * k5[i] + (11.0/84.0) * k6[i]);}
        fun(*t + h, xk_temp, k7, u, parameters);

        // estimate the error using the 4th order solution
        double err = 0.0;
        for(int i = 0; i < dim; i++) {
            double zk = xk[i] + h * ((5179.0/57600.0) * k1[i] + (7571.0/16695.0) * k3[i] + (393.0/640.0) * k4[i] - (92097.0/339200.0) * k5[i] + (187.0/2100.0) * k6[i] + (1.0/40.0) * k7[i]);
            double sc = atol + rtol * fmax(fabs(xk[i]), fabs(xk_temp[i])); // error scale
            double e = fabs(xk_temp[i] - zk) / sc;
            if (isnan(e) || e > err) {err = e;} // keep the largest error
        }

        // new step size, change limited to a factor between 0.2 and 5
        *dt = h * fmin(5.0, fmax(0.2, 0.9 * pow(err, -0.2)));

        // accept the step
        if (err <= 1.0) {
            for(int i = 0; i < dim; i++) {xk[i] = xk_temp[i];}
            *t += h;
            return;
        }

        // abort instead of looping forever
        if (*dt < dt_min) {exit(EXIT_FAILURE);}
    }
}