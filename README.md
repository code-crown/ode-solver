# ode-solver

![language](https://img.shields.io/badge/language-C99-blue)
![license](https://img.shields.io/badge/license-MIT-green)

a lightweight C library (`odeslv`) for the numerical integration of ordinary differential equations (ODEs).

> [!note]
> this project is a work in progress.

<br>

## features

- explicit solvers for systems of first-order ODEs
- fixed and adaptive step size methods
- user-defined inputs and parameters

<br>

## getting started

### prerequisites

- C99 compiler (the makefile uses `gcc`)
- `make`

### build

```sh
git clone https://github.com/code-crown/ode-solver.git
cd ode-solver
make
```

the shared library is written to `bin/` (`.so`, `.dylib` or `.dll`, depending on the platform).

<br>

## usage

```c
#include <stdio.h>
#include "odeslv.h"

/* dx/dt = -k * x */
static void decay(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    double k = *(double *)parameters;
    dx[0] = -k * x[0];
}

int main(void) {
    double t = 0.0, dt = 0.01, k = 2.0;
    double x[1] = { 1.0 };

    while (t < 1.0) {
        ode4(decay, &t, x, NULL, 1, &dt, &k);
    }

    printf("x(%.2f) = %f\n", t, x[0]);
    return 0;
}
```

<br>

## API

every solver advances the state `xk` and the time `t` by one step:

```c
void ode4(ode_function fun, double *t, double xk[], double u[],
          int dim, double *dt, void *parameters);
```

| function | method | step size |
|:---|:---|:---|
| `ode1` | forward euler | fixed |
| `ode2` | heun | fixed |
| `ode4` | classic runge-kutta (RK4) | fixed |
| `ode45` | dormand-prince | adaptive, updates `dt` |

<br>

## examples

`examples/stm.c` simulates a single-track vehicle model.

```sh
make stm
./bin/stm
```

<br>

## license

distributed under the MIT license. see [license](LICENSE) for details.