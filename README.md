# ode-solver

![Language](https://img.shields.io/badge/Language-C99-blue)
![License](https://img.shields.io/badge/License-MIT-green)

A lightweight C library (`odeslv`) for the numerical integration of ordinary differential equations (ODEs).

> [!NOTE]
> This project is a work in progress.

<br>

## Features

- Explicit solvers for systems of first-order ODEs
- Fixed and adaptive step size methods
- User-defined inputs and parameters

<br>

## Getting Started

### Prerequisites

- C99 compiler (the Makefile uses `gcc`)
- `make`

### Build

```sh
git clone https://github.com/code-crown/ode-solver.git
cd ode-solver
make
```

The shared library is written to `bin/` (`.so`, `.dylib` or `.dll`, depending on the platform).

<br>

## Usage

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

Every solver advances the state `xk` and the time `t` by one step:

```c
void ode4(ode_function fun, double *t, double xk[], double u[],
          int dim, double *dt, void *parameters);
```

| Function | Method | Step size |
|:---|:---|:---|
| `ode1` | Forward Euler | Fixed |
| `ode2` | Heun | Fixed |
| `ode4` | Classic Runge-Kutta (RK4) | Fixed |
| `ode45` | Dormand-Prince | Adaptive, updates `dt` |

<br>

## Examples

`examples/stm.c` simulates a single-track vehicle model.

```sh
make stm
./bin/stm
```

<br>

## License

Distributed under the MIT License. See [LICENSE](LICENSE) for details.