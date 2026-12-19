<div align="center">

# ode-solver

**A lightweight C library for ordinary differential equations**

Fixed-step and adaptive Runge-Kutta methods behind one simple interface.

![Language](https://img.shields.io/badge/C99-257de0?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-257de0?style=flat-square)
![Platforms](https://img.shields.io/badge/Linux%20%7C%20macOS%20%7C%20Windows-59636e?style=flat-square)

[Quick start](#quick-start) &nbsp;&middot;&nbsp;
[Solvers](#solvers) &nbsp;&middot;&nbsp;
[API](#api) &nbsp;&middot;&nbsp;
[Adaptive stepping](#adaptive-stepping) &nbsp;&middot;&nbsp;
[Examples](#examples)

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/solvers-dark.svg">
  <img src="docs/solvers-light.svg" alt="Left: error over step size for ode1, ode2 and ode4. Right: error over number of evaluations for all four solvers, ode45 needs about 100 times fewer than ode4" width="100%">
</picture>

<br>

<sub>Both figures were computed with this library, every dot is one run. The right one uses the <a href="examples/README.md#arenstorf-orbit">Arenstorf orbit</a> and leaves out fixed step sizes that are too large to follow it reliably.</sub>

</div>

<br>

## Overview

`odeslv` integrates systems of first-order differential equations of the form

$$
\dot{x} = f(t, x, u, p)
$$

with the state $x$, an optional input $u$ and your own parameters $p$. You write the right-hand side as a C function, the solver advances the state step by step.

- **One interface:** all solvers share the same signature, so switching the method means changing one name
- **Fixed or adaptive:** constant steps for predictable run time, or automatic step size control
- **You own the loop:** every call performs exactly one step, so it fits into any simulation loop
- **Small:** plain C99, one source file, no heap allocation, no dependencies beyond the standard library

<br>

## Quick start

```sh
git clone https://github.com/code-crown/ode-solver.git
cd ode-solver
make
```

This builds the shared library in `bin/`. You need `gcc` and `make`. On Windows, build from PowerShell or the command prompt, not from Git Bash.

The following program solves an exponential decay and compares it with the exact solution:

```c
#include <math.h>
#include <stdio.h>
#include "odeslv.h"

// dx/dt = -k * x
static void decay(double t, const double x[], double dx[], double u[], void *parameters) {
    (void)t;
    (void)u;
    const double k = *(const double *)parameters;
    dx[0] = -k * x[0];
}

int main(void) {
    double t = 0.0, dt = 0.01, k = 2.0;
    double x[1] = { 1.0 };

    for (int i = 0; i < 100; i++) {
        ode4(decay, &t, x, NULL, 1, &dt, &k);
    }

    printf("x(%.2f) = %.6f, exact: %.6f\n", t, x[0], exp(-k * t));
    return 0;
}
```

<br>

## Solvers

| Function | Method | Order | Evaluations per step | Step size |
|:---|:---|:---:|:---:|:---:|
| `ode1` | Forward Euler | 1 | 1 | fixed |
| `ode2` | Heun | 2 | 2 | fixed |
| `ode4` | Classic Runge-Kutta | 4 | 4 | fixed |
| `ode45` | Dormand-Prince | 5 | 7, plus 6 per rejected attempt | adaptive |

The order describes how quickly the error shrinks with the step size. Halving the step reduces the error of `ode1` by a factor of about 2, of `ode2` by about 4 and of `ode4` by about 16.

> [!TIP]
> `ode4` is a good default for a fixed time grid. Choose `ode45` when the solution alternates between fast and slow phases. All methods are explicit and therefore not intended for stiff systems.

<br>

## API

All declarations are in [`src/odeslv.h`](src/odeslv.h). Every solver has the same signature and advances `t` and `xk` in place:

```c
void ode4(ode_function fun, double *t, double xk[], double u[],
          int dim, double *dt, void *parameters);
```

| Argument | Description |
|:---|:---|
| `fun` | Right-hand side of the differential equation |
| `t` | Current time, advanced by one step |
| `xk` | State vector, overwritten with the new state |
| `u` | Input vector, constant during the step, may be `NULL` if unused |
| `dim` | Number of states |
| `dt` | Step size, updated by `ode45` only |
| `parameters` | Pointer to your own data, passed through to `fun` |

The right-hand side writes the derivatives to `dx`:

```c
typedef void (*ode_function)(double t, const double x[], double dx[],
                             double u[], void *parameters);
```

<br>

## Adaptive stepping

`ode45` estimates its error in every step. If the error is too large, the step is repeated with a smaller step size. Afterwards `dt` holds the suggestion for the next step.

To stop exactly at a given time, limit the step before each call:

```c
double h = dt;

while (t_end - t > 1e-9) {
    h = fmin(h, t_end - t);
    ode45(fun, &t, x, u, dim, &h, &p);
}
```

| Setting | Value |
|:---|:---:|
| Absolute tolerance | `1e-6` |
| Relative tolerance | `1e-5` |
| Step size change per attempt | factor 0.2 to 5 |
| Smallest step size | `1e-12` |

> [!IMPORTANT]
> The tolerances are fixed in the source code. If a step is rejected and the next step size would fall below the minimum, `ode45` ends the program with `exit(EXIT_FAILURE)`.

<br>

## Examples

The folder [`examples`](examples/README.md) contains five small programs, ordered from simple to more complex. Their page explains each one with equations, figures and sources.

| Example | Shows |
|:---|:---|
| [Single mass oscillator](examples/README.md#single-mass-oscillator) | All four solvers compared with an exact solution |
| [Van der Pol oscillator](examples/README.md#van-der-pol-oscillator) | Phase portrait with a limit cycle |
| [Lorenz attractor](examples/README.md#lorenz-attractor) | Chaos, two almost identical starts split over time |
| [Arenstorf orbit](examples/README.md#arenstorf-orbit) | Why an adaptive step size pays off |
| [Single-track vehicle model](examples/README.md#single-track-vehicle-model) | Steering step response and stability limits |

<br>

## Project structure

```text
ode-solver
├── src
│   ├── odeslv.h          Public interface
│   └── odeslv.c          Solvers
├── examples
│   ├── README.md         Examples explained, with figures
│   ├── sdof.c            Single mass oscillator
│   ├── vdp.c             Van der Pol oscillator
│   ├── lorenz.c          Lorenz attractor
│   ├── arenstorf.c       Satellite orbit around earth and moon
│   ├── stm.c             Single-track vehicle model
│   └── results           CSV output
├── docs                  Figures
├── NOTES.md              Known weaknesses and ideas for later
└── Makefile
```

<br>

## Used by

[mf52-tire-model](https://github.com/code-crown/mf52-tire-model), a Magic Formula 5.2 tire model in C, uses this library for its transient tire dynamics example.

<br>

## License

Released under the [MIT License](LICENSE).
