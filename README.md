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
  <img src="docs/solvers-light.svg" alt="Left: error over step size for ode1, ode2 and ode4. Right: ode45 solution of a Van der Pol oscillator with its step size" width="100%">
</picture>

<sub>Both figures were computed with this library. Dots mark the individual runs on the left and the accepted steps on the right.</sub>

</div>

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

## Examples

The examples are ordered from simple to more complex.

### Single mass oscillator

[`examples/sdof.c`](examples/sdof.c) is the best place to start. It simulates the free vibration of a damped mass on a spring

$$
m \ddot{x} + c \dot{x} + k x = 0
$$

with all four solvers and compares them with the exact solution. The mass starts 0.1 m from its rest position, the step size is 10 ms:

```sh
make sdof
./bin/sdof
```

```text
solver   largest error [m]
ode1     2.5e-02
ode2     6.2e-04
ode4     3.1e-07
ode45    1.0e-09
```

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/sdof-dark.svg">
  <img src="docs/sdof-light.svg" alt="Left: displacement of the oscillator with ode1, ode4 and the exact solution. Right: largest error of all four solvers over time" width="100%">
</picture>

<sub>Computed with <code>examples/sdof.c</code>. <code>ode4</code> lies on the exact solution, <code>ode1</code> decays too slowly.</sub>

</div>

### Van der Pol oscillator

[`examples/vdp.c`](examples/vdp.c) computes the phase portrait of the Van der Pol oscillator

$$
\ddot{x} - \mu \left(1 - x^2\right) \dot{x} + x = 0
$$

with `ode45`. It starts 576 trajectories on a grid. The damping adds energy for $|x| < 1$ and removes it for $|x| > 1$, so all of them end up on the same limit cycle.

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/vdp-dark.svg">
  <img src="docs/vdp-light.svg" alt="Phase portrait of the Van der Pol oscillator: trajectories from inside and outside approach one closed limit cycle" width="70%">
</picture>

<sub>Computed with <code>examples/vdp.c</code>. Arrows show the direction of motion.</sub>

</div>

```sh
make vdp
./bin/vdp
```

### Lorenz attractor

[`examples/lorenz.c`](examples/lorenz.c) solves the Lorenz system [[1]](#references), the best-known example of chaos

$$
\dot{x} = \sigma (y - x), \qquad \dot{y} = x (\rho - z) - y, \qquad \dot{z} = x y - \beta z
$$

for two trajectories that start only $10^{-8}$ apart. The distance grows exponentially on average until both follow completely different paths.

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/lorenz-dark.svg">
  <img src="docs/lorenz-light.svg" alt="Left: two trajectories on the Lorenz attractor. Right: their distance grows from 1e-8 until both paths split at about t = 31" width="100%">
</picture>

<sub>Computed with <code>examples/lorenz.c</code>. Gray: both trajectories still lie on top of each other. Blue and orange: after the split.</sub>

</div>

```sh
make lorenz
./bin/lorenz
```

### Arenstorf orbit

[`examples/arenstorf.c`](examples/arenstorf.c) computes a periodic orbit of a satellite around the earth and the moon, a classic benchmark for ODE solvers [[2, 3]](#references). After one period the satellite has to be back at its start, so the remaining distance shows the error directly.

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/arenstorf-dark.svg">
  <img src="docs/arenstorf-light.svg" alt="Left: closed orbit of a satellite around earth and moon. Right: step size of ode45, small close to the moon and large in between" width="100%">
</picture>

<sub>Computed with <code>examples/arenstorf.c</code>. The orbit is shown in a frame that rotates with the earth and the moon.</sub>

</div>

```sh
make arenstorf
./bin/arenstorf
```

```text
solver    steps   evaluations   distance to start
ode45       117          1035   7.2e-04
ode4       1000          4000   7.9e+00
ode4      10000         40000   1.8e-02
ode4      30000        120000   4.8e-04
```

Close to the moon the step size has to be small, everywhere else it can be large. `ode45` adapts to this, while `ode4` needs more than 100 times as many evaluations for a similar accuracy. A distance of 1 corresponds to the distance between the earth and the moon.

### Single-track vehicle model

[`examples/stm.c`](examples/stm.c) simulates the response of a linear single-track vehicle model to a steering step based on DIN ISO 7401. It runs all four solvers with step sizes from 1 to 180 ms and records the states, the computation time and the stability limit of each fixed-step method.

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/stm-dark.svg">
  <img src="docs/stm-light.svg" alt="Left: yaw rate and sideslip angle after a steering step. Right: largest yaw rate error of all four solvers over time" width="100%">
</picture>

<sub>Computed with <code>examples/stm.c</code>. The reference is <code>ode4</code> with a step size of 1 ms.</sub>

</div>

```sh
make stm
./bin/stm
```

All examples write their results as CSV files to `examples/results/`.

## Project structure

```text
ode-solver
├── src
│   ├── odeslv.h          Public interface
│   └── odeslv.c          Solvers
├── examples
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

## References

1. E. N. Lorenz: *Deterministic Nonperiodic Flow*, Journal of the Atmospheric Sciences 20 (2), 1963, pages 130-141.
2. E. Hairer, S. P. Nørsett, G. Wanner: *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd edition, Springer, 1993, page 129. [doi:10.1007/978-3-540-78862-1](https://doi.org/10.1007/978-3-540-78862-1)
3. R. F. Arenstorf: *Periodic Solutions of the Restricted Three Body Problem Representing Analytic Continuations of Keplerian Elliptic Motions*, American Journal of Mathematics 85 (1), 1963, pages 27-35.

## Used by

[mf52-tire-model](https://github.com/code-crown/mf52-tire-model), a Magic Formula 5.2 tire model in C, uses this library for its transient tire dynamics example.

## License

Released under the [MIT License](LICENSE).
