<div align="center">

# Examples

**Five small programs that show how to use ode-solver**

[Single mass oscillator](#single-mass-oscillator) &nbsp;&middot;&nbsp;
[Van der Pol oscillator](#van-der-pol-oscillator) &nbsp;&middot;&nbsp;
[Lorenz attractor](#lorenz-attractor) &nbsp;&middot;&nbsp;
[Arenstorf orbit](#arenstorf-orbit) &nbsp;&middot;&nbsp;
[Single-track model](#single-track-vehicle-model)

<br>

[Back to the library](../README.md)

</div>

The examples are ordered from simple to more complex. Run all commands from the root folder of the repository. Every program writes its results as CSV files to `examples/results/`.

<br>

## Single mass oscillator

[`examples/sdof.c`](sdof.c) is the best place to start. It simulates the free vibration of a damped mass on a spring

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

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/sdof-dark.svg">
  <img src="../docs/sdof-light.svg" alt="Left: mass on a spring and a damper. Center: displacement with ode1, ode4 and the exact solution. Right: largest error of all four solvers over time" width="100%">
</picture>

<br>

<sub>Computed with <code>examples/sdof.c</code>. <code>ode4</code> lies on the exact solution, <code>ode1</code> decays too slowly and leaves the dashed envelope.</sub>

</div>

<br>

## Van der Pol oscillator

[`examples/vdp.c`](vdp.c) computes the phase portrait of the Van der Pol oscillator

$$
\ddot{x} - \mu \left(1 - x^2\right) \dot{x} + x = 0
$$

with `ode45`. It starts 576 trajectories on a grid. The damping adds energy for $|x| < 1$ and removes it for $|x| > 1$, so all of them end up on the same limit cycle.

<div align="center">

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/vdp-dark.svg">
  <img src="../docs/vdp-light.svg" alt="Phase portrait of the Van der Pol oscillator: trajectories from inside and outside approach one closed limit cycle" width="70%">
</picture>

<br>

<sub>Computed with <code>examples/vdp.c</code>. Arrows show the direction of motion.</sub>

<br>

</div>

```sh
make vdp
./bin/vdp
```

<br>

## Lorenz attractor

[`examples/lorenz.c`](lorenz.c) solves the Lorenz system [[1]](#references), the best-known example of chaos

$$
\dot{x} = \sigma (y - x), \qquad \dot{y} = x (\rho - z) - y, \qquad \dot{z} = x y - \beta z
$$

for two trajectories that start only $10^{-8}$ apart. The distance grows exponentially on average until both follow completely different paths.

<div align="center">

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/lorenz-dark.svg">
  <img src="../docs/lorenz-light.svg" alt="Left: two trajectories on the Lorenz attractor. Right: their distance grows from 1e-8 until both paths split at about t = 31" width="100%">
</picture>

<br>

<sub>Computed with <code>examples/lorenz.c</code>. Gray: both trajectories still lie on top of each other. Blue and orange: after the split.</sub>

<br>

</div>

```sh
make lorenz
./bin/lorenz
```

<br>

## Arenstorf orbit

[`examples/arenstorf.c`](arenstorf.c) computes a periodic orbit of a satellite around the earth and the moon, a classic benchmark for ODE solvers [[2, 3]](#references). After one period the satellite has to be back at its start, so the remaining distance shows the error directly.

<div align="center">

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/arenstorf-dark.svg">
  <img src="../docs/arenstorf-light.svg" alt="Left: closed orbit of a satellite around earth and moon with a magnified view of the moon. Right: step size of ode45, small close to the moon and large in between" width="100%">
</picture>

<br>

<sub>Computed with <code>examples/arenstorf.c</code>. Every dot is one step of <code>ode45</code>, the colors match in both figures. The orbit is shown in a frame that rotates with the earth and the moon.</sub>

<br>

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

<br>

## Single-track vehicle model

[`examples/stm.c`](stm.c) simulates the response of a linear single-track vehicle model [[4]](#references) to a steering step based on DIN ISO 7401. It runs all four solvers with step sizes from 1 to 180 ms and records the states, the computation time and the stability limit of each fixed-step method.

<div align="center">

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/stm-dark.svg">
  <img src="../docs/stm-light.svg" alt="Left: single-track vehicle model. Center: steering angle, yaw rate and sideslip angle after a steering step. Right: largest yaw rate error of all four solvers over time" width="100%">
</picture>

<br>

<sub>Computed with <code>examples/stm.c</code>. Sketch based on <a href="#references">[4]</a>, the angles are exaggerated. The error refers to <code>ode4</code> with a step size of 1 ms.</sub>

<br>

</div>

```sh
make stm
./bin/stm
```

<br>

## References

1. E. N. Lorenz: *Deterministic Nonperiodic Flow*, Journal of the Atmospheric Sciences 20 (2), 1963, pages 130-141.
2. E. Hairer, S. P. Nørsett, G. Wanner: *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd edition, Springer, 1993, page 129. [doi:10.1007/978-3-540-78862-1](https://doi.org/10.1007/978-3-540-78862-1)
3. R. F. Arenstorf: *Periodic Solutions of the Restricted Three Body Problem Representing Analytic Continuations of Keplerian Elliptic Motions*, American Journal of Mathematics 85 (1), 1963, pages 27-35.
4. D. Schramm, F. E. Kracht, P. M. Sieberg: *Modellbildung und Simulation der Dynamik von Kraftfahrzeugen*, 4th edition, Springer Vieweg, 2025. [doi:10.1007/978-3-662-71512-3](https://doi.org/10.1007/978-3-662-71512-3)
