# Notes

Known weaknesses and ideas for later versions. Nothing here is scheduled yet.

## Known weaknesses

Ordered by importance, based on v2.0.3.

1. **`ode45` can end the program.** It calls `exit(EXIT_FAILURE)` when a step is rejected and the next step size would fall below the minimum. A library should leave this decision to the caller and return a status code instead.
2. **The tolerances are fixed.** `atol` and `rtol` are constants in `src/odeslv.c`. Anyone who needs a different accuracy has to change the source code.
3. **There are no automated tests.** A convergence test for every solver would check the order of the method and catch wrong coefficients or stage times immediately.
4. **`ode45` wastes one evaluation per step.** The last stage of an accepted Dormand-Prince step equals the first stage of the next one (FSAL, first same as last). Reusing it would reduce the cost from 7 to 6 evaluations per accepted step. This is only valid if the input `u` and the state are not changed between two steps.

## Ideas for later

### Solver struct

Adjustable tolerances, FSAL and implicit methods all need a place to keep settings and intermediate values between two steps. A solver struct could hold:

- tolerances and step size limits
- the Butcher tableau of the method
- work arrays, including the last stage for FSAL
- the Jacobian for implicit methods

This changes the interface, so it belongs in a new major version (v3.0.0). Doing it together with the status code breaks existing code only once.

### Suggested order

1. Add convergence tests, so that every later change can be checked.
2. Introduce the solver struct and return a status code.
3. Describe the explicit methods by Butcher tableaus with one common step function. New explicit methods then only need a new table.
4. Add implicit methods for stiff systems.

### Implicit methods

A Rosenbrock method, such as the one behind `ode23s` in MATLAB, is a good first step. It needs the Jacobian and solves linear systems, but no Newton iteration. The Van der Pol oscillator with $\mu = 1000$ is a suitable stiff test problem.
