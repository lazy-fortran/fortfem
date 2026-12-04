---
title: Wave time stepping
---

First-order wave system with displacement-like \(q\), velocity-like \(v\) and
interconnection matrix \(C\):

$$ \dot q = -C^T v, \qquad \dot v = C q, \qquad E = \tfrac12\left(|q|^2 + |v|^2\right). $$

`advance_mixed_wave_midpoint` applies the implicit midpoint rule, which
conserves \(E\) and reverses exactly under \(\Delta t \to -\Delta t\). Two
modes with angular frequencies 1 and 1.7 rad/s are compared with the
closed-form oscillator solution. The program stops if the trajectory, the
energy or the time reversal fails its check.

![Modal amplitudes against time](|media|/output/example/mixed_acoustic_wave/mixed_acoustic_solution_1d.png)

```fortran
{!example/mixed_acoustic_wave/mixed_acoustic_wave.f90!}
```
