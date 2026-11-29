# 2D Reaction-Diffusion & Spiral-Wave Simulator

Numerical simulation of spiral-wave propagation in 2D excitable media, built to accompany my Directed Reading Programme on reaction-diffusion PDEs and cardiac arrhythmia.

## Mathematical Formulation
We solve the Barkley–FitzHugh–Nagumo system for fast membrane excitation $u(x,y,t)$ and slow recovery $v(x,y,t)$ on $[0, 50]^2$:

$$\frac{\partial u}{\partial t} = D \nabla^2 u + \frac{1}{\epsilon} u(1 - u)\left(u - \frac{v + b}{a}\right), \qquad \frac{\partial v}{\partial t} = u - v$$

- **Spatial discretization:** Second-order 5-point finite-difference Laplacian ($\Delta x = 0.25$) with zero-flux Neumann boundary conditions ($\nabla u \cdot \mathbf{n} = 0$).
- **Time integration:** Explicit Euler ($\Delta t = 0.01$), satisfying the 2D diffusive CFL stability condition $\Delta t < \frac{\Delta x^2}{4D}$.
- **Initial condition:** A broken planar wavefront with a refractory wake ($v > 0$), inducing spiral curl around the open wave tip.

## Results
| Stable Spiral ($a = 0.75$) | Spiral-Wave Breakup ($a = 0.55$) |
| :---: | :---: |
| ![Stable Spiral](spiral_stable.png) | ![Spiral Breakup](spiral_breakup.png) |