# 2D Mixing Layer Simulation with Perturbations (Spectral Method)

This project simulates the temporal evolution of a 2D mixing layer (or jet flow) with imposed perturbations using a pseudo-spectral method.

---

## Governing Equations

The incompressible Navier–Stokes equations are solved:

$$
\frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} \cdot \nabla)\mathbf{u}
= -\nabla p + \nu \nabla^2 \mathbf{u}
$$

$$
\nabla \cdot \mathbf{u} = 0
$$

---

## Methodology

- Spatial discretization: Fourier pseudo-spectral method
- Time integration: Adams–Bashforth (4th order)
- Pressure treatment: Projection method
- Domain: periodic in both directions

---

## Physical Problem

- Initial condition: hyperbolic tangent velocity profile
- Perturbations: random fluctuations added to velocity field
- Objective: analyze instability growth and flow evolution

---

## Features

- Vorticity field computation
- Pressure reconstruction
- Mass conservation verification
- Visualization tools
