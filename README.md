# Computational Wave Dynamics

A C++17 finite difference solver for simulating three-dimensional wave propagation. The project investigates how waves propagate, reflect and dissipate under different boundary conditions.

## Governing Equation

The wave equation describes the propagation of disturbances through a medium, with applications in acoustics, electromagnetism and mechanics.

The three-dimensional scalar wave equation is given by

$$
\frac{\partial^2 u}{\partial t^2}=c^2\nabla^2 u
$$

where $u(\mathbf{x},t)$ represents the displacement of the wave field and $c$ is the wave speed.

Introducing a spatially dependent damping term gives

$$
\frac{\partial^2 u}{\partial t^2}+\gamma(\mathbf{x})\frac{\partial u}{\partial t}=c^2\nabla^2 u
$$

where $\gamma(\mathbf{x})$ determines the strength of damping.

The simulation begins with a Gaussian pulse centred within a cubic domain, $\mathbf{x}\in[-1,1]^3$, with zero initial velocity:

$$
u(\mathbf{x},0)=\exp\left(-\frac{x^2+y^2+z^2}{0.032}\right)
$$

$$
\frac{\partial u}{\partial t}(\mathbf{x},0)=0
$$

## Boundary Conditions

<p align="center">
  <img src="figures/boundary-comparison.gif" width="850" alt="Comparison of reflective and absorbing boundaries">
</p>

<p align="center">
  <i>Left: reflective boundaries. Right: absorbing boundary layers.</i>
</p>

Both simulations impose fixed outer boundaries, $u=0$.

In the reflective case, no damping is applied ($\gamma=0$), causing the wave to reflect upon reaching the boundary.

In the absorbing case, a damping layer is introduced near the boundaries to reduce reflections. The damping strength increases towards the outer faces according to

$$
\gamma(d)=\gamma_{\max}\left[\max\left(0,1-\frac{d}{L}\right)\right]^2
$$

where $d$ is the distance to the nearest boundary, $L$ is the thickness of the damping layer and $\gamma_{\max}$ is the maximum damping strength.

The energy of the wave field is given by

$$
E=\frac{1}{2}\int_\Omega\left[\left(\frac{\partial u}{\partial t}\right)^2+c^2|\nabla u|^2\right]dV
$$

Differentiating with respect to time gives

$$
\frac{dE}{dt}=-\int_\Omega\gamma(\mathbf{x})\left(\frac{\partial u}{\partial t}\right)^2dV
$$

Energy is conserved in the continuous undamped system, while the damping layer removes energy from the wave field and reduces reflections.

## Numerical Method

The wave equation is solved using the finite difference method, with second-order centred differences in both space and time.

The spatial Laplacian is approximated using a seven-point stencil, consisting of a central grid point and its six nearest neighbours.

$$
\nabla^2 u_p^n\approx\frac{\sum_{q\in N(p)}u_q^n-6u_p^n}{h^2}
$$

Here, $h$ is the grid spacing, $p$ is the central grid point, $n$ is the time step index and $N(p)$ denotes the six neighbouring points.

Defining

$$
r=\frac{c\Delta t}{h},\qquad a_p=\frac{\gamma_p\Delta t}{2}
$$

where $\Delta t$ is the time step and $\gamma_p$ is the damping coefficient at point $p$, the discrete update equation becomes

$$
u_p^{n+1}=\frac{2u_p^n-(1-a_p)u_p^{n-1}+r^2S_p^n}{1+a_p}
$$

where

$$
S_p^n=\sum_{q\in N(p)}u_q^n-6u_p^n
$$

Three arrays store the previous, current and next wave fields, allowing the solution to advance through time without storing the entire simulation in memory.

The undamped solver satisfies the three-dimensional Courant-Friedrichs-Lewy (CFL) stability condition:

$$
3\left(\frac{c\Delta t}{h}\right)^2\leq 1
$$

## Build and Reproduce

The numerical solver is implemented in C++17, with visualisations generated using Python and Matplotlib.

**Linux / macOS**

```sh
python3 -m pip install -r requirements.txt
make figures
```

**Windows**

```bat
cl /std:c++17 /O2 /EHsc src\wave.cpp /Fe:wave.exe
wave.exe
py -m pip install -r requirements.txt
py render.py
```

`src/wave.cpp` runs both simulations and stores the numerical solutions in `output/`.

`render.py` processes the saved wave fields and generates the visualisations in `figures/`.