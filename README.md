# 3D Wave Equation Solver

A C++17 finite difference solver for a scalar wave in a cube. A Gaussian pulse spreads from the centre, reaches the walls and reflects. A second run adds a damping layer near each wall to study how much of the disturbance returns to the interior.

<p align="center"><img src="figures/wave-sections.png" width="600" alt="Displacement magnitude on three intersecting planes at time 0.8"></p>

The three planes cut the field at $x=0$, $y=0$ and $z=0$. The stepped colour scale on white represents displacement magnitude $|u|$. Values above 0.12 share the top colour. Where two translucent planes overlap, their colours blend.

## Boundary conditions

![Fixed wall and absorbing layer at the same time step](figures/boundary-comparison.gif)

Left: fixed wall. Right: a damping layer next to the same fixed outer faces.

The two panels use the same initial field, camera, time stamps and colour limits. Watch the field near the centre after the first reflection. A centre-to-face-to-centre trip takes approximately $2/c = 2.35$ model time units.

## Governing equation

For displacement $u(\mathbf{x},t)$ and constant wave speed $c$, the solver advances

$$
\frac{\partial^2 u}{\partial t^2}
+ \gamma(\mathbf{x})\frac{\partial u}{\partial t}
= c^2\nabla^2 u, \qquad \mathbf{x}\in[-1,1]^3.
$$

The pulse starts from rest. At interior nodes the initial displacement and velocity are

$$
u(\mathbf{x},0)=\exp\!\left(-\frac{x^2+y^2+z^2}{0.032}\right),
\qquad \partial_t u(\mathbf{x},0)=0.
$$

Both runs impose $u=0$ on the outer faces. In the fixed-wall run, $\gamma=0$ everywhere. In the absorbing run, let $d$ be the distance to the nearest face and $L=12h=0.30$ the layer thickness. The implemented damping profile is

$$
\gamma(d)=60\left[\max\left(0,1-\frac{d}{L}\right)\right]^2.
$$

For the continuous model, the energy balance explains the difference between the runs:

$$
E=\frac12\int_{\Omega}\left[(\partial_t u)^2+c^2|\nabla u|^2\right]\,dV,
\qquad
\frac{dE}{dt}=-\int_{\Omega}\gamma(\mathbf{x})(\partial_t u)^2\,dV.
$$

The fixed wall reflects the pulse. In the sponge layer, damping removes energy wherever the field has nonzero velocity. Some reflection can still occur.

## Discrete update

The seven-point spatial stencil uses the six nearest neighbours of each interior grid point $p$. Write their sum minus six times the centre value as $S_p^n$. With centred differences in time, $r=c\Delta t/h$ and $a_p=\gamma_p\Delta t/2$, the update becomes

$$
u_p^{n+1}
=\frac{2u_p^n-(1-a_p)u_p^{n-1}+r^2 S_p^n}{1+a_p}.
$$

Three arrays hold the previous, current and next fields. The solver initialises the previous field with $u_p^{-1}=u_p^0+\tfrac12 r^2S_p^0$, using the zero initial velocity. The undamped three-dimensional CFL condition is $3r^2\leq 1$.

| Quantity | Value |
|---|---:|
| Grid | $81^3$ nodes |
| Grid spacing $h$ | 0.025 |
| Wave speed $c$ | 0.85 |
| Time step $\Delta t$ | 0.01 |
| Courant number $r$ | 0.34 |
| Time interval | 0 to 3, in model units |
| Saved fields | Every 5 steps |
| Animation frames | Every 10 steps, 31 per run |

## Signed displacement

<p align="center"><img src="figures/signed-surface.png" width="530" alt="Signed displacement as height on the central plane"></p>

Height shows $u(x,y,0,t)$ at $t=0.8$. The mesh makes the positive crest and negative trough visible separately. The three-plane view above displays their magnitudes.

## Build and reproduce

The figures and comparison GIF are included in `figures/`. Regenerating them requires a C++17 compiler, Python 3 and about 260 MB for the raw fields.

**Linux or macOS** with Make, from the repository root:

```sh
python3 -m pip install -r requirements.txt
make figures
```

**Windows**, from an x64 Visual Studio Developer Command Prompt:

```bat
cl /std:c++17 /O2 /EHsc src\wave.cpp /Fe:wave.exe
wave.exe
py -m pip install -r requirements.txt
py render.py
```

`src/wave.cpp` runs both simulations and writes native 32-bit floating-point arrays to `output/`, with x varying fastest. `render.py` reads these fields, interpolates the central slices and writes the two stills and the synchronised comparison GIF. To change only the plotting style, rerun the renderer using the saved fields.
