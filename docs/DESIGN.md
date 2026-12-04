# Starship Catch GNC — Flight Mechanics, Navigation & Guidance Design

## 1. Coordinate Frames & Geodesy

The simulation propagates full 6-DOF motion over a spherical rotating Earth ($R_E = 6{,}371{,}000.0\text{ m}$, $\omega_E = 7.2921159 \times 10^{-5}\text{ rad/s}$, $\mu = 3.986004418 \times 10^{14}\text{ m}^3/\text{s}^2$, $J_2 = 1.08263 \times 10^{-3}$, $g_0 = 9.80665\text{ m/s}^2$) implemented in `src/math/geodesy.hpp` and `src/math/geodesy.cpp`:

- **ECEF / Geodetic (LLA):** Earth-fixed Cartesian frame aligned with Greenwich Meridian ($+X$) and spin pole ($+Z$), converted to/from geodetic $(\phi, \lambda, h)$ to machine precision (`< 4.7e-10 m` round-trip error across global test points).
- **Topocentric Launch/Catch Site NED:** Origin at ground level directly below the Starbase catch point ($\phi_0 = 25.9972^\circ\text{ N}$, $\lambda_0 = -97.1571^\circ\text{ W}$, $h_0 = 0\text{ m}$), with $+x$ North, $+y$ East, and $+z$ Down. The catch cradle midpoint sits at $\mathbf{p}_{\text{pin,tgt}} = [0, 0, -115.0]^T\text{ m}$; the Mechazilla tower steel lattice truss occupies $x \in [-23.5, -12.5]\text{ m}$, $y \in [-5.5, 5.5]\text{ m}$, $z \in [-146.0, 0.0]\text{ m}$, giving a keep-out boundary $x \ge -6.5\text{ m}$.
- **Body Frame ($B$) & Quaternions:** Vehicle nose $+x_B$ from tail skirt toward nosecone ($x \in [0, 50]\text{ m}$), right wing/flap $+y_B$, dorsal/windward belly $+z_B$. Hamilton unit quaternions $q = [w, x, y, z]^T$ parameterize $R_{NB}(q) \in SO(3)$ mapping body vectors into site NED with exact exponential $\exp(\boldsymbol{\phi})$ and logarithmic $\log(q)$ maps via Shepperd's method (`src/math/quat.hpp`).

## 2. Vehicle Mass Properties & Rigid-Body Dynamics

Mass, longitudinal center-of-gravity $x_{\text{cg}}(m)$, and principal inertias $\mathbf{I}(m)$ interpolate linearly with propellant depletion between wet entry ($m_{\text{wet}} = 122{,}000\text{ kg}$, $22{,}000\text{ kg}$ usable methane/LOX) and dry tower catch ($m_{\text{dry}} = 100{,}000\text{ kg}$) in `src/physics/vehicle.cpp`. Dual catch pins sit at $x_{\text{pin}} = 38.0\text{ m}$.

`Dynamics::step` (`src/physics/dynamics.cpp`) integrates the 6-DOF rotating-Earth equations of motion with 500 Hz 4th-order Runge-Kutta (`{2 ms, 2 ms, 1 ms}` substeps per 5 ms flight-software tick):

$$\dot{\mathbf{p}} = \mathbf{v}, \qquad \dot{\mathbf{v}} = \frac{1}{m} R_{NB}(q)\,\mathbf{F}_{\text{body}} + \mathbf{g}_{J_2}(\mathbf{r}_c) - 2\,\boldsymbol{\omega}_E \times \mathbf{v} - \boldsymbol{\omega}_E \times (\boldsymbol{\omega}_E \times \mathbf{r}_c)$$

$$\dot{q} = \frac{1}{2}\,q \otimes \begin{bmatrix}0 \\ \boldsymbol{\omega}_B - R_{NB}^T\boldsymbol{\omega}_E\end{bmatrix}, \qquad \mathbf{I}\dot{\boldsymbol{\omega}}_B = \mathbf{M}_{\text{body}} - \boldsymbol{\omega}_B \times (\mathbf{I}\boldsymbol{\omega}_B), \qquad \dot{m} = -\sum_{i=1}^3 \dot{m}_i$$

On an unperturbed vacuum orbit, the 600 s J2 Jacobi constant and polar angular momentum drift remain $1.01 \times 10^{-14}$ and $3.86 \times 10^{-15}$ respectively.

## 3. Aero-Thermal Model & Plasma Blackout

- **Atmosphere & Winds (`src/physics/aero_thermal.cpp`):** US Standard Atmosphere 1976 (`us76`) spanning seven geopotential layers ($0\text{--}86\text{ km}$) plus tabulated upper-atmosphere extension ($86\text{--}130\text{ km}$), combined with jet stream ($32\text{ m/s}$ peak near $13\text{ km}$), boundary-layer wind, configurable coastal tower shear ($0\text{--}18\text{ m/s}$), and first-order Dryden turbulence.
- **High-AoA Belly-Flop Aerodynamics:** Bilinear tables across $M \in [0, 25]$ and total angle of attack $\alpha \in [0^\circ, 95^\circ]$ (mirrored via supplement for tail-first flow). At $\alpha = 72^\circ$, the hypersonic model yields $C_D \approx 1.48$, $L/D \approx 0.284$; subsonic belly-flop yields $C_D \approx 1.251$, $C_L \approx 0.12$.
- **Sutton-Graves Heating & S-Band Blackout:** Stagnation convective flux $\dot{q}_s = 1.7415\times 10^{-4}\sqrt{\rho/R_n}\,V^{3.08}$, radiative equilibrium wall temperature $T_w = (\dot{q}_s / (\varepsilon\sigma_{\text{SB}}))^{1/4}$, and ionization index $\Pi = \sqrt{\rho}\,V^{3.2}$. Plasma blackout severs 5 Hz GPS whenever $\Pi > \Pi_{\text{crit}} = 1.325 \times 10^{10}$ (nominally $92.1\text{ s}$ across $70.9\text{ km} \to 60.5\text{ km}$).

## 4. Actuators & Sensor Suite

- **Actuators (`src/physics/actuators.cpp`):** Four independent aero flaps (`FL-L`, `FL-R`, `AFT-L`, `AFT-R`) modeled as 2nd-order servos ($\omega_n = 14\text{ rad/s}$, $\zeta = 0.78$, $\pm 180^\circ/\text{s}$, $[0^\circ, 90^\circ]$), $50\text{ kN}\cdot\text{m}$ quantized cold-gas RCS pulses for exoatmospheric entry attitude hold, and 3 gimbaled Raptor engines ($1.5\text{ MN}$ max each, $30\%\text{--}100\%$ throttle with first-order lag, $\pm 12^\circ$ TVC 2nd-order gimbal dynamics) supporting discrete $3 \to 2 \to 1 \to 0$ shutdowns.
- **Sensors (`src/sensors/sensor_suite.cpp`):** Asynchronous 200 Hz coning/sculling-compensated strapdown IMU (random walks + Gauss-Markov turn-on bias drift), 20 Hz barometric altimeter, 5 Hz GPS (blocked during S-band blackout), and 20 Hz tower optical/LiDAR pose active at slant ranges $< 2{,}000\text{ m}$ ($\sigma_p = \sigma_0 + k_r r$).

## 5. 15-State Error-State EKF (`src/gnc/es_ekf.cpp`)

The navigation filter maintains nominal state $\hat{\mathbf{x}} = (\mathbf{p}, \mathbf{v}, q, \mathbf{b}_a, \mathbf{b}_g)$ and 15-element error covariance $P \in \mathbb{R}^{15\times 15}$ in rotating site NED. Each 200 Hz propagation step mechanizes $\hat{\mathbf{x}}$ using forward-mode `Dual<double, 15>` (`src/math/autodiff.hpp`) to extract the exact $15 \times 15$ state transition Jacobian $\Phi = \partial \delta\mathbf{x}_{k+1} / \partial \delta\mathbf{x}_k$ without finite-difference truncation error, exploiting block-sparsity and symmetry in $\Phi P \Phi^T + Q_d$. Measurement updates apply Joseph-stabilized covariance updates and $\chi^2$ Normalized Innovation Squared (NIS) gating across 6-DOF GPS, 1-DOF baro, and 6-DOF tower LiDAR. Over 50 Monte Carlo filter seeds, 15-state NEES averages `14.429` inside $[11.5, 18.5]$, 90 s blackout coast drift stays `121.6 m` (`< 300 m`), and LiDAR snap-in converges to `0.050 m` within `0.5 s`.

## 6. Hypersonic NPCG & Belly-Flop Guidance (`src/gnc/entry_guidance.cpp`)

From entry interface ($h = 120\text{ km}$, $V = 7.55\text{ km/s}$, $\gamma = -1.35^\circ$), the Numerical Predictor-Corrector Guidance (NPCG) solves at `1 Hz` via Brent's root finder for constant bank-angle magnitude $|\sigma| \in [8^\circ, 82^\circ]$ that nulls great-circle range-to-go to $h = 2\text{ km}$, using online drag-derived atmospheric density ratio estimation ($\hat{k}_\rho$). Whenever predicted stagnation heating or dynamic pressure exceeds $\dot{q}_{\max} = 1.15\text{ MW/m}^2$ or $q_{\max} = 16\text{ kPa}$, a bisection loop backs off bank toward wings-level lift to remain inside the thermal/load corridor. Discrete bank reversals with a velocity-scheduled heading deadband zero out crossrange (including 140 km lateral diverts), followed by subsonic belly-flop flap-lift steering (`h < 14.5 km`, $M < 1.8$) aligning heading with the flip plane prior to engine relight.

## 7. Free-Final-Time `SCvx` Flip & Tower Keep-Out (`src/gnc/scvx_flip.cpp`)

Terminal powered guidance solves a 20-node free-final-time Successive Convexification (`SCvx`) problem over $\tau \in [0, 1]$ with normalized state $\mathbf{x} = [\mathbf{r}, \mathbf{v}, m]^T \in \mathbb{R}^7$, thrust vector $\mathbf{u} \in \mathbb{R}^3$, and time-dilation $s = t_f$:

- Exact continuous linearization $(\mathbf{A}_k, \mathbf{B}_k^-, \mathbf{B}_k^+, \mathbf{S}_k, \mathbf{z}_k)$ across each sub-interval is computed simultaneously using RK4 augmented sensitivity integration driven by `Dual<double, 10>` automatic differentiation.
- Path and terminal constraints include convexified 3-engine thrust bounds ($T_{\min} \le \|\mathbf{u}\| \le T_{\max}$ via linearized lower-bound normal hyperplanes), tilt-angle cones, structural tower keep-out half-space $x_{\text{NED}} \ge -6.5\text{ m}$, and 2-engine $\to$ 1-engine pin-target terminal alignment at $(\mathbf{r}_f, \mathbf{v}_f)$.
- Each convex subproblem is solved by a custom sparse/dense Primal-Dual ADMM QP solver (`src/math/qp_solver.cpp`) reaching primal/dual KKT residuals `< 3.2e-11` cleanly, with `SCvx` defects converging to `0.002 m` cold and running `2.5–5 Hz` warm-started replans online in flight software.

## 8. Control Allocation, DARE LQR & Pin Regulation (`src/gnc/controller.cpp`, `flight_computer.cpp`)

- **Attitude & Translation Control:** Nonlinear quaternion error attitude tracker (rate/torque-limited braking curve) paired with infinite-horizon discrete double-integrator LQR gains obtained from a custom doubling Discrete Algebraic Riccati Equation (`DARE`) solver (`Riccati residual 2.77e-16`).
- **Weighted Pseudo-Inverse Allocator:** Distributes body torque commands $[\tau_x, \tau_y, \tau_z]^T$ simultaneously across four aero flaps ($q_{\text{dyn}}$-weighted effective Jacobian), cold-gas RCS thrusters (for exo-atmospheric entry), and active Raptor TVC gimbal angles via clamped minimum-norm allocation, cleanly transitioning from `100% Flaps` during hypersonic/subsonic descent to `100% TVC` during flip and hover settle.
- **Chopstick Pin Regulation & Offshore Abort Gate:** During final single-engine settle ($h_{\text{pin}} - 115 < 35\text{ m}$), Center-of-Percussion (`l_cop`) position/velocity feedback cancels the non-minimum-phase tail-gimbal zero while a low-pass wind-lean filter aligns catch pins over $[0, 0, -115]^T\text{ m}$ before commanding a $0.50\text{ m/s}$ flare descent. If horizontal offset exceeds `15 m` or tilt exceeds `16 deg` at the `h = 350 m` catch gate (or upon manual abort), flight software commands an autonomous `OffshoreDivert` to `(+450 m East, 0 m North)` for vertical ocean splashdown with `> 200 m` tower clearance.

## 9. Software Isolation & Benchmark Summary

Flight software (`FlightComputer` in `src/gnc/flight_computer.cpp`) has zero header dependencies on `dynamics.hpp`, `actuators.hpp`, `sensor_suite.hpp`, or `simulation.hpp`, consuming exclusively `SensorFrame` and returning `ActuatorCommand`. All 27 verification gates in `gnc_validation` pass in `49.7 s` (`0` compiler warnings), and a 20-run paired Monte Carlo comparison against an open-loop + fixed-PID baseline yields `0` tower collisions across all dispersed runs while establishing safe offshore abort safety margins.
