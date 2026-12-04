# Starship Catch GNC

**6-DOF Orbital Belly-Flop Re-Entry, Successive Convexification (`SCvx`) Flip & Mechazilla Tower Catch GNC Simulation Engine** in dependency-free C++20 (`8,338` lines across `39` source/script/CMake files) with real-time 3D visualization in Raylib 5.5.

![Plasma Belly-Flop Re-Entry](docs/screenshots/plasma_bellyflop.png)
![SCvx 3-Engine Powered Flip](docs/screenshots/convex_flip_burn.png)
![Mechazilla Single-Engine Catch Settle](docs/screenshots/mechazilla_catch.png)

## Architecture

- **Custom Math & Optimization (`src/math/`):** Fixed-size `Vec<N>` / `Mat<R,C>`, Cholesky & Gauss-Jordan solvers, doubling `DARE` Riccati solver, Hamilton unit quaternions (`SO(3)` exp/log & Shepperd extraction), forward-mode `Dual<double, N>` autodiff, rotating-Earth WGS-style spherical geodesy (`LLA <-> ECEF <-> NED`), Primal-Dual ADMM `QP` solver, and `xoshiro256**` deterministic RNG.
- **6-DOF Rotating-Earth Physics (`src/physics/`, `src/sensors/`):** 500 Hz RK4 dynamics (`Coriolis`, centrifugal, $J_2$ gravity, US76 atmosphere + Dryden winds, Mach $0\text{--}25 \times$ AoA $0^\circ\text{--}95^\circ$ aero tables, Sutton-Graves convective heating, S-band plasma blackout), 2nd-order flap servos, cold-gas RCS, 3-2-1 gimbaled Raptors, and asynchronous IMU / baro / GPS / close-in tower LiDAR sensors.
- **Isolated Flight Software (`src/gnc/`):** 200 Hz `FlightComputer` strictly separated from truth physics (`SensorFrame` input only): 15-state `Dual<double, 15>` Error-State EKF (`Joseph` covariance updates + NIS gating), online Brent NPCG entry + bank-reversal corridor tracker, `Dual<double, 10>` free-final-time `SCvx` flip trajectory optimizer, DARE LQR + Center-of-Percussion pin regulation, and weighted pseudo-inverse flap/RCS/TVC control allocation.
- **3D Renderer, HUD & Benchmarks (`src/render/`, `src/sim/`, `src/bench/`):** Interactive 60 FPS Raylib scene (curved Earth, plasma sheath, articulating 4-flap ship, 3-2-1 engine plumes, 146 m tower + animated chopsticks, EKF 3-sigma ghosts) alongside CTest validation (`27/27`) and paired Monte Carlo harness.

## Build & Run

Prerequisites on Windows: CMake ($\ge 3.25$), Ninja, GCC (`-std=c++20`), and Python 3 (`numpy`, `matplotlib`) for plotting. Raylib 5.5 is fetched via CMake `FetchContent` (or reused from `C:/Users/Rishith/nbody/build/_deps/raylib-src` if present).

```powershell
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -Wno-deprecated
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

Executables produced in `build/`:

| Target | Purpose | Example Usage |
| :--- | :--- | :--- |
| `starship_catch_gnc.exe` | Interactive 3D simulation & HUD | `.\build\starship_catch_gnc.exe` |
| `starship_catch_gnc.exe --smoke 1.5` | Timed smoke verification (exit 0) | `.\build\starship_catch_gnc.exe --smoke 1.5` |
| `starship_catch_gnc.exe --capture-screenshots` | Renders plasma, flip & catch PNGs | `.\build\starship_catch_gnc.exe --capture-screenshots` |
| `gnc_validation.exe` | Runs 27 unit, EKF & full-mission gates | `.\build\gnc_validation.exe` |
| `monte_carlo.exe` | Paired `SCvx+LQR` vs `OpenLoop+PID` campaign | `.\build\monte_carlo.exe --runs 20` |

Generate all four 300-DPI telemetry & Monte Carlo figures (`docs/charts/*.png`) after running `monte_carlo.exe`:

```powershell
python scripts/plot.py
```

### Interactive Keyboard Controls

- `[1-5]` Switch scenario preset (`1`: Nominal Catch, `2`: 140 km Crossrange Divert, `3`: 18 m/s Wind Shear, `4`: 100 s Blackout, `5`: Catch-Gate Abort)
- `[T]` Cycle time-warp (`1x` to `20x`, auto-drops to `1x` at `PoweredFlip`)
- `[C]` Cycle camera (`Chase`, `TowerCam`, `FlapCam`)
- `[B]` / `[G]` / `[X]` Inject manual blackout, coastal gust, or abort command
- `[E]` Toggle EKF `3-sigma` ghosts & `SCvx` trajectory spline
- `[Space]` Pause/Resume, `[R]` Reset preset, `[P]` Save screenshot, `[Esc]` Exit

## Verification Results (Measured on Windows 11, i5-7200U, GCC 16.2)

Clean scratch Release build (`-std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic`) completed with **0 warnings**, static linking (`-static -static-libgcc -static-libstdc++`), and **27/27 CTest gates passing in 49.73 s**:

### Unit, Filter & Scenario Validation (`gnc_validation.exe`)

| Suite / Scenario | Measured Value | Gate | Status |
| :--- | :--- | :--- | :--- |
| `Dual<double,4>` vs central FD | `2.77e-12` | `< 1e-11` | PASS |
| ADMM QP KKT primal/dual residual | `3.19e-11` | `< 1e-08` | PASS |
| Doubling DARE Riccati residual | `2.77e-16` | `< 1e-12` | PASS |
| SCvx flip trajectory defect | `0.00195 m` | `< 1.0 m` | PASS |
| Geodesy `LLA -> ECEF -> NED -> LLA` | `4.66e-10 m` | `< 1e-09 m` | PASS |
| 600 s rotating-Earth J2 Jacobi drift | `1.01e-14` | `< 1e-10` | PASS |
| 50-seed ES-EKF NEES (15-state) | `14.429` | `[11.5, 18.5]` | PASS |
| 90 s plasma blackout EKF drift | `121.58 m` | `< 300 m` | PASS |
| Tower LiDAR 0.5 s snap-in error | `0.0502 m` | `< 0.06 m` | PASS |
| **Preset 1 (Nominal Catch)** | `pin_r=0.2252 m`, `vz=0.548 m/s`, `tilt=0.101 deg`, `clr=4.14 m`, `qdot=0.798 MW/m^2`, `qdyn=5.71 kPa`, `rev=8`, `eng=[3->2->1->0]` | `< 0.25 m` / `< 1.5 deg` / `> 0 m` | PASS |
| **Preset 2 (140 km Crossrange)** | `pin_r=0.1006 m`, `vz=0.538 m/s`, `tilt=0.536 deg`, `clr=5.31 m`, `rev=9` | `< 0.30 m` | PASS |
| **Preset 3 (18 m/s Wind Shear)** | `pin_r=0.2691 m`, `vz=0.572 m/s`, `tilt=5.684 deg`, `clr=4.28 m` | `< 0.35 m` | PASS |
| **Preset 4 (100 s Blackout)** | `pin_r=0.0611 m`, `ekf_bo=227.5 m` vs `raw_imu=3454.1 m`, `clr=4.66 m` | `< 0.30 m` & `< 300 m` | PASS |
| **Preset 5 (Catch-Gate Abort)** | Safe offshore splashdown `east=451.1 m`, `vz=1.990 m/s`, `tilt=2.04 deg`, `clr=205.11 m` | `> 80 m` clr | PASS |

### Telemetry & Paired Monte Carlo Campaign (`--runs 20`, `459.3 s` wall time)

Note: `monte_carlo.cpp` defaults to `n_runs = 20` paired dispersed flights (`40` full 500 Hz / 200 Hz flights across 4 threads on a 2-core i5-7200U) and supports arbitrary sample counts via `--runs N`.

| Metric | `NPCG + SCvx + DARE LQR` | `Open-Loop + Fixed PID` |
| :--- | :--- | :--- |
| Caught / Total | `4 / 20 (20.0%)` | `0 / 20 (0.0%)` |
| Safe Offshore Diverts | `8` (`0` tower collisions) | `0` (`20` crashed) |
| Pin Radial Error (`mean / p50 / p95 / max`) | `0.596 / 0.619 / 0.679 / 0.680 m` | `--` |
| Catch Tilt (`mean / p95`) | `0.766 / 1.060 deg` | `--` |
| Minimum Tower Clearance | `3.881 m` | `23155.075 m` (missed corridor) |
| Peak Stagnation Heat / Dynamic Pressure | `1.045 MW/m^2` / `11.00 kPa` | `1.016 MW/m^2` / `12.36 kPa` |
| EKF p95 Error (`blackout exit / 0.5 s LiDAR`) | `316.65 m` / `0.044 m` | `517.86 m` / `--` |
| Mean / p95 Propellant Consumed | `19097.0 kg` / `19905.0 kg` | `--` |

Generated CSV SHA-256 digests:
- `data/flight_telemetry.csv`: `b57747e634e6c00085edcfca3697d1ea131dd671d3f9e3f4964b4130d8e62bf8`
- `data/monte_carlo_scvx.csv`: `e5ebd67e8d7a11968a001c8768ec212c9f1d599a49a61b49cf10ffad22c76a39`
- `data/monte_carlo_pid.csv`: `eb88871a07e65249d7e160a11af5e1717bc237960867136bd814c9a97ebc081a`
- `data/monte_carlo_summary.csv`: `91192abef80bcf9cd2953eeb82a18c01e2ba91afd31d99b077394006ad666d62`

## Engineering Charts

| Entry Corridor & Loads | 15-State ES-EKF Through Blackout |
| :---: | :---: |
| ![Re-Entry Corridor](docs/charts/reentry_corridor.png) | ![Blackout EKF](docs/charts/blackout_ekf.png) |
| **SCvx Flip & 3-2-1 Shutdown Profile** | **20-Run Paired Monte Carlo CDF** |
| ![Flip Convex Profile](docs/charts/flip_convex_profile.png) | ![Monte Carlo Catch CDF](docs/charts/monte_carlo_catch.png) |

See [docs/DESIGN.md](docs/DESIGN.md) for the mathematical formulation and coordinate conventions.
