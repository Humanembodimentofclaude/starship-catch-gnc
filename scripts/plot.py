"""Generate 300 DPI dark-grid engineering figures from simulation CSV telemetry."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

DATA_DIR = Path("data")
OUT_DIR = Path("docs/charts")
OUT_DIR.mkdir(parents=True, exist_ok=True)

BG = "#0b1018"
PANEL = "#121a26"
GRID = "#243246"
FG = "#e4edf8"
MUTED = "#94a6be"
CYAN = "#38e2f8"
AMBER = "#fabc3c"
GREEN = "#34e498"
RED = "#f84a56"
MAGENTA = "#d85ae6"

plt.rcParams.update({
    "figure.facecolor": BG,
    "axes.facecolor": PANEL,
    "axes.edgecolor": GRID,
    "axes.labelcolor": FG,
    "axes.titlecolor": FG,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "grid.color": GRID,
    "grid.linestyle": "--",
    "grid.alpha": 0.65,
    "text.color": FG,
    "legend.facecolor": "#101722",
    "legend.edgecolor": GRID,
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
})


def load_csv(path: Path):
    return np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")


def us76_rho_vec(h_m: np.ndarray) -> np.ndarray:
    """Piecewise exponential fit matched to US76 density for corridor isolines."""
    z_km = np.array([0, 11, 20, 32, 47, 51, 71, 86, 95, 105, 120], dtype=float)
    r_kg = np.array([1.225, 3.639e-1, 8.803e-2, 1.322e-2, 1.427e-3, 8.616e-4,
                     6.421e-5, 6.958e-6, 1.393e-6, 2.325e-7, 2.222e-8], dtype=float)
    return np.exp(np.interp(h_m * 1e-3, z_km, np.log(r_kg)))


def plot_reentry_corridor(tel):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4), dpi=300)
    h_km = tel["alt"] * 1e-3
    v_kms = tel["speed"] * 1e-3
    t_s = tel["t"]
    bo = tel["blackout"] > 0.5

    # Corridor boundary curves: q_dot = 1.15 MW/m2 and q_dyn = 16 kPa.
    h_grid = np.linspace(15e3, 120e3, 400)
    rho_g = us76_rho_vec(h_grid)
    v_qdot = (1.15e6 / (1.7415e-4 * np.sqrt(rho_g / 1.20))) ** (1.0 / 3.08) * 1e-3
    v_qdyn = np.sqrt(2.0 * 16.0e3 / rho_g) * 1e-3
    v_bo_lo = (1.14e10 / np.sqrt(rho_g)) ** (1.0 / 3.2) * 1e-3

    ax1.fill_betweenx(h_grid * 1e-3, np.minimum(v_qdot, 8.2), 8.2, color=RED, alpha=0.14,
                      label="Thermal limit (>1.15 MW/m²)")
    ax1.plot(v_qdot, h_grid * 1e-3, color=RED, lw=1.6, ls="--")
    ax1.fill_betweenx(h_grid * 1e-3, np.minimum(v_qdyn, 8.2), 8.2, color=AMBER, alpha=0.12,
                      label="Dynamic pressure (>16 kPa)")
    ax1.plot(v_qdyn, h_grid * 1e-3, color=AMBER, lw=1.5, ls=":")
    ax1.plot(v_bo_lo, h_grid * 1e-3, color=MAGENTA, lw=1.2, ls="-.", alpha=0.85,
             label="Plasma blackout boundary")

    sc = ax1.scatter(v_kms, h_km, c=tel["t_wall"], cmap="inferno", s=8, zorder=4)
    if np.any(bo):
        ax1.plot(v_kms[bo], h_km[bo], color=MAGENTA, lw=3.0, alpha=0.75, label="S-band blackout arc", zorder=5)
    cb = fig.colorbar(sc, ax=ax1, pad=0.02)
    cb.set_label("Radiative Wall Temp $T_w$ (K)")
    ax1.set_xlim(0.0, 8.0)
    ax1.set_ylim(0.0, 125.0)
    ax1.set_xlabel("Earth-Relative Velocity (km/s)")
    ax1.set_ylabel("Altitude AGL (km)")
    ax1.set_title("Hypersonic Entry Corridor Envelope")
    ax1.grid(True)
    ax1.legend(loc="upper left", fontsize=8.0)

    # Time history of heat flux, dynamic pressure, and bank angle.
    ax2.plot(t_s, tel["q_conv"] * 1e-6, color=AMBER, lw=1.9, label="Stagnation $\\dot{q}_s$ (MW/m²)")
    ax2.axhline(1.15, color=RED, lw=1.1, ls="--", alpha=0.8)
    ax2.plot(t_s, tel["q_dyn"] * 1e-4, color=CYAN, lw=1.7, label="$q_{\\mathrm{dyn}}$ (x10 kPa)")
    ax2.axhline(1.60, color=CYAN, lw=1.0, ls=":", alpha=0.7)
    if np.any(bo):
        t0, t1 = t_s[bo][0], t_s[bo][-1]
        ax2.axvspan(t0, t1, color=MAGENTA, alpha=0.14, label=f"Plasma blackout ({t1 - t0:.1f} s)")
    ax2.set_xlabel("Mission Elapsed Time (s)")
    ax2.set_ylabel("Heat Flux (MW/m²)  /  $q_{\\mathrm{dyn}}$ (x10 kPa)")
    ax2.set_ylim(0.0, 1.85)
    ax2.grid(True)

    ax2b = ax2.twinx()
    ax2b.plot(t_s, tel["bank_deg"], color=GREEN, lw=1.2, alpha=0.85, label="NPCG Bank $\\sigma$ (deg)")
    ax2b.set_ylabel("Commanded Bank Angle (deg)", color=GREEN)
    ax2b.tick_params(axis="y", colors=GREEN)
    ax2b.set_ylim(-95, 95)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.0)
    ax2.set_title("Aero-Thermal Loads & NPCG Bank Modulation")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "reentry_corridor.png", dpi=300)
    plt.close(fig)


def plot_blackout_ekf(tel):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.5, 6.8), dpi=300, gridspec_kw={"height_ratios": [1.3, 1.0]})
    t = tel["t"]
    bo = tel["blackout"] > 0.5
    ldr = tel["lidar_locked"] > 0.5

    ekf_err = np.maximum(tel["ekf_pos_err"], 1e-3)
    ekf_3s = np.maximum(tel["ekf_pos_3sig"], 1e-3)
    raw_err = np.maximum(tel["raw_imu_err"], 1e-3)

    ax1.semilogy(t, raw_err, color=RED, lw=1.5, alpha=0.9, label="Raw Uncompensated IMU Drift (m)")
    ax1.semilogy(t, ekf_3s, color=CYAN, lw=1.3, ls="--", alpha=0.85, label="15-State ES-EKF $3\\sigma$ Bound (m)")
    ax1.semilogy(t, ekf_err, color=GREEN, lw=1.8, label="15-State ES-EKF Position Error (m)")
    if np.any(bo):
        t0, t1 = t[bo][0], t[bo][-1]
        ax1.axvspan(t0, t1, color=MAGENTA, alpha=0.16, label=f"S-Band Plasma Blackout ({t1 - t0:.1f} s)")
    if np.any(ldr):
        tl = t[ldr][0]
        ax1.axvline(tl, color=AMBER, lw=1.4, ls="-.", label=f"Tower LiDAR Lock (T+{tl:.1f} s)")
    ax1.axhline(300.0, color=AMBER, lw=1.0, ls=":", alpha=0.75)
    ax1.set_ylabel("3D Position Error (m, log)")
    ax1.set_title("15-State ES-EKF Navigation Performance Through Plasma Blackout & Tower LiDAR Acquisition")
    ax1.grid(True, which="both", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=8.5, ncol=2)

    # Bottom: Zoom around tower LiDAR lock (< 2 km) + NEES consistency overlay.
    if np.any(ldr):
        tl = t[ldr][0]
        mask = t >= (tl - 6.0)
    else:
        mask = t >= (t[-1] - 40.0)
    ax2.plot(t[mask], tel["ekf_pos_err"][mask], color=GREEN, lw=1.9, label="ES-EKF Pos Error (m)")
    ax2.plot(t[mask], tel["ekf_pos_3sig"][mask], color=CYAN, lw=1.3, ls="--", label="ES-EKF $3\\sigma$ (m)")
    ax2.axhline(0.06, color=AMBER, lw=1.2, ls=":", label="0.06 m LiDAR snap-in gate")
    if np.any(ldr):
        ax2.axvline(t[ldr][0], color=AMBER, lw=1.3, ls="-.")
    ax2.set_xlabel("Mission Elapsed Time (s)")
    ax2.set_ylabel("Terminal Error (m)")
    ax2.set_ylim(0.0, min(2.5, max(0.35, float(np.percentile(tel["ekf_pos_3sig"][mask], 95)) * 1.3)))
    ax2.grid(True)

    ax2b = ax2.twinx()
    ax2b.plot(t[mask], np.clip(tel["nees"][mask], 0.0, 45.0), color=MAGENTA, lw=1.0, alpha=0.65, label="NEES$_{15}$")
    ax2b.axhspan(11.5, 18.5, color=MAGENTA, alpha=0.10)
    ax2b.set_ylabel("15-State NEES", color=MAGENTA)
    ax2b.tick_params(axis="y", colors=MAGENTA)
    ax2b.set_ylim(0.0, 38.0)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.0)
    ax2.set_title("Terminal Tower LiDAR Acquisition & Filter Consistency")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "blackout_ekf.png", dpi=300)
    plt.close(fig)


def plot_flip_profile(tel):
    # Zoom on powered flip through catch (h < 900 m).
    m = tel["alt"] < 920.0
    t = tel["t"][m]
    t0 = t[0] if len(t) else 0.0
    dt = t - t0
    alt = tel["alt"][m]
    x = tel["x"][m]
    eng = tel["active_engines"][m]

    fig, axs = plt.subplots(2, 2, figsize=(13.2, 8.2), dpi=300)

    # 1. Side elevation (North x vs Altitude) with Mechazilla tower and keep-out half-space.
    ax = axs[0, 0]
    ax.add_patch(Rectangle((-23.5, 0.0), 11.0, 146.0, facecolor="#4a5568", edgecolor="#94a3b8", lw=1.4,
                           label="Mechazilla Tower (146 m)"))
    ax.plot([-12.5, 11.5], [115.0, 115.0], color=AMBER, lw=3.0, label="Chopsticks (h = 115 m)")
    ax.axvline(-6.5, color=RED, lw=1.4, ls="--", label="Keep-out ($x \\geq -6.5$ m)")
    colors = {0: MUTED, 1: GREEN, 2: CYAN, 3: AMBER}
    labels = {3: "3 Engines (Flip)", 2: "2 Engines (Translate)", 1: "1 Engine (Settle)", 0: "Belly-Flop / MECO"}
    for n_e in [0, 3, 2, 1]:
        idx = eng == n_e
        if np.any(idx):
            ax.scatter(x[idx], alt[idx], s=14, color=colors[n_e], label=labels[n_e], zorder=4)
    ax.set_xlabel("North Position $x_{\\mathrm{NED}}$ (m)")
    ax.set_ylabel("Altitude AGL (m)")
    ax.set_xlim(-35.0, max(95.0, float(np.max(x)) + 15.0))
    ax.set_ylim(0.0, 880.0)
    ax.set_title("SCvx Powered Flip & Tower Keep-Out Elevation")
    ax.grid(True)
    ax.legend(loc="upper right", fontsize=7.5)

    # 2. Pitch tilt & vertical sink rate.
    ax = axs[0, 1]
    ax.plot(dt, tel["tilt_deg"][m], color=CYAN, lw=1.9, label="Hull Tilt from Vertical (deg)")
    ax.set_ylabel("Tilt Angle (deg)", color=CYAN)
    ax.tick_params(axis="y", colors=CYAN)
    ax.set_xlabel("Time Since Terminal Entry (s)")
    ax.grid(True)
    axb = ax.twinx()
    axb.plot(dt, tel["vz"][m], color=AMBER, lw=1.8, label="Vertical Sink Rate $v_z$ (m/s)")
    axb.set_ylabel("Downward Sink Rate (m/s)", color=AMBER)
    axb.tick_params(axis="y", colors=AMBER)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axb.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.0)
    ax.set_title("90° Flip Rotation & Descent Arrest")

    # 3. 3-2-1-0 thrust profile & propellant mass.
    ax = axs[1, 0]
    ax.plot(dt, tel["thrust_n"][m] * 1e-6, color=AMBER, lw=2.0, label="Total Raptor Thrust (MN)")
    ax.step(dt, eng * 1.0, where="post", color=CYAN, lw=1.5, ls="--", label="Active Raptors (count)")
    ax.set_xlabel("Time Since Terminal Entry (s)")
    ax.set_ylabel("Thrust (MN)  /  Active Engines")
    ax.grid(True)
    axb = ax.twinx()
    axb.plot(dt, (tel["mass"][m] - 100000.0) * 1e-3, color=GREEN, lw=1.6, label="Propellant Reserve (t)")
    axb.set_ylabel("Propellant Remaining (tonnes)", color=GREEN)
    axb.tick_params(axis="y", colors=GREEN)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axb.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.0)
    ax.set_title("3 -> 2 -> 1 -> 0 Raptor Sequence & Propellant Burn")

    # 4. Pin radial error & chopstick closure.
    ax = axs[1, 1]
    ax.semilogy(dt, np.maximum(tel["pin_rad_err"][m], 1e-3), color=GREEN, lw=1.9, label="Pin Radial Error (m)")
    ax.axhline(0.25, color=RED, lw=1.2, ls="--", label="0.25 m Catch Gate")
    ax.set_xlabel("Time Since Terminal Entry (s)")
    ax.set_ylabel("Pin Radial Error (m, log)")
    ax.grid(True, which="both", alpha=0.45)
    axb = ax.twinx()
    axb.plot(dt, tel["chopstick_deg"][m], color=AMBER, lw=1.8, label="Chopstick Opening (deg)")
    axb.set_ylabel("Chopstick Angle (deg)", color=AMBER)
    axb.tick_params(axis="y", colors=AMBER)
    axb.set_ylim(-2.0, 36.0)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axb.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=8.0)
    ax.set_title("Pin-to-Chopstick Alignment & Cradle Engagement")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "flip_convex_profile.png", dpi=300)
    plt.close(fig)


def plot_monte_carlo(scvx, pid):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.5), dpi=300)

    sc_ok = scvx["caught"] > 0.5
    pd_ok = pid["caught"] > 0.5

    # Left: Empirical CDF of terminal pin radial error (all 300 paired runs).
    def ecdf(arr):
        s = np.sort(np.maximum(arr, 1e-4))
        y = np.arange(1, len(s) + 1) / len(s) * 100.0
        return s, y

    x_s, y_s = ecdf(scvx["pin_rad_err"])
    x_p, y_p = ecdf(pid["pin_rad_err"])
    ax1.semilogx(x_s, y_s, color=CYAN, lw=2.3,
                 label=f"NPCG + SCvx + DARE LQR (Catch: {100.0 * np.mean(sc_ok):.1f}%)")
    ax1.semilogx(x_p, y_p, color=RED, lw=2.0, ls="--",
                 label=f"Open-Loop + Fixed PID (Catch: {100.0 * np.mean(pd_ok):.1f}%)")
    ax1.axvline(0.25, color=GREEN, lw=1.3, ls=":", label="0.25 m Nominal Pin Gate")
    ax1.axvline(0.50, color=AMBER, lw=1.2, ls="-.", label="0.50 m Cradle Capture Margin")
    ax1.set_xlabel("Terminal Catch-Pin Radial Error (m, log scale)")
    ax1.set_ylabel("Cumulative Runs (%)")
    ax1.set_xlim(5e-3, max(2e3, float(np.max(pid["pin_rad_err"])) * 1.5))
    ax1.set_ylim(0.0, 102.0)
    ax1.set_title(f"{len(scvx)}-Run Paired Monte Carlo Pin-Error CDF")
    ax1.grid(True, which="both", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=8.5)

    # Right: Histogram of caught pin radial errors for SCvx + key metrics box.
    if np.any(sc_ok):
        pe = scvx["pin_rad_err"][sc_ok]
        bins = np.linspace(0.0, max(0.35, float(np.percentile(pe, 99.5)) * 1.15), 28)
        ax2.hist(pe, bins=bins, color=CYAN, alpha=0.72, edgecolor=BG, label="SCvx + LQR Caught Runs")
        p50 = float(np.percentile(pe, 50))
        p95 = float(np.percentile(pe, 95))
        ax2.axvline(p50, color=GREEN, lw=1.8, ls="-", label=f"Median: {p50:.3f} m")
        ax2.axvline(p95, color=AMBER, lw=1.8, ls="--", label=f"95th pct: {p95:.3f} m")
        ax2.axvline(0.25, color=RED, lw=1.3, ls=":", label="0.25 m Target")

        txt = (
            f"Paired Dispersed Runs: {len(scvx)}\n"
            f"SCvx+LQR Catch Rate : {np.sum(sc_ok)}/{len(scvx)} ({100.0 * np.mean(sc_ok):.1f}%)\n"
            f"SCvx+LQR Tower Hits : {int(np.sum(scvx['tower_hit'] > 0.5))}\n"
            f"SCvx+LQR Min Clear  : {np.min(scvx['min_clearance']):.2f} m\n"
            f"SCvx+LQR Catch Tilt : {np.percentile(scvx['catch_tilt_deg'][sc_ok], 95):.2f} deg (p95)\n"
            f"Open-Loop+PID Catch : {np.sum(pd_ok)}/{len(pid)} ({100.0 * np.mean(pd_ok):.1f}%)"
        )
        ax2.text(0.97, 0.95, txt, transform=ax2.transAxes, ha="right", va="top", fontsize=8.2,
                 family="monospace", bbox=dict(boxstyle="round,pad=0.45", facecolor="#0d141f", edgecolor=GRID))
    ax2.set_xlabel("Pin Radial Error at Chopstick Engagement (m)")
    ax2.set_ylabel("Run Count")
    ax2.set_title("SCvx + DARE LQR Catch Dispersion Distribution")
    ax2.grid(True)
    ax2.legend(loc="center right", fontsize=8.2)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "monte_carlo_catch.png", dpi=300)
    plt.close(fig)


def main():
    tel_path = DATA_DIR / "flight_telemetry.csv"
    if tel_path.exists():
        tel = load_csv(tel_path)
        plot_reentry_corridor(tel)
        plot_blackout_ekf(tel)
        plot_flip_profile(tel)
        print("Generated reentry_corridor.png, blackout_ekf.png, flip_convex_profile.png")

    scvx_path = DATA_DIR / "monte_carlo_scvx.csv"
    pid_path = DATA_DIR / "monte_carlo_pid.csv"
    if scvx_path.exists() and pid_path.exists():
        plot_monte_carlo(load_csv(scvx_path), load_csv(pid_path))
        print("Generated monte_carlo_catch.png")


if __name__ == "__main__":
    main()
