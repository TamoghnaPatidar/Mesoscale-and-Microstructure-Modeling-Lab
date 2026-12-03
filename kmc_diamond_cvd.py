import numpy as np
import matplotlib.pyplot as plt

# ==============================================================================
# 1. CONSTANTS & REACTION NETWORK (1D Diamond CVD Model)
# ==============================================================================
k_B = 8.617333262e-5       # Boltzmann constant [eV / K]
d_layer = 0.089e-9         # Diamond {100} atomic layer thickness [m]

# 7 Elementary Reactions:
#   R0: C-H   -> C*      (H-abstraction by gas-phase H*)
#   R1: C*    -> C-H     (H-termination by gas-phase H*)
#   R2: C*    -> C-CH3   (CH3 adsorption from gas phase)
#   R3: C-CH3 -> C*      (Thermal CH3 desorption)
#   R4: C-CH3 -> C-H     (Lattice incorporation via H-assisted abstraction: h += 1)
#   R5: C*    -> C_sp2   (Thermal surface graphitization)
#   R6: C_sp2 -> C*      (Preferential atomic-H etching of sp2)

# Effective prefactors [s^-1]:
# Gas-surface impingement reactions (R0, R1, R2, R4, R6) scale with radical flux (~10^5 - 10^6 s^-1),
# whereas unimolecular thermal desorption/graphitization (R3, R5) use phonon attempt frequency (10^13 s^-1).
nu_eff = np.array([1.2e6, 4.0e5, 8.0e5, 1.0e13, 2.5e6, 1.0e13, 3.5e6])
Ea = np.array([0.32, 0.05, 0.08, 1.85, 0.38, 1.75, 0.45])  # Activation energies [eV]
required_state = np.array([0, 1, 1, 2, 2, 1, 3])


# ==============================================================================
# 2. SINGLE-TEMPERATURE 1D N-FOLD WAY SIMULATION
# ==============================================================================
def run_1d_cvd(T: float, n_sites: int = 60, n_steps: int = 30000, seed: int = 321, record_every: int = 200):
    """Run 1D N-fold way kMC diamond deposition at temperature T (Kelvin)."""
    rng = np.random.default_rng(seed)

    height = np.zeros(n_sites, dtype=int)   # Deposited diamond layers per site
    state = np.zeros(n_sites, dtype=int)    # 0=C-H, 1=C*, 2=C-CH3, 3=C_sp2

    buried_sp2_defects = 0
    buried_void_defects = 0

    # Arrhenius single-site rates [s^-1] at temperature T
    r_single = nu_eff * np.exp(-Ea / (k_B * T))
    time = 0.0

    # Time-series arrays for thickness vs. time plot
    history_time = [0.0]
    history_thickness_nm = [0.0]

    for step in range(1, n_steps + 1):
        # 1. Count carbons currently in each state (0, 1, 2, 3)
        counts_by_state = np.array([
            np.sum(state == 0),
            np.sum(state == 1),
            np.sum(state == 2),
            np.sum(state == 3),
        ])

        # 2. Reaction class propensities R_m = N_eligible * r_single
        rxn_propensities = counts_by_state[required_state] * r_single
        A = np.sum(rxn_propensities)

        # 3. N-Fold Way Selection: Pick REACTION first, then eligible CARBON site
        R1 = rng.random() * A
        chosen_rxn = int(np.searchsorted(np.cumsum(rxn_propensities), R1))

        req_s = required_state[chosen_rxn]
        eligible_sites = np.where(state == req_s)[0]
        chosen_site = int(rng.choice(eligible_sites))

        # 4. Execute chosen reaction
        if chosen_rxn == 0:          # R0: C-H -> C*
            state[chosen_site] = 1
        elif chosen_rxn == 1:        # R1: C* -> C-H
            state[chosen_site] = 0
        elif chosen_rxn == 2:        # R2: C* -> C-CH3
            state[chosen_site] = 2
        elif chosen_rxn == 3:        # R3: C-CH3 -> C*
            state[chosen_site] = 1
        elif chosen_rxn == 4:        # R4: Lattice Growth (height += 1)
            height[chosen_site] += 1
            state[chosen_site] = 0

            # Defect trapping check on left and right neighbors
            for nbr in [(chosen_site - 1) % n_sites, (chosen_site + 1) % n_sites]:
                left_h = height[(nbr - 1) % n_sites]
                right_h = height[(nbr + 1) % n_sites]

                # Buried sp2 inclusion (unetched sp2 site overtopped on both sides)
                if state[nbr] == 3 and left_h > height[nbr] and right_h > height[nbr]:
                    buried_sp2_defects += 1
                    height[nbr] = min(left_h, right_h)
                    state[nbr] = 0

                # Buried void / trapped-H pit (>= 3 layers behind both neighbors)
                elif (left_h - height[nbr]) >= 3 and (right_h - height[nbr]) >= 3:
                    buried_void_defects += 1
                    height[nbr] = min(left_h, right_h) - 1
                    state[nbr] = 0

        elif chosen_rxn == 5:        # R5: C* -> C_sp2
            state[chosen_site] = 3
        elif chosen_rxn == 6:        # R6: C_sp2 -> C* (etching)
            state[chosen_site] = 1

        # 5. Continuous-time Poisson clock advancement
        R2 = rng.random()
        time += -np.log(R2) / A

        if step % record_every == 0 or step == n_steps:
            history_time.append(time)
            history_thickness_nm.append(np.mean(height) * d_layer * 1e9)

    total_deposited = int(np.sum(height))
    total_defects = buried_sp2_defects + buried_void_defects
    thickness_nm = np.mean(height) * d_layer * 1e9
    growth_rate_um_hr = (np.mean(height) * d_layer * 1e6) / (time / 3600.0)
    defect_pct = (total_defects / max(total_deposited, 1)) * 100.0

    return {
        "T": T,
        "time": time,
        "thickness_nm": thickness_nm,
        "growth_rate_um_hr": growth_rate_um_hr,
        "total_defects": total_defects,
        "defect_pct": defect_pct,
        "height": height,
        "history_time": np.array(history_time),
        "history_thickness_nm": np.array(history_thickness_nm),
    }


# ==============================================================================
# 3. TEMPERATURE SWEEP (800 K to 1450 K, Multiple Seeds for Statistics)
# ==============================================================================
temperatures = np.array([800, 900, 1000, 1100, 1150, 1200, 1250, 1300, 1350, 1400, 1450], dtype=float)
n_seeds = 5

gr_means, gr_stds = [], []
def_means, def_stds = [], []
thick_means = []
rep_runs = {}

print(f"{'T (K)':>6} | {'Thickness (nm)':>14} | {'Growth Rate (um/hr)':>21} | {'Defect Conc (%)':>18}")
print("-" * 68)

for T in temperatures:
    gr_list, def_list, thick_list = [], [], []
    for s in range(n_seeds):
        res = run_1d_cvd(T=T, n_sites=60, n_steps=30000, seed=100 + s)
        gr_list.append(res["growth_rate_um_hr"])
        def_list.append(res["defect_pct"])
        thick_list.append(res["thickness_nm"])
        if s == 0:
            rep_runs[T] = res

    gr_means.append(np.mean(gr_list))
    gr_stds.append(np.std(gr_list, ddof=1))
    def_means.append(np.mean(def_list))
    def_stds.append(np.std(def_list, ddof=1))
    thick_means.append(np.mean(thick_list))

    print(
        f"{T:6.0f} | {thick_means[-1]:14.2f} | "
        f"{gr_means[-1]:9.2f} ± {gr_stds[-1]:6.2f} | "
        f"{def_means[-1]:8.3f} ± {def_stds[-1]:5.3f}"
    )


# ==============================================================================
# 4. GENERATE INDIVIDUAL DIAGNOSTIC & SCIENTIFIC PLOTS
# ==============================================================================
# Plot 1: Diamond Growth Rate vs. Temperature
plt.figure(figsize=(7, 5), dpi=140)
plt.errorbar(temperatures, gr_means, yerr=gr_stds, fmt="-o", color="#1f77b4",
             capsize=4, lw=2, markersize=6)
plt.title("Diamond Growth Rate vs. Temperature", fontweight="bold")
plt.xlabel("Substrate Temperature $T$ (K)")
plt.ylabel("Linear Growth Rate ($\\mu$m / hr)")
plt.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.savefig("plot1_growth_rate_vs_temp.png", bbox_inches="tight")
plt.show()

# Plot 2: Film Thickness vs. Physical Simulation Time
plt.figure(figsize=(7, 5), dpi=140)
for T_sel in [900.0, 1100.0, 1200.0, 1400.0]:
    r = rep_runs[T_sel]
    plt.plot(r["history_time"] * 1e3, r["history_thickness_nm"], lw=2, label=f"T = {int(T_sel)} K")
plt.title("Film Thickness vs. KMC Simulation Time", fontweight="bold")
plt.xlabel("Physical KMC Time (ms)")
plt.ylabel("Mean Film Thickness (nm)")
plt.legend(loc="upper left")
plt.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.savefig("plot2_thickness_vs_time.png", bbox_inches="tight")
plt.show()

# Plot 3: Final 1D Film Cross-Section (Optimal 1150 K vs. High-T 1400 K)
plt.figure(figsize=(7, 5), dpi=140)
x_sites = np.arange(60)
plt.plot(x_sites, rep_runs[1150.0]["height"] * d_layer * 1e9, "-o", markersize=3, lw=1.5,
         color="#2ca02c", label="T = 1150 K (Optimal CVD)")
plt.plot(x_sites, rep_runs[1400.0]["height"] * d_layer * 1e9, "-s", markersize=3, lw=1.5,
         color="#ff7f0e", label="T = 1400 K (High-T Defect Regime)")
plt.title("Final 1D Surface Profile Across Carbon Sites", fontweight="bold")
plt.xlabel("Carbon Site Index x")
plt.ylabel("Column Height (nm)")
plt.legend(loc="best")
plt.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.savefig("plot3_surface_profile.png", bbox_inches="tight")
plt.show()

# Plot 4: Bulk Defect Concentration vs. Temperature
plt.figure(figsize=(7, 5), dpi=140)
plt.errorbar(temperatures, def_means, yerr=def_stds, fmt="-s", color="#d62728",
             capsize=4, lw=2, markersize=6)
plt.title("Bulk Defect Concentration vs. Temperature", fontweight="bold")
plt.xlabel("Substrate Temperature $T$ (K)")
plt.ylabel("Defect Concentration (% of Deposited C)")
plt.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.savefig("plot4_defect_conc_vs_temp.png", bbox_inches="tight")
plt.show()