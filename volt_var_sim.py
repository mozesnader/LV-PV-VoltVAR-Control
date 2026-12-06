"""Rooftop PV overvoltage on a weak low-voltage feeder, and Volt-VAR (Q(U)) mitigation.

Feeder: one radial LV feeder with N houses in a chain, 400 V, 100 kVA base.
Voltage: linearised power flow (LinDistFlow), solved per 10-minute step.
Strategies compared:
  none  - PV inverters at unity power factor
  pf09  - fixed power factor 0.9 (absorbing), the cos(phi) setting
  qu    - IEEE 1547 Volt-VAR curve Q(U): +44 % at 0.92 pu, 0 in 0.98-1.02 pu, -44 % at 1.08 pu
  qu_pu - Q(U) plus Volt-Watt: PV output curtailed from 1.06 pu to zero at 1.10 pu (IEEE 1547 default)
  qu_pu_tuned - same, with curtailment starting at 1.03 pu (tuned, see volt_watt_tuning.csv)

Run:  python volt_var_sim.py
"""
import json
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

# --- network ------------------------------------------------------------------
N = 20                      # houses on the feeder
BASE_KVA = 100.0
R_SEG = 0.020               # pu per segment (~160 m of LV cable)
X_SEG = 0.012               # pu per segment

# --- customers ----------------------------------------------------------------
P_LOAD_PK = 2.0             # kW, peak household demand
PF_LOAD = 0.95              # lagging
PV_KW = 4.0                 # kW per PV system
S_INV = 5.0                 # kVA inverter rating
V_LIMIT_HI = 1.05           # ANSI C84.1 Range A upper limit (pu)
V_LIMIT_LO = 0.95

DT_H = 1 / 6               # 10-minute steps
T_STEPS = 144              # 24 h
SEED = 7


STRATEGIES = ["none", "pf09", "qu", "qu_pu", "qu_pu_tuned"]
LABELS = {"none": "Unity PF (no control)", "pf09": "Fixed PF 0.9",
          "qu": "Volt-VAR Q(U)", "qu_pu": "Volt-VAR + Volt-Watt (1.06)",
          "qu_pu_tuned": "Volt-VAR + Volt-Watt (1.03, tuned)"}
COLORS = {"none": "tab:red", "pf09": "tab:orange", "qu": "tab:blue",
          "qu_pu": "tab:green", "qu_pu_tuned": "tab:purple"}


def load_shape(hours):
    """Normalised residential demand: morning and evening peaks, mean about 0.5."""
    morning = np.exp(-((hours - 7.5) / 1.5) ** 2)
    evening = np.exp(-((hours - 19.5) / 2.5) ** 2)
    return 0.25 + 0.55 * morning + 0.9 * evening


def pv_shape(hours):
    """Clear-sky PV profile, 6:00 to 18:00."""
    x = np.clip((hours - 6.0) / 12.0, 0.0, 1.0)
    return np.sin(np.pi * x) ** 1.2


VW_START = {"qu_pu": 1.06, "qu_pu_tuned": 1.03}   # IEEE 1547 default, and the tuned setting


def volt_watt(v, start=1.06):
    """Volt-Watt: fraction of available PV output allowed at terminal voltage v.

    Curtailment begins at `start` and reaches zero output 0.04 pu higher.
    """
    return np.interp(v, [1.00, start, start + 0.04], [1.0, 1.0, 0.0])


def qu_fraction(v):
    """IEEE 1547 Volt-VAR curve, fraction of inverter rating (+ injects, - absorbs)."""
    return np.interp(v, [0.92, 0.98, 1.02, 1.08], [0.44, 0.0, 0.0, -0.44])


def build_inputs(pen, rng):
    hours = np.arange(T_STEPS) * DT_H
    has_pv = np.zeros(N, dtype=bool)
    k = int(round(pen * N))
    has_pv[rng.permutation(N)[:k]] = True
    # houses have different peak loads (+/- 25 %) and different cloud cover
    load_scale = 0.75 + 0.5 * rng.random(N)
    cloud = 0.85 + 0.15 * rng.random(N)

    p_load = load_shape(hours)[:, None] * P_LOAD_PK * load_scale[None, :]
    p_pv = pv_shape(hours)[:, None] * PV_KW * cloud[None, :] * has_pv[None, :]
    q_load = p_load * np.tan(np.arccos(PF_LOAD))
    return p_load, q_load, p_pv, has_pv


def inverter_q(strategy, v, p_pv, has_pv):
    """Reactive power from each inverter (kvar, + = injection)."""
    s = S_INV
    q_lim = np.sqrt(np.maximum(s**2 - p_pv**2, 0.0))
    if strategy == "none":
        return np.zeros_like(p_pv)
    if strategy == "pf09":
        q = -p_pv * np.tan(np.arccos(0.9))
        return np.where(has_pv[None, :], q, 0.0)
    if strategy in ("qu", "qu_pu", "qu_pu_tuned"):
        q = qu_fraction(v) * s
        q = np.clip(q, -q_lim, q_lim)
        return np.where(has_pv[None, :], q, 0.0)
    raise ValueError(strategy)


def solve_voltages(p_net, q_net):
    """LinDistFlow on a chain: v_i = 1 - sum_{k<=i} (r_k P_k + x_k Q_k).

    p_net, q_net: (T, N) net injections in pu, load positive.
    Segment k feeds node k, P_k = sum_{j>=k} p_net_j is the flow in that segment.
    """
    p_flow = np.cumsum(p_net[:, ::-1], axis=1)[:, ::-1]
    q_flow = np.cumsum(q_net[:, ::-1], axis=1)[:, ::-1]
    drop = np.cumsum(R_SEG * p_flow + X_SEG * q_flow, axis=1)
    v = 1.0 - drop
    losses = R_SEG * (p_flow**2 + q_flow**2)      # pu, per segment per step
    return v, losses


def run(strategy, pen, seed=SEED):
    rng = np.random.default_rng(seed)
    p_load, q_load, p_pv, has_pv = build_inputs(pen, rng)
    base = BASE_KVA
    p_load_pu, q_load_pu = p_load / base, q_load / base

    v = np.ones_like(p_pv)
    converged = False
    for _ in range(3000):                     # fixed point between inverter control and voltages
        frac = volt_watt(v, VW_START[strategy]) if strategy in VW_START else np.ones_like(v)
        p_act = p_pv * frac                  # kW actually produced
        q_inv = inverter_q(strategy, v, p_act, has_pv)
        p_net = p_load_pu - p_act / base
        q_net = q_load_pu - q_inv / base
        v_new, losses = solve_voltages(p_net, q_net)
        converged = np.max(np.abs(v_new - v)) < 1e-6
        v = 0.7 * v + 0.3 * v_new            # damped update: Volt-VAR/Watt loops can oscillate
        if converged:
            break
    # final consistent state
    frac = volt_watt(v, VW_START[strategy]) if strategy in VW_START else np.ones_like(v)
    p_act = p_pv * frac
    q_inv = inverter_q(strategy, v, p_act, has_pv)
    v, losses = solve_voltages(p_load_pu - p_act / base, q_load_pu - q_inv / base)

    dt = DT_H
    out = {
        "strategy": strategy,
        "penetration": pen,
        "v_max": float(v.max()),
        "v_min": float(v.min()),
        "pct_time_over_limit": float(100 * np.mean(v > V_LIMIT_HI)),
        "pct_time_under_limit": float(100 * np.mean(v < V_LIMIT_LO)),
        "losses_kwh": float(np.sum(losses) * base * dt),
        "pv_available_kwh": float(np.sum(p_pv) * dt),
        "pv_delivered_kwh": float(np.sum(p_act) * dt),
        "curtailed_kwh": float(np.sum(p_pv - p_act) * dt),
        "q_abs_kvarh": float(np.sum(np.maximum(-q_inv, 0.0)) * dt),
        "converged": bool(converged),
    }
    out["_v"] = v
    out["_q_inv_end"] = q_inv[:, -1]
    out["_hours"] = np.arange(T_STEPS) * DT_H
    return out


def strip(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


def plot_day(results):
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    labels = LABELS
    colors = COLORS
    for name, r in results.items():
        ax[0].plot(r["_hours"], r["_v"][:, -1], color=colors[name], label=labels[name])
        ax[1].plot(r["_hours"], r["_q_inv_end"], color=colors[name], label=labels[name])
    ax[0].axhline(V_LIMIT_HI, ls="--", color="k", lw=0.8)
    ax[0].axhline(V_LIMIT_LO, ls="--", color="k", lw=0.8)
    ax[0].set_ylabel("Voltage at end of feeder (pu)")
    ax[0].legend(loc="upper left")
    ax[1].set_ylabel("Inverter reactive power, house 20 (kvar)")
    ax[1].set_xlabel("Hour of day")
    ax[1].axhline(0, color="k", lw=0.5)
    fig.suptitle("100 % PV penetration: end-of-feeder voltage and reactive power")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "day_profile_end_of_feeder.png"), dpi=150)
    plt.close(fig)


def plot_sweep(sweep):
    pens = sorted({r["penetration"] for r in sweep})
    labels = LABELS
    colors = COLORS
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for s in STRATEGIES:
        rows = [r for r in sweep if r["strategy"] == s]
        ax[0].plot([100 * r["penetration"] for r in rows], [r["v_max"] for r in rows],
                   "o-", color=colors[s], label=labels[s])
        ax[1].plot([100 * r["penetration"] for r in rows], [r["pct_time_over_limit"] for r in rows],
                   "o-", color=colors[s], label=labels[s])
    ax[0].axhline(V_LIMIT_HI, ls="--", color="k", lw=0.8)
    ax[0].set_xlabel("PV penetration (% of houses)")
    ax[0].set_ylabel("Maximum voltage (pu)")
    ax[1].set_xlabel("PV penetration (% of houses)")
    ax[1].set_ylabel("Node-time above 1.05 pu (%)")
    ax[0].legend()
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "penetration_sweep.png"), dpi=150)
    plt.close(fig)


def volt_watt_tuning(starts=(1.06, 1.05, 1.04, 1.03)):
    """Volt-Watt start voltage versus overvoltage time and curtailed energy at 100 % PV."""
    global VW_START
    rows = []
    original = dict(VW_START)
    for st in starts:
        VW_START = {"qu_pu_tuned": st}
        r = run("qu_pu_tuned", 1.0)
        rows.append({"start_pu": st, "end_pu": round(st + 0.04, 2),
                     "v_max_pu": round(r["v_max"], 4),
                     "pct_time_over_1p05": round(r["pct_time_over_limit"], 2),
                     "curtailed_kwh": round(r["curtailed_kwh"], 1),
                     "pv_available_kwh": round(r["pv_available_kwh"], 1)})
    VW_START = original
    with open(os.path.join(RES, "volt_watt_tuning.csv"), "w", encoding="utf-8") as fh:
        keys = list(rows[0].keys())
        fh.write(",".join(keys) + "\n")
        for row in rows:
            fh.write(",".join(str(row[k]) for k in keys) + "\n")
    return rows


def plot_curve():
    v = np.linspace(0.90, 1.10, 401)
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(v, qu_fraction(v) * 100, color="tab:blue")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("Terminal voltage (pu)")
    ax.set_ylabel("Reactive power (% of inverter rating)")
    ax.set_title("Volt-VAR curve (IEEE 1547 category B style)")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "volt_var_curve.png"), dpi=150)
    plt.close(fig)


def main():
    os.makedirs(RES, exist_ok=True)
    pens = [0.25, 0.5, 0.75, 1.0]

    sweep = [strip(run(s, p)) for p in pens for s in STRATEGIES]
    full = {s: run(s, 1.0) for s in STRATEGIES}

    plot_day(full)
    plot_sweep(sweep)
    plot_curve()

    tuning = volt_watt_tuning()
    summary = {
        "setup": {
            "houses": N, "segment_r_pu": R_SEG, "segment_x_pu": X_SEG,
            "base_kva": BASE_KVA, "pv_kw": PV_KW, "inverter_kva": S_INV,
            "load_peak_kw": P_LOAD_PK, "step_minutes": 10, "seed": SEED,
        },
        "sweep": sweep,
        "volt_watt_tuning": tuning,
    }
    with open(os.path.join(RES, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"{'pen':>5} {'strategy':>8} {'vmax':>7} {'%>1.05':>8} {'%<0.95':>8} "
          f"{'loss kWh':>9} {'Qabs kvarh':>11} {'curt kWh':>9}")
    for r in sweep:
        print(f"{r['penetration']*100:5.0f} {r['strategy']:>8} {r['v_max']:7.4f} "
              f"{r['pct_time_over_limit']:8.2f} {r['pct_time_under_limit']:8.2f} "
              f"{r['losses_kwh']:9.2f} {r['q_abs_kvarh']:11.2f} {r['curtailed_kwh']:9.2f}")
    print("all converged:", all(r["converged"] for r in sweep))


if __name__ == "__main__":
    main()
