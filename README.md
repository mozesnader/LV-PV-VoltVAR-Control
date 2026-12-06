# Rooftop PV Overvoltage on a Weak LV Feeder: Volt-VAR and Volt-Watt Control

Rooftop PV on a residential low-voltage feeder pushes the voltage above the 1.05 pu limit at midday, once PV output exceeds local demand and the reverse flow raises the voltage along the feeder. This project simulates that problem on a 20-house radial feeder and compares control options: unity power factor, fixed power factor, the IEEE 1547 Volt-VAR curve, and Volt-VAR combined with Volt-Watt curtailment.

## Background

Field and simulation studies report the same pattern. Disfani et al. studied real California distribution feeders with rising PV penetration and found that volt/var control damps PV-induced overvoltage and voltage fluctuations more effectively than fixed power-factor control ([arXiv:1702.00527](https://arxiv.org/pdf/1702.00527)). A Malaysian 11 kV / 433 V residential network with 124 customers was tested with two volt/var set points at different PV penetrations ([ResearchGate](https://www.researchgate.net/publication/342465459_Mitigation_of_overvoltage_due_to_high_penetration_of_solar_photovoltaics_using_smart_inverters_voltvar_control)). The IEEE 1547 Volt-VAR function is the standard inverter response for this problem.

## Model

| Item | Value |
|---|---|
| Feeder | 20 houses in a radial chain, 400 V, 100 kVA base |
| Segment impedance | r = 0.020 pu, x = 0.012 pu (about 160 m of LV cable) |
| Load | 2 kW peak per house (±25 % spread), power factor 0.95 lagging |
| PV | 4 kW per system, clear-sky profile with per-house cloud factor, random placement |
| Inverter | 5 kVA, reactive power limited by √(S² − P²) |
| Time | 24 h in 10-minute steps |
| Voltage calculation | Linearised power flow (LinDistFlow), solved iteratively with the inverter controls |

Voltage at each house is `v_i = 1 − Σ_{k≤i} (r_k P_k + x_k Q_k)`, where `P_k` and `Q_k` are the flows in each segment. The inverter controls depend on voltage, so the solver iterates to a fixed point (damped, to 1e-6 pu).

## Control strategies

| Key | Strategy |
|---|---|
| `none` | Unity power factor |
| `pf09` | Fixed power factor 0.9, absorbing |
| `qu` | IEEE 1547 Volt-VAR: +44 % of rating at 0.92 pu, 0 in 0.98–1.02 pu, −44 % at 1.08 pu |
| `qu_pu` | Volt-VAR plus Volt-Watt with the IEEE 1547 default: curtailment from 1.06 pu to zero at 1.10 pu |
| `qu_pu_tuned` | Volt-VAR plus Volt-Watt with curtailment from 1.03 pu to zero at 1.07 pu |

![Volt-VAR curve](results/volt_var_curve.png)

## Results

### PV penetration sweep

Node-time above 1.05 pu is the percentage of node-time steps (all houses, all 10-minute steps) with voltage above 1.05 pu.

| PV penetration | Strategy | Max voltage (pu) | Node-time > 1.05 pu (%) | Losses (kWh/day) | Curtailed (kWh/day) |
|---|---|---|---|---|---|
| 50 % | Unity PF | 1.056 | 3.82 | 18.97 | 0 |
| 50 % | Fixed PF 0.9 | 1.033 | 0.00 | 23.47 | 0 |
| 50 % | Volt-VAR Q(U) | 1.046 | 0.00 | 18.34 | 0 |
| 50 % | Volt-VAR + Volt-Watt (tuned) | 1.038 | 0.00 | 16.99 | 11.5 |
| 75 % | Unity PF | 1.084 | 12.78 | 25.48 | 0 |
| 75 % | Fixed PF 0.9 | 1.053 | 1.88 | 33.01 | 0 |
| 75 % | Volt-VAR Q(U) | 1.062 | 7.19 | 26.73 | 0 |
| 75 % | Volt-VAR + Volt-Watt (1.06) | 1.062 | 7.19 | 26.66 | 0.3 |
| 75 % | Volt-VAR + Volt-Watt (tuned) | 1.045 | 0.00 | 20.92 | 36.1 |
| 100 % | Unity PF | 1.131 | 19.83 | 41.10 | 0 |
| 100 % | Fixed PF 0.9 | 1.086 | 12.40 | 54.52 | 0 |
| 100 % | Volt-VAR Q(U) | 1.085 | 14.03 | 50.32 | 0 |
| 100 % | Volt-VAR + Volt-Watt (1.06) | 1.071 | 13.06 | 43.76 | 20.1 |
| 100 % | Volt-VAR + Volt-Watt (tuned) | 1.050 | 0.28 | 28.24 | 90.5 |

Full table: [results/summary.json](results/summary.json) and the console output in [results/run_log.txt](results/run_log.txt).

![Penetration sweep](results/penetration_sweep.png)

### Volt-Watt tuning at 100 % PV

| Curtailment start (pu) | Max voltage (pu) | Node-time > 1.05 pu (%) | Curtailed (kWh/day) | Available PV (kWh/day) |
|---|---|---|---|---|
| 1.06 (IEEE default) | 1.071 | 13.06 | 20.1 | 531.5 |
| 1.05 | 1.064 | 11.81 | 38.0 | 531.5 |
| 1.04 | 1.057 | 8.02 | 61.5 | 531.5 |
| 1.03 | 1.050 | 0.28 | 90.5 | 531.5 |

### Day profile at 100 % PV

![Day profile](results/day_profile_end_of_feeder.png)

## Findings

- **Volt-VAR alone does not hold 1.05 pu at high penetration.** At 75 % and 100 % PV the Q(U) curve reduces the peak but leaves 7–14 % of node-time above 1.05 pu, because the inverter reactive capacity is small compared with the PV output (5 kVA for 4 kW).
- **A fixed power factor of 0.9 is more effective at reducing the peak in this feeder**, but it absorbs reactive power all day when PV is on, which raises the feeder losses (54.5 kWh/day against 41.1 kWh/day with no control at 100 % PV).
- **Volt-VAR with Volt-Watt starting at 1.03 pu keeps the feeder within 1.05 pu** at 50–75 % penetration with no violations, and at 100 % PV it reduces violations to 0.28 % of node-time. The cost is curtailment: 90.5 kWh/day of 531.5 kWh available at 100 % PV (about 17 %).
- **Undervoltage in the evening** (below 0.95 pu, 7.7–17 % of node-time) is not caused by PV. The Q(U) curve reduces it from 12.9 % to 7.7 % at 100 % PV.

## Files

| File | Contents |
|---|---|
| `volt_var_sim.py` | Feeder model, power flow, control strategies, sweep, and plots. Run with `python volt_var_sim.py` |
| `results/summary.json` | Sweep metrics and the Volt-Watt tuning table |
| `results/volt_watt_tuning.csv` | Volt-Watt tuning at 100 % PV |
| `results/penetration_sweep.png` | Maximum voltage and overvoltage time versus penetration |
| `results/day_profile_end_of_feeder.png` | 24-hour profile at 100 % PV |
| `results/volt_var_curve.png` | Q(U) curve |
| `results/run_log.txt` | Console output of the last run |

## Run

```powershell
python -m pip install numpy matplotlib
python volt_var_sim.py
```
