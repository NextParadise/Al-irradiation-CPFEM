# Al-Mg-Si Alloy Irradiation Precipitation Analysis Results

> This document is a structured context file for use in downstream irradiation hardening modeling.
> It summarizes the precipitation kinetics simulation results of an Al-2.6Mg-2.98Si (wt.%) alloy under neutron irradiation at 323 K.

---

## 1. Simulation Conditions

| Parameter | Value |
|-----------|-------|
| Alloy system | Al-2.6Mg-2.98Si (wt.%) |
| Irradiation temperature | 323 K (50 degC), constant |
| Total irradiation time | ~1.3e9 s (~41 years) |
| Number of time steps | 52 (from N=0 to N=50326) |
| Simulation tool | Precipitation kinetics (likely MatCalc or similar KWN-based solver) |
| Data source file | raw_data.txt |
| Parsed CSV files | parsed_output/phase_data.csv, parsed_output/summary_data.csv |

## 2. Tracked Precipitate Phases

Five precipitate phases were tracked. Their physical identities in the Al-Mg-Si system are:

| Phase ID in data | Physical identity | Crystal structure | Stability |
|------------------|-------------------|-------------------|-----------|
| MG5SI6_B_DP | beta' (Mg5Si6) double-prism | Hexagonal | Metastable (transient) |
| B_PRIME_L | beta' lath | Hexagonal | Metastable (transient) |
| MGSI_B_P | beta'' precursor / GP zones | Monoclinic C2/m | Metastable (transient) |
| U1_PHASE | U1 phase | Trigonal | Stable but did NOT nucleate |
| U2_PHASE | U2 phase | Orthorhombic | Thermodynamically stable (final equilibrium phase) |

## 3. Precipitation Sequence

The observed sequential precipitation follows Ostwald's Step Rule:

```
Supersaturated solid solution
  -> MG5SI6_B_DP (beta', earliest, peak at ~1.5e6 s)
  -> B_PRIME_L (beta' lath, peak at ~2.4e7 s)
  -> MGSI_B_P (beta'', peak at ~1.0e8 s)
  -> U2_PHASE (stable, monotonic growth, saturates at ~3e8 s)
```

U1_PHASE never effectively nucleated (density < 1e-4 /m3 throughout).

## 4. Key Quantitative Results Per Phase

### 4.1 MG5SI6_B_DP (beta')
- Peak volume fraction: 5.1534% at time = 1.5e6 s
- Peak precipitate density: 3.737e24 /m3
- Peak average radius: ~1.9 nm
- Completely dissolved by: ~8.5e7 s
- Driving force turns negative at: ~2.7e7 s (value ~ -115 J/mol)
- Role: First transient phase, consumes most solute initially

### 4.2 B_PRIME_L (beta' lath)
- Peak volume fraction: 3.7396% at time = 2.4e7 s
- Peak precipitate density: 4.296e22 /m3
- Peak average radius: ~5.9 nm
- Completely dissolved by: ~1.7e8 s
- Driving force turns negative at: ~8.6e7 s (near zero: 0.68 J/mol)
- Role: Second transient phase, moderate lifetime

### 4.3 MGSI_B_P (beta'' precursor)
- Peak volume fraction: 1.3435% at time = 1.0e8 s
- Peak precipitate density: 5.797e21 /m3 (nearly constant during growth)
- Peak average radius: ~8.2 nm
- Completely dissolved by: ~7.6e8 s
- Driving force turns negative at: ~1.1e8 s (value ~ -304 J/mol)
- Role: Longest-lived transient phase

### 4.4 U2_PHASE (stable equilibrium phase)
- Final volume fraction: **7.7976%** (saturated from ~3.3e8 s onward)
- Final precipitate density: ~9.85e21 /m3 (slowly decreasing due to coarsening)
- Final average radius: **~11.9 nm** (still growing slowly)
- Driving force: Always positive, final value ~312 J/mol
- Role: **The only surviving phase at long irradiation times. This is the dominant phase for hardening calculations.**

### 4.5 U1_PHASE
- Volume fraction: ~0 throughout
- Precipitate density: negligible (< 1e-4 /m3)
- Not relevant for hardening calculations

## 5. Matrix Solute Evolution

| Time (s) | Mg (wt.%) | Si (wt.%) | Notes |
|-----------|-----------|-----------|-------|
| 0 | 2.600 | 2.980 | Initial composition |
| 1.5e6 | 0.122 | 0.058 | Rapid depletion (MG5SI6_B_DP peak) |
| 2.4e7 | 0.0019 | 0.968 | Si rebounds as beta' dissolves |
| 1.0e8 | 0.0009 | 0.830 | MGSI_B_P peak |
| 3.3e8 | 0.0009 | 0.413 | Near steady state |
| 1.3e9 | 0.0009 | 0.413 | Final steady state |

Key observations:
- Mg is the limiting solute element, depleted to ~0.001 wt.% very early
- Si shows a rebound from 0.058% to ~0.97% as MG5SI6_B_DP dissolves, then gradually decreases to 0.413%
- Final steady-state matrix: Al-0.001Mg-0.413Si (wt.%)

## 6. Three-Stage Evolution Timeline

| Stage | Time range (s) | Characteristics |
|-------|----------------|-----------------|
| I. Rapid nucleation | 0 ~ 2.4e7 | Metastable phases nucleate massively; MG5SI6_B_DP dominates; solute rapidly depleted |
| II. Competitive evolution | 2.4e7 ~ 3e8 | Metastable phases dissolve sequentially; U2_PHASE grows rapidly; solute redistribution |
| III. Steady-state coarsening | > 3e8 | Only U2_PHASE remains; volume fraction constant at ~7.80%; Ostwald ripening (radius grows, density decreases) |

## 7. Data for Hardening Model Input

### 7.1 Recommended approach

For irradiation hardening calculations, the key microstructural inputs are:
- **Precipitate volume fraction** f
- **Average precipitate radius** r
- **Precipitate number density** N

At any given irradiation time, only the phases with non-negligible volume fraction contribute to hardening.

### 7.2 Simplified hardening-relevant data (major phases only)

Below is a condensed table of the phases that meaningfully contribute to precipitation hardening at selected time points. Phases with volume fraction < 0.01% are omitted.

```
time_s, dominant_phases, U2_vol_frac, U2_radius_nm, U2_density_m3, B_PRIME_L_vol_frac, B_PRIME_L_radius_nm, MG5SI6_vol_frac, MG5SI6_radius_nm, MGSI_BP_vol_frac, MGSI_BP_radius_nm
0,             none,        0,       0,       0,       0,      0,       0,      0,      0,      0
3.1e5,         MG5SI6+B_PRIME,  0.0022, 0.858, 5.94e21,  0.007,  0.993,  0.0733, 0.678, 0,     0.489
1.5e6,         MG5SI6+B_PRIME+U2, 0.0648, 2.274, 1.208e22, 0.2482, 2.271, 5.1534, 1.383, 0.0043, 1.111
6.4e6,         ALL_FOUR,     0.4325, 4.369, 1.205e22, 1.6986, 4.497, 3.3466, 1.866, 0.1859, 4.226
1.4e7,         ALL_FOUR,     0.9149, 5.626, 1.205e22, 3.1764, 5.561, 1.2228, 2.143, 0.3597, 5.269
2.4e7,         B_PRIME+U2+MGSI, 1.3712, 6.444, 1.205e22, 3.7396, 5.865, 0.0924, 1.903, 0.5098, 5.921
8.5e7,         U2+MGSI,      4.335,  9.461, 1.205e22, 0.7513, 4.148, 0,      0,     1.2409, 7.960
1.1e8,         U2+MGSI,      5.2768, 10.103,1.205e22, 0.0056, 2.786, 0,      0,     1.3033, 8.087
1.7e8,         U2+MGSI,      6.3723, 10.756,1.205e22, 0,      0,     0,      0,     0.7392, 6.594
2.8e8,         U2_only,      7.7319, 11.464,1.205e22, 0,      0,     0,      0,     0.034,  3.760
3.8e8,         U2_only,      7.7976, 11.474,1.205e22, 0,      0,     0,      0,     0,      0
1.3e9,         U2_only,      7.7976, 11.882,9.852e21, 0,      0,     0,      0,     0,      0
```

Note: radius values above are in nm. In raw data they are in meters.

### 7.3 For Orowan/shearing hardening model

The classical precipitation hardening stress increment is:

**Orowan mechanism** (for non-shearable precipitates, r > r_critical):
```
Delta_sigma_Orowan = M * 0.4 * G * b * ln(2*r/b) / (pi * sqrt(1-nu) * lambda)
where lambda = sqrt(2*pi/(3*f)) * r  (inter-particle spacing)
```

**Shearing mechanism** (for shearable precipitates, r < r_critical):
```
Delta_sigma_shear = M * (gamma_APB / (2*b)) * sqrt(3*pi*f*r / (8*T_line))
```

For U2_PHASE in the steady-state regime (t > 3e8 s):
- f = 0.078 (7.8%)
- r = 10-12 nm
- N = ~1e22 /m3

These values suggest the precipitates are likely in the **Orowan bypass** regime given the relatively large radius (~12 nm).

### 7.4 Solid solution hardening input

Final matrix composition for solid solution hardening:
- Mg in solution: ~0.001 wt.% (negligible contribution)
- Si in solution: ~0.413 wt.% (moderate contribution)

## 8. Important Caveats

1. Volume fraction values for MG5SI6_B_DP reach 5.15%, which seems high. Verify if this is a modeling artifact or if the phase definition includes a non-standard normalization.
2. The simulation assumes radiation-enhanced diffusion (RED) is the primary mechanism accelerating kinetics at 323 K.
3. Irradiation-induced defect clusters (dislocation loops, voids, SIA clusters) are NOT included in this precipitation dataset. These must be modeled separately for a complete hardening model.
4. The data does not include irradiation dose (dpa) directly. The "Time (s)" column represents real irradiation time. Dose rate information is needed to convert to dpa.

## 9. File Paths for Raw Data Access

- Raw text data: `raw_data.txt`
- Parsed phase data (CSV): `parsed_output/phase_data.csv`
  - Columns: time_s, sim_time_s, temperature_K, MG_wt_pct, SI_wt_pct, phase, prec_density_num_per_m3, volume_frac, avg_radius_m, driving_force_J_per_mol
- Summary data (CSV): `parsed_output/summary_data.csv`
  - Columns: time_s, sim_time_s, temperature_K, MG_wt_pct, SI_wt_pct
- Parsed Excel: `parsed_output/parsed_data.xlsx` (sheets: summary, phases)
