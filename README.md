# Al Alloy Irradiation Fracture Simulation Suite

A GUI-driven automation framework for simulating neutron-irradiation effects on aluminum alloy fracture toughness using Abaqus FEA with a custom UMAT.

## Overview

This tool automates the full simulation pipeline:
1. User inputs irradiation dose and specimen type via GUI
2. Parameters are written to a config file and passed to Abaqus
3. Abaqus runs the FE model with a custom irradiation-damage UMAT (`AL_IRRA_PORO.for`)
4. Post-processing scripts extract load-displacement data, compute J-integrals, and generate plots

## Project Structure

```
Total_Software/
├── Calc_Al_v1.0.py          # GUI launcher (tkinter)
├── calc_abaqus.py           # Abaqus Python script (runs inside Abaqus)
├── abaqus_params.txt        # Runtime parameter file (auto-generated)
├── model/
│   ├── Job-1.inp            # Abaqus input: polycrystalline bulk specimen (POLY)
│   └── Job-2.inp            # Abaqus input: CT fracture specimen (CT)
├── umat/
│   ├── AL_IRRA_PORO.for     # Main UMAT: irradiation + porosity constitutive model
│   ├── DISEVO3.for          # Dislocation evolution subroutine
│   ├── Directions.for       # Crystal orientation utilities
│   ├── FIT.for              # Material parameter fitting routines
│   ├── POROPROPS.for        # Porosity properties
│   ├── POROSITY.for         # Porosity evolution
│   └── uexternaldb.for      # External database interface
├── postprocess/
│   ├── P_u.py               # Extract load-displacement (P-u) data from ODB
│   ├── J_integral_post.py   # Compute J-integral and J-R curve (CT specimen)
│   ├── J_energy_test.py     # Energy-based J calculation
│   ├── ES.py                # Elastic-plastic stress/strain post-processing
│   └── plot.py              # Result plotting utilities
└── result/                  # Output directory (CSV, PNG, ODB)
```

## Requirements

- **Abaqus** (with Python 2.7 scripting environment)
- **Python 3.x** (for GUI: `tkinter`)
- **Fortran compiler** compatible with Abaqus (e.g., Intel Fortran)
- Python packages for post-processing: `matplotlib`, `numpy`

## Usage

1. Launch the GUI:
   ```bash
   python Calc_Al_v1.0.py
   ```

2. In the GUI:
   - Select specimen type: **CT试样** (CT fracture specimen) or **多晶块体** (polycrystalline bulk)
   - Enter thermal neutron irradiation dose (×10²⁶ n/m²)
   - Click **写入参数并运行 Abaqus**

3. The tool will:
   - Write parameters to `abaqus_params.txt`
   - Submit the Abaqus job with the UMAT
   - Run post-processing scripts automatically
   - Save results (CSV + plots) to `result/`

## Specimen Types

| Code | Description | Input File | Key Output |
|------|-------------|------------|------------|
| `CT` | Compact Tension fracture specimen | `model/Job-2.inp` | J-R curve, J-integral |
| `POLY` | Polycrystalline bulk specimen | `model/Job-1.inp` | Stress-strain, elastic modulus |

## CT Specimen Geometry

| Parameter | Value |
|-----------|-------|
| Width W | 17.0 mm |
| Initial crack a₀ | 5.95 mm (0.35W) |
| Thickness B | 8.0 mm |
| Ligament b₀ | 11.05 mm |

## Material Context

The UMAT models Al-Mg-Si alloy (e.g., Al5052 / Al-2.6Mg-2.98Si wt.%) under neutron irradiation, incorporating:
- Irradiation-induced hardening via dislocation loop density evolution
- Porosity/void growth under irradiation
- Crystal plasticity with orientation-dependent slip
- Precipitation kinetics context from `precipitation_analysis_context.md`
