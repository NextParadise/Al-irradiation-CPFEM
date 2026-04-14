# -*- coding: utf-8 -*-
import os
import sys
import shutil
import io
from abaqus import *  # type: ignore
from abaqusConstants import *  # type: ignore
from odbAccess import *  # type: ignore


def log(msg):
    print(msg)
    sys.stdout.flush()


# ==========================================
# 1. Read Parameters & Parse Type
# ==========================================
param_file = "abaqus_params.txt"
dose_val = 0.0
model_type = ""

log(">> [Abaqus] Script started...")

if os.path.exists(param_file):
    try:
        f = open(param_file, 'r')
        data = f.read().strip()
        f.close()

        # Parse format: "Value, Type" (e.g., "1.5, CT")
        if ',' in data:
            parts = data.split(',')
            dose_val = float(parts[0])
            model_type = parts[1].strip()
            log(">> [Abaqus] Params loaded successfully.")
            log(">> [Abaqus] Dose = " + str(dose_val))
            log(">> [Abaqus] Type = " + model_type)
        else:
            dose_val = float(data)
            model_type = "CT"
            log(">> [Warning] Old format detected. Defaulting to CT.")

    except Exception as e:
        log(">> [Error] Read failed: " + str(e))
        sys.exit(1)
else:
    log(">> [Error] Param file not found!")
    sys.exit(1)

# ==========================================
# 2. Paths (unified umat/ directory)
# ==========================================
path = os.getcwd()
input_path = os.path.join(path, "model")
umat_path = os.path.join(path, "umat")

if model_type == "CT":
    input_file = os.path.join(input_path, 'Job-2.inp')
elif model_type == "POLY":
    input_file = os.path.join(input_path, "Job-1.inp")
else:
    log(">> [Error] Unknown model type: " + str(model_type))
    sys.exit(1)

postprocess = os.path.join(path, "postprocess")
result = os.path.join(path, "result")
umat_file = os.path.join(umat_path, "AL_IRRA_PORO.for")
material_coh = 'CRACK'
material_base = 'AL'
my_model = 'MYMODEL'

job_name = os.path.splitext(os.path.basename(input_file))[0]
odb_file = os.path.join(path, job_name + '.odb')
P_u = os.path.join(postprocess, "P_u.py")
J_integral_post = os.path.join(postprocess, "J_integral_post.py")
J_Energy = os.path.join(postprocess, "J_energy_test.py")
ES = os.path.join(postprocess, "ES.py")
plot = os.path.join(postprocess, "plot.py")

# ==========================================
# 3. Parameter Database
# ==========================================
# Dose-dependent parameters (same for both CT and POLY)
dose_db = {
    0.0:  {"DEFPREDIST": 0.0,      "INCLUSF": 0.009,       "TMAX": 500.0},
    1.1:  {"DEFPREDIST": 1.45e13,  "INCLUSF": 0.012507,    "TMAX": 400.0},
    2.2:  {"DEFPREDIST": 2.25e13,  "INCLUSF": 0.170618,    "TMAX": 350.0},
    3.14: {"DEFPREDIST": 3.2e13,   "INCLUSF": 1.780744,    "TMAX": 300.0},
    7.0:  {"DEFPREDIST": 4.0e13,   "INCLUSF": 38.494,      "TMAX": 241.0},
    8.5:  {"DEFPREDIST": 4.6e13,   "INCLUSF": 84.877,      "TMAX": 234.0},
    11.7: {"DEFPREDIST": 4.8e13,   "INCLUSF": 101.215,     "TMAX": 230.0},
    4.5:  {"DEFPREDIST": 1.3e13,   "INCLUSF": 0.0053,      "TMAX": 291.2},
}

# Model-specific parameters
model_defaults = {
    "CT":   {"POROSITY": 1, "HPRE": 4.3e-4, "PMUL": 0.38, "PDYN": 50.0,
             "EVALEPN": 0.32678, "SEVLEPN": 0.20740},
    "POLY": {"POROSITY": 1, "HPRE": 4.3e-4, "PMUL": 0.38, "PDYN": 50.0,
             "EVALEPN": 0.32678, "SEVLEPN": 0.20740},
}

# Shared constants (identical for CT and POLY)
shared = {
    "SIGMA0": 35.4716, "HRHO": 0.1, "SPRE": 1.10e-6,
    "POROS0": 0.00112, "PORO_A": 60.0076, "PORO_B": 0.1734,
}


# ==========================================
# 4. Material Functions
# ==========================================
def change_material_coh(Damage_Traction, Max_Distance, Elastic):
    """Set cohesive zone material properties (CT only)."""
    mdb.models[my_model].materials[material_coh].quadsDamageInitiation.setValues(  # type: ignore
        table=((Damage_Traction[0], Damage_Traction[1], Damage_Traction[2]), ))
    mdb.models[my_model].materials[material_coh].quadsDamageInitiation.damageEvolution.setValues(  # type: ignore
        type=DISPLACEMENT, table=((Max_Distance, ), ))  # type: ignore
    mdb.models[my_model].materials[material_coh].elastic.setValues(  # type: ignore
        table=((Elastic[0], Elastic[1], Elastic[2]), ))


def set_all_umat_params(dose_p, model_p, shared_p):
    """Set all UMAT parameters via PROPS array.

    PROPS layout (Fortran 1-based indexing):
      161-162: DISMOBDIST, DISIMMDIST  (from inp, unchanged)
      163-165: reserved (DISREAD compatibility, must be 0)
      166:     DEFPREDIST  (dose-dependent)
      167:     SIGMA0      (Peierls stress)
      168:     PMUL        (dislocation multiplication)
      169:     PDYN        (dynamic recovery)
      170:     HRHO        (forest hardening)
      171:     POROSITY    (0=CT, 1=POLY)
      172:     HPRE        (precipitate hardening)
      173:     SPRE        (precipitate diameter)
      174:     INCLUSF     (inclusion vol. fraction)
      175:     EVALEPN     (nucleation strain)
      176:     SEVLEPN     (nucleation std dev)
      177:     POROS0      (initial porosity)
      178:     PORO_A      (softening steepness)
      179:     PORO_B      (Cocks-Ashby growth)
    """
    mat = mdb.models[my_model].materials[material_base]  # type: ignore
    props = list(mat.userMaterial.mechanicalConstants)
    while len(props) < 179:
        props.append(0.0)
    # Clear reserved DISREAD slots (PROP(3)-PROP(5) must be 0)
    props[162] = 0.0   # PROPS(163)
    props[163] = 0.0   # PROPS(164)
    props[164] = 0.0   # PROPS(165)
    # Dose-dependent
    props[165] = dose_p["DEFPREDIST"]    # PROPS(166)
    props[173] = dose_p["INCLUSF"]       # PROPS(174)
    # Shared constants
    props[166] = shared_p["SIGMA0"]      # PROPS(167)
    props[169] = shared_p["HRHO"]        # PROPS(170)
    props[172] = shared_p["SPRE"]        # PROPS(173)
    props[176] = shared_p["POROS0"]      # PROPS(177)
    props[177] = shared_p["PORO_A"]      # PROPS(178)
    props[178] = shared_p["PORO_B"]      # PROPS(179)
    # Model-specific
    props[167] = model_p["PMUL"]         # PROPS(168)
    props[168] = model_p["PDYN"]         # PROPS(169)
    props[170] = float(model_p["POROSITY"])  # PROPS(171)
    props[171] = model_p["HPRE"]         # PROPS(172)
    props[174] = model_p["EVALEPN"]      # PROPS(175)
    props[175] = model_p["SEVLEPN"]      # PROPS(176)
    mat.userMaterial.setValues(mechanicalConstants=tuple(props))


def run_abaqus_job():
    """Submit and wait for Abaqus job."""
    my_job = mdb.Job(  # type: ignore
        name=job_name,
        model=my_model,
        userSubroutine=umat_file,
        numCpus=8,
        numDomains=16)
    my_job.submit()
    my_job.waitForCompletion()


# ==========================================
# 5. Look up dose in database
# ==========================================
found_params = None
for db_n, params in dose_db.items():
    if abs(db_n - dose_val) < 1e-6:
        found_params = params
        break

if found_params:
    log(">> [Success] Data Found in DB!")
    log("   - DEFPREDIST = " + str(found_params["DEFPREDIST"]))
    log("   - INCLUSF    = " + str(found_params["INCLUSF"]))
    log("   - TMAX       = " + str(found_params["TMAX"]))
else:
    log(">> [Error] Dose=" + str(dose_val) + " not found in database!")
    log(">> Available doses: " + str(list(dose_db.keys())))
    sys.exit(1)

model_p = model_defaults[model_type]

# ==========================================
# 6. Copy grain orientation data file
# ==========================================
grain_src = "grain_euler_CT.dat" if model_type == "CT" else "grain_euler_POLY.dat"
grain_dst = os.path.join(path, "grain_euler.dat")
shutil.copy2(os.path.join(umat_path, grain_src), grain_dst)
log(">> Grain data copied: " + grain_src)

# ==========================================
# 7. Import model and set all parameters
# ==========================================
mdb.ModelFromInputFile(name=my_model, inputFileName=input_file)  # type: ignore

log(">> Setting UMAT parameters via PROPS array...")
set_all_umat_params(found_params, model_p, shared)
log(">> UMAT parameters set successfully.")

# Set cohesive zone properties (CT only)
if model_type == "CT":
    tmax = found_params["TMAX"]
    change_material_coh([tmax, tmax, tmax], 0.08, [70000.0, 70000.0, 70000.0])
    log(">> Cohesive zone properties updated (TMAX=" + str(tmax) + ").")

# ==========================================
# 8. Submit job
# ==========================================
os.chdir(path)
log(">> Submitting Abaqus job: " + job_name)
run_abaqus_job()

# ==========================================
# 9. Check result and move ODB
# ==========================================
if not os.path.exists(odb_file):
    log(">> [Error] ODB file not found: " + odb_file)
    log(">> Job may have failed. Check .dat and .msg files.")
    sys.exit(1)

os.chdir(result)
sub_folder = model_type + str(dose_val)
if not os.path.exists(sub_folder):
    os.makedirs(sub_folder)
shutil.move(odb_file, sub_folder)
log(">> ODB moved to: " + os.path.join(result, sub_folder))

# ==========================================
# 10. Post-processing
# ==========================================
os.chdir(sub_folder)


def exec_py_file(filepath, globals_ns=None, locals_ns=None, encoding="utf-8"):
    if globals_ns is None:
        globals_ns = {}
    if locals_ns is None:
        locals_ns = globals_ns
    with io.open(filepath, "r", encoding=encoding, errors="strict") as f:
        code = f.read()
    compiled = compile(code, filepath, "exec")
    exec(compiled, globals_ns, locals_ns)
    return globals_ns, locals_ns


if model_type == "CT":
    exec_py_file(J_Energy, globals_ns={"__name__": "__main__"})
    log(">> J_Energy post-processing done.")
    exec_py_file(P_u, globals_ns={"__name__": "__main__"})
    log(">> P_u post-processing done.")
    exec_py_file(J_integral_post, globals_ns={"__name__": "__main__"})
    log(">> J_integral_post done.")
elif model_type == "POLY":
    exec_py_file(ES, globals_ns={"__name__": "__main__"})
    log(">> ES post-processing done.")
    exec_py_file(plot, globals_ns={"__name__": "__main__"})
    log(">> plot post-processing done.")

log(">> [Abaqus] Calculation Finished!")
log("--------------------------------")
