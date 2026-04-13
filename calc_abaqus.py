# -*- coding: utf-8 -*-
import os
import sys
import time
import glob
from abaqus import * # type: ignore
from abaqusConstants import * # type: ignore
from odbAccess import * # type: ignore
import numpy as np
import csv
import shutil
import io
import re

# Helper function: print and flush stdout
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
        
        # Parse the format: "Value, Type" (e.g., "1.5, CT")
        if ',' in data:
            parts = data.split(',')
            dose_val = float(parts[0])
            model_type = parts[1].strip() # Remove whitespace
            
            log(">> [Abaqus] Params loaded successfully.")
            log(">> [Abaqus] Dose = " + str(dose_val))
            log(">> [Abaqus] Type = " + model_type)
        else:
            # Fallback for old format (just a number)
            dose_val = float(data)
            model_type = "CT" # Default or Error
            log(">> [Warning] Old format detected. Defaulting to CT.")

    except Exception as e:
        log(">> [Error] Read failed: " + str(e))
        sys.exit(1)
else:
    log(">> [Error] Param file not found!")
    sys.exit(1)

##################### Input #######################
path = os.getcwd()
input_path = os.path.join(path,"model")

if model_type == "CT":
    input_file = os.path.join(input_path,'Job-2.inp')
    umat_path = os.path.join(path,"umat-CT")
elif model_type == "POLY":
    input_file = os.path.join(input_path,"Job-1.inp")
    umat_path = os.path.join(path,"umat-POLY")
else:
    log(">> [Error] Unknown model type: " + str(model_type))
    sys.exit(1)
postprocess = os.path.join(path,"postprocess")
result = os.path.join(path,"result")
umat_file = os.path.join(umat_path,"AL_IRRA_PORO.for")
material_coh = 'CRACK'
material_base = 'AL'
my_model = 'MYMODEL'
#------------------------------------#

job_name = os.path.splitext(os.path.basename(input_file))[0]
log_file = os.path.join(path,'job.log')
odb_file =os.path.join(path, job_name +'.odb')
P_u = os.path.join(postprocess,"P_u.py")
J_integral_post = os.path.join(postprocess,"J_integral_post.py")
J_Energy = os.path.join(postprocess,"J_energy_test.py")
ES = os.path.join(postprocess,"ES.py")
plot = os.path.join(postprocess,"plot.py")
#------------------------------------#
####################################################

################### Change material ################
def change_material_coh(Damage_Traction, Max_Distance, Elastic):
    mdb.models[my_model].materials[material_coh].quadsDamageInitiation.setValues(table=((
        Damage_Traction[0], Damage_Traction[1], Damage_Traction[2]), ))
    mdb.models[my_model].materials[material_coh].quadsDamageInitiation.damageEvolution.setValues(
        type=DISPLACEMENT, table=((Max_Distance, ), ))  # type: ignore
    mdb.models[my_model].materials[material_coh].elastic.setValues(table=((Elastic[0],
        Elastic[1], Elastic[2]), ))
        
def change_material_base(PRE):
    mat = mdb.models[my_model].materials[material_base]
    props = list(mat.userMaterial.mechanicalConstants)
    props[165] = PRE
    mat.userMaterial.setValues(mechanicalConstants=tuple(props))
####################################################

##################### Submit Job ###################
def run_abaqus_job():
    my_job = mdb.Job(   # type: ignore
        name = job_name,
        model = my_model,
        userSubroutine = umat_file,
        numCpus = 24,
        numDomains = 48)
    my_job.submit()
    my_job.waitForCompletion()
####################################################

# ==========================================
# 辅助函数：修改 Fortran 文件
# ==========================================
def update_fortran_param(file_path, param_name, new_value):
    if not os.path.exists(file_path):
        log(">> [Error] Fortran file not found: " + file_path)
        return False

    # 1. 格式化数值 (例如: 1.5000D-02)
    val_str = "{:.8e}".format(new_value).replace("e", "D").replace("E", "D")
    
    with open(file_path, 'r') as f:
        lines = f.readlines()

    new_lines = []
    modified = False
    
    # 正则: 匹配变量名，忽略大小写
    pattern = re.compile(r'^\s*' + re.escape(param_name) + r'\s*=', re.IGNORECASE)

    for line in lines:
        if pattern.match(line):
            # 【关键修改】强制使用 6 个空格作为前缀，确保符合 Fortran 77 固定格式
            # 这样代码会从第 7 列开始，避免被识别为标号
            new_line = "      " + param_name + "=" + val_str + "\n"
            new_lines.append(new_line)
            log(">> [Fortran] Updated " + param_name + " to " + val_str)
            modified = True
        else:
            new_lines.append(line)

    if modified:
        with open(file_path, 'w') as f:
            f.writelines(new_lines)
        return True
    return False

##################################################

# ==========================================
# 1. 定义材料数据库 (DATA DATABASE)
# ==========================================
# 格式: Key = N值 : Value = (PROP, INCLUSF, TMAX)
# 基于你提供的截图数据
# 回头加上如何得到三个值，和三个值的计算方法
material_db = {
    0.0:  (0.0,      0.009,       500.0),
    1.1:  (1.45e13,  0.012507187, 400.0),
    2.2:  (2.25e13,  0.170617982, 350.0),
    3.14: (3.2e13,   1.780743778, 300.0),
    7.0:  (4.0e13,   38.49424085, 241.0),
    8.5:  (4.6e13,   84.87651226, 234.0),
    11.7: (4.8e13,   101.2153987, 230.0),
    4.5:  (1.3e13,   0.0053,      291.2)
}

######################## Main ###################### 
# ============= change material =============
for db_n, params in material_db.items():
    if db_n == dose_val:
        found_params = params
        break
if found_params:
    val_prop = found_params[0]
    val_inclusf = found_params[1]
    val_tmax = found_params[2]
    log(">> [Success] Data Found in DB!")
    log("   - PROP    = " + str(val_prop))
    log("   - INCLUSF = " + str(val_inclusf))
    log("   - TMAX    = " + str(val_tmax))
else:
    log(">> [Error] N=" + str(target_n) + " not found in database!")    # type: ignore
    log(">> Available N values: " + str(material_db.keys()))
    sys.exit(1) # 找不到直接退出，不运行后续代码
    
mdb.ModelFromInputFile(name = my_model, inputFileName = input_file) # type: ignore
Damage_Traction = [500.0, 500.0, 500.0]
Max_Distance = 0.08
Elastic = [70000.0, 70000.0, 70000.0]
pre = val_prop
for j in range(3):
    Damage_Traction[j] = val_tmax
fortran_file_path = os.path.join(umat_path, "POROPROPS.for")

log("--------------------------------")
log(f">> [Logic] Modifying Fortran source: {fortran_file_path}")

print(Damage_Traction, Max_Distance, Elastic)
if model_type == "CT":
    change_material_coh(Damage_Traction, Max_Distance, Elastic)
change_material_base(pre)
# 调用函数修改 INCLUSF
success = update_fortran_param(fortran_file_path, "INCLUSF", val_inclusf)
print("material changed!")
if not success:
    log(">> [Error] Failed to update Fortran file. Check path or content.")
    # 根据需要，这里可以选择是否终止程序
    # sys.exit(1) 
os.chdir(path)    
run_abaqus_job()

#------ change path and save result ------#
os.chdir(result)
sub_folder = model_type + str(dose_val)
if not os.path.exists(sub_folder):
    os.makedirs(sub_folder)
shutil.move(odb_file, sub_folder)

#------ change path and save result ------#
os.chdir(sub_folder)
def exec_py_file(path, globals_ns=None, locals_ns=None, encoding="utf-8"):
    if globals_ns is None:
        globals_ns = {}
    if locals_ns is None:
        locals_ns = globals_ns
    with io.open(path, "r", encoding=encoding, errors="strict") as f:
        code = f.read()
    compiled = compile(code, path, "exec")
    exec(compiled, globals_ns, locals_ns)
    return globals_ns, locals_ns
        # 调用

if model_type == "CT":
    exec_py_file(J_Energy, globals_ns={"__name__": "__main__"})
    print("successfully J_Energy!")
    exec_py_file(P_u, globals_ns={"__name__": "__main__"})
    print("successfully P_u!")
    exec_py_file(J_integral_post, globals_ns={"__name__": "__main__"})
    print("successfully J_integral_post!")
#-----------------------------------------#
if model_type == "POLY":
    exec_py_file(ES, globals_ns={"__name__": "__main__"})
    print("successfully ES!")
    exec_py_file(plot, globals_ns={"__name__": "__main__"})
    print("successfully plot!")
#################################################################


log(">> [Abaqus] Calculation Finished!")
log("--------------------------------")
