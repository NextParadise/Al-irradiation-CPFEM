## auto_fix.py
## 2025-09-18 Liu Botao
import os
import glob
from abaqus import * # type: ignore
from abaqusConstants import * # type: ignore
from odbAccess import * # type: ignore
import numpy as np
import csv
from scipy.interpolate import interp1d

##################### Extract ODB Results ##########################
def extract_odb_results_to_csv(odb_path, output_csv, step_name='Step-1', frame_interval=1):
    # 1. 检查文件是否存在
    if not os.path.exists(odb_path):
        print("Error: ODB file not found: {}".format(odb_path))
        return

    try:
        # 尝试以只读模式打开，减少文件被锁导致的错误
        odb = openOdb(path=odb_path, readOnly=True) 
    except Exception as e:
        print("Error opening ODB file. The simulation might be crashing too early.")
        print("Details: {}".format(e))
        return

    # 2. 自动修正 Step 名称 (防御性逻辑)
    # 如果指定的 Step-1 不存在，就自动使用 ODB 里最后一个 Step
    if step_name not in odb.steps.keys():
        if len(odb.steps) > 0:
            actual_step_name = odb.steps.keys()[-1]
            print("Warning: '{}' not found. Switching to available step: '{}'".format(step_name, actual_step_name))
            step_name = actual_step_name
        else:
            print("Error: No steps found in the ODB file.")
            odb.close()
            return

    step = odb.steps[step_name]
    print("Processing Step: {}, Total Frames: {}".format(step_name, len(step.frames)))

    # 3. 检查是否有帧数据
    if len(step.frames) == 0:
        print("Error: The step exists but contains NO frames (Simulation crashed at Time=0).")
        odb.close()
        return

    result = None

    # 4. 遍历帧 (增加 try-except 防止某一帧数据损坏导致脚本全崩)
    for iframe, frame in enumerate(step.frames):
        if iframe % frame_interval != 0:
            continue
        
        try:
            time = frame.frameValue
            
            # 检查变量是否存在，防止 KeyError
            available_outputs = frame.fieldOutputs.keys()
            if 'EVOL' not in available_outputs or 'S' not in available_outputs or 'LE' not in available_outputs:
                print("Skipping Frame {}: Missing required field outputs (EVOL, S, or LE).".format(iframe))
                continue

            # Extract EVOL
            EVOL = frame.fieldOutputs['EVOL']
            EVOL_Values = EVOL.values
            # 增加空值检查
            if len(EVOL_Values) == 0:
                continue

            evols = np.zeros(len(EVOL_Values))
            for v in EVOL_Values:
                elemLabel = v.elementLabel
                # 某些单元可能没有数据，做个保护
                if v.data is not None:
                    evols[elemLabel-1] = v.data
            
            total_evol = np.sum(evols)
            if total_evol == 0:
                print("Warning: Frame {} has zero total volume.".format(iframe))
                continue

            # Extract stress
            stress_Data = frame.fieldOutputs['S']
            stress_Values = stress_Data.values
            # 初始化数组大小需谨慎，假设单元编号连续
            stress_tensors = np.zeros((len(stress_Values), 6))
            Sum_stress = np.zeros(6)
            
            for v in stress_Values:
                elemLabel = v.elementLabel
                if v.data is not None:
                    stress_Tensor = np.array(v.data)
                    # 确保索引不越界 (如果单元编号不是从1连续的，这里会有隐患，但暂按原逻辑)
                    if elemLabel-1 < len(evols):
                        Sum_stress += stress_Tensor * evols[elemLabel-1]

            avg_stress = Sum_stress / total_evol

            # Extract strain
            strain_Data = frame.fieldOutputs['LE']
            strain_Values = strain_Data.values
            Sum_strain = np.zeros(6)
            
            for v in strain_Values:
                elemLabel = v.elementLabel
                if v.data is not None:
                    strain_Tensor = np.array(v.data)
                    if elemLabel-1 < len(evols):
                        Sum_strain += strain_Tensor * evols[elemLabel-1]

            avg_strain = Sum_strain / total_evol

            # Convert to normal tensor (3x3)
            stress = np.zeros((3, 3))
            strain = np.zeros((3, 3))
            
            # Voigt notation mapping for Abaqus: S11, S22, S33, S12, S13, S23
            # Indices in data: 0->11, 1->22, 2->33, 3->12, 4->13, 5->23
            
            # Diagonal
            stress[0, 0] = avg_stress[0]
            stress[1, 1] = avg_stress[1]
            stress[2, 2] = avg_stress[2]
            strain[0, 0] = avg_strain[0]
            strain[1, 1] = avg_strain[1]
            strain[2, 2] = avg_strain[2]

            # Off-diagonal (Abaqus shear strain is engineering shear gamma, tensor shear is gamma/2)
            # 注意：Abaqus LE 输出的是 Tensor Strain 还是 Engineering Strain 取决于设置
            # 通常 LE 是 True Strain (Tensor component)，不需要除以2，但如果是 Engineering Strain (Gamma) 则需要。
            # 你的原代码里 strain[i, j] = avg_strain[...] / 2，这假设了它是工程剪切应变。
            # 如果是 LE (Log Strain)，通常直接就是 Tensor 分量，不需要除以2。
            # 为了保持和你原代码一致，我保留了 /2，但请确认这一点。
            
            # 12 (Index 3)
            stress[0, 1] = stress[1, 0] = avg_stress[3]
            strain[0, 1] = strain[1, 0] = avg_strain[3] / 2.0 

            # 13 (Index 4)
            stress[0, 2] = stress[2, 0] = avg_stress[4]
            strain[0, 2] = strain[2, 0] = avg_strain[4] / 2.0

            # 23 (Index 5)
            stress[1, 2] = stress[2, 1] = avg_stress[5]
            strain[1, 2] = strain[2, 1] = avg_strain[5] / 2.0

            # Save data
            row = np.hstack((np.array([[time]]), np.array([[total_evol]]), stress.reshape(1, 9), strain.reshape(1, 9)))
            if result is None:
                result = row
            else:
                result = np.vstack((result, row))
                
        except Exception as frame_err:
            print("Warning: Error processing Frame {}. Skipping. Details: {}".format(iframe, frame_err))
            continue

    odb.close()

    # 5. 写入 CSV
    header = 'Time,Total_EVOL,S11,S12,S13,S21,S22,S23,S31,S32,S33,E11,E12,E13,E21,E22,E23,E31,E32,E33'
    
    if result is not None:
        with open(output_csv, 'w') as f:
            f.write(header + '\n')
        with open(output_csv, 'ab') as f:
            np.savetxt(f, result, delimiter=',')
        print('Success: Results saved to:', output_csv)
    else:
        print("Warning: No valid frames were extracted. CSV not created.")



def run_abaqus_and_get_mse():
    # 3. Extract ODB results to CSV
    odb_file = "Job-1.odb"
    output_csv = "result.csv"
    extract_odb_results_to_csv(odb_file, output_csv)


########################### Main Script ###########################

# Run once with initial parameters and report result
print("Running a single Abaqus job with initial parameters...")
run_abaqus_and_get_mse()
