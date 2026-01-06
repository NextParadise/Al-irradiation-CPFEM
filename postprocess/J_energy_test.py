# -*- coding: utf-8 -*-
# 极简版：无命令行参数，手动配置
from odbAccess import openOdb #type: ignore
import csv
import numpy as np
import matplotlib.pyplot as plt

# ========= 手动配置区 =============
ODB_PATH = "job-2.odb"          # 你的 ODB 路径
OUT_CSV = "out.csv"             # 输出 CSV 路径
step_name = "Step-1"            # 指定步名；留空则取第一个 step
elem_set_name = "COHESIVESEAM-1-ELEMENTS"  # 指定元素集合名
CT_width = 8.0                  # CT宽度，单位同 ODB 模型单位
CT_W = 17.00                    # CT样W，单位同 ODB 模型单位
CT_b = 11.05                    # CT样b，单位同 ODB 模型单位
# =================================

# —— 新增：样条平滑参数与数值稳定参数 ——
SPLINE_K = 3                    # 样条阶数（3=三次）
SPLINE_S_FACTOR = 1e-4          # 平滑系数比例，实际 s = max(N * factor, s_min)
SPLINE_S_MIN = 1e-6             # 平滑系数下限
DA_EPS = 1e-12                  # 防止分母接近0的阈值（用于原始差分）
# =================================

try:
    #========== 打开 ODB 并获取 Step =======
    odb = openOdb(ODB_PATH)
    if step_name == "":
        step = odb.steps[odb.steps.keys()[0]]
    else:
        step = odb.steps[step_name]
    # =====================================

    # ============ 查找元素集合 ============
    asm = odb.rootAssembly
    elem_set = None
    inst = None

    # 查找集合（装配层优先）
    if elem_set_name in asm.elementSets:
        elem_set = asm.elementSets[elem_set_name]
        if elem_set.elements:
            inst = elem_set.elements[0].instance
        else:
            for ins in asm.instances.values():
                if elem_set_name in ins.elementSets:
                    inst = ins
                    elem_set = ins.elementSets[elem_set_name]
                    break
        if inst is None:
            # 回退第一个实例
            inst = list(asm.instances.values())[0]
    else:
        for ins in asm.instances.values():
            if elem_set_name in ins.elementSets:
                inst = ins
                elem_set = ins.elementSets[elem_set_name]
                break
        if elem_set is None:
            raise RuntimeError("Element set not found: %s" % elem_set_name)
        print(elem_set.name)

    # ================================================

    # ===== 提取历史数据（ALLSE，ALLWK）================
    # 读取 ALLWK & ALLSE 历史
    allwk_hist = None
    allse_hist = None
    for key, hr in step.historyRegions.items():
        if 'ALLWK' in hr.historyOutputs and 'ALLSE' in hr.historyOutputs:
            allwk_hist = hr.historyOutputs['ALLWK'].data
            allse_hist = hr.historyOutputs['ALLSE'].data
            break
    if allwk_hist is None or allse_hist is None:
        raise RuntimeError("Could not locate ALLWK/ALLSE history outputs in ODB.")
    # 读取的数据格式为 [(time1, value1), (time2, value2), ...]

    # 处理历史数据
    length = len(allwk_hist)
    time_data = [allwk_hist[i][0] for i in range(length)]
    work_data = [allwk_hist[i][1] for i in range(length)]
    energy_data = [allse_hist[i][1] for i in range(length)]
    crack_energy = [work_data[i] - energy_data[i] for i in range(length)]
    print("crack energy:")
    print("time:")
    # 由于 time_data 可能不均匀分布，故之后计算导数的时候需要做平滑处理

    #dCdt = [(crack_energy[i]-crack_energy[i-1])/(time_data[i]-time_data[i-1]) if time_data[i]!=0 else 0.0 for i in range(length)]

    # ===== 提取场数据（SEDG） =========================
    crack_areas = np.zeros(length)
    index = 0
    length2 = len(step.frames)
    print(length2)
    for i in range(length):
        frame = step.frames[i]
        print(" Frame: ", frame.frameId)
        time = frame.frameValue
        sum_sdeg = 0.0
        sum_count = 0.0
        for element in elem_set.elements:
            sdeg_field = frame.fieldOutputs['SDEG']
            sdeg_subfield = sdeg_field.getSubset(region=element)
            for value in sdeg_subfield.values:
                sum_sdeg += value.data
                sum_count += 1.0
        avg_sdeg = sum_sdeg / sum_count if sum_count > 0 else 0.0
        crack_area = CT_width * CT_b * avg_sdeg # 计算裂纹面积
        crack_areas[int(index)] = crack_area
        index += 1
        
    crack_length = crack_areas / CT_W  # 裂纹长度 a/W
    # ================================================
    Dca = [crack_areas[i] - crack_areas[i-1] if i > 0 else 0.0 for i in range(length)]
    Dce = [crack_energy[i] - crack_energy[i-1] if i > 0 else 0.0 for i in range(length)]
    J_raw = [Dce[i]/Dca[i] if (i > 0 and abs(Dca[i]) > DA_EPS) else 0.0 for i in range(length)]


    # ===== 整合断裂能和裂纹长度数据 ===================
    # ===== 方案二：在 C(A) 上做样条拟合并求导，得到平滑 J =====
    # 1) 准备数组
    A = np.array(crack_areas, dtype=float)
    C = np.array(crack_energy, dtype=float)

    # 2) 单调化与去重
    order = np.argsort(A)
    A_sorted = A[order]
    C_sorted = C[order]

    # 去掉重复 A（避免导数发散）
    mask_unique = np.concatenate(([True], np.diff(A_sorted) > 1e-12))
    A_u = A_sorted[mask_unique]
    C_u = C_sorted[mask_unique]

    # 如果仍有轻微回跳，可以做“非降单调化”（可选：这里先不强制，以避免过度修改数据）

    # 3) 构建样条
    J_smooth = np.zeros_like(A)
    try:
        from scipy.interpolate import UnivariateSpline, interp1d
        if len(A_u) >= max(5, SPLINE_K+2):
            s_val = max(len(A_u) * SPLINE_S_FACTOR, SPLINE_S_MIN)
            spline = UnivariateSpline(A_u, C_u, s=s_val, k=SPLINE_K)
            dCdA_on_Au = spline.derivative()(A_u)

            # 将 J(A) 映射回原 A（按原时间顺序）
            map_J = interp1d(A_u, dCdA_on_Au, kind='linear', fill_value="extrapolate", bounds_error=False)
            J_smooth = map_J(A)
        else:
            # 数据过少时，回退：滑动窗口线性回归
            k = min(11, len(A)//2*2+1 if len(A)//2*2+1 >= 5 else 5)
            half = k // 2
            for i in range(len(C)):
                i0 = max(0, i - half)
                i1 = min(len(C), i + half + 1)
                Aw = A[i0:i1]; Cw = C[i0:i1]
                if len(Aw) < 3 or np.allclose(Aw.max(), Aw.min()):
                    J_smooth[i] = 0.0
                    continue
                Awc = Aw - Aw.mean()
                Cwc = Cw - Cw.mean()
                denom = np.dot(Awc, Awc)
                J_smooth[i] = np.dot(Awc, Cwc) / denom if denom > 1e-12 else 0.0
    except ImportError:
        # 若缺少 SciPy，则退回到滑动窗口回归
        k = min(15, len(A)//2*2+1 if len(A)//2*2+1 >= 7 else 7)
        half = k // 2
        for i in range(len(C)):
            i0 = max(0, i - half)
            i1 = min(len(C), i + half + 1)
            Aw = A[i0:i1]; Cw = C[i0:i1]
            if len(Aw) < 3 or np.allclose(Aw.max(), Aw.min()):
                J_smooth[i] = 0.0
                continue
            Awc = Aw - Aw.mean()
            Cwc = Cw - Cw.mean()
            denom = np.dot(Awc, Awc)
            J_smooth[i] = np.dot(Awc, Cwc) / denom if denom > 1e-12 else 0.0

    # ===== 计算 Δa 并输出 CSV（含平滑 J）================
    # 这里用 Δa = A / CT_width（因为 A ≈ CT_width * Δa）
    delta_a = A / CT_width


    # ================================================

    with open(OUT_CSV, mode='w', newline='') as csv_file:
        csv_writer = csv.writer(csv_file)
        csv_writer.writerow(['Time', 'Work', 'Energy', 'Crack_Energy', 'Crack_Area', 'J'])
        for i in range(length):
            csv_writer.writerow([time_data[i], work_data[i], energy_data[i], crack_energy[i], crack_areas[i], J_raw[i]])

    # ===== 绘图：J-Δa 曲线（原始 vs 平滑）================
    plt.figure(figsize=(6,4))
    plt.plot(delta_a, J_raw, label='J_raw (diff)', alpha=0.4)
    plt.plot(delta_a, J_smooth, label='J_smooth (spline dC/dA)', linewidth=2)
    plt.xlabel('Δa')
    plt.ylabel('J')
    plt.title('JR Curve (C(A) spline method)')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("energy_method_JR.png")
    # plt.show()
    plt.close('all')
finally:
    odb.close()