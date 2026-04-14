# -*- coding: utf-8 -*-
# 读取 output.csv，使用 U_y 作为位移、RF_y 作为载荷
# 计算并绘制位移-载荷曲线，基于 CT 试样几何函数计算 J_e、J_p、J
# 材料：Al5052（占位），几何：W=17mm, a0=0.2W, b0=0.8W, B=8mm

import csv
import math
import os
import matplotlib.pyplot as plt

# --------------------------
# 配置区
# --------------------------
csv_path = "P-u.csv"
crack_path="out.csv"
# JR 实验数据参考路径 (相对于 postprocess 目录)
_script_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in dir() else os.getcwd()
_jr_base = os.path.join(_script_dir, "..", "..", "J-integral", "Al-CT-J", "postprocess")
jr_1_path = os.path.join(_jr_base, "JR_1.csv")
jr_2_path = os.path.join(_jr_base, "JR_2.csv")
jr_3_path = os.path.join(_jr_base, "JR_3.csv")
jr_4_path = os.path.join(_jr_base, "JR_4.csv")


# 试样几何（mm）
W_mm = 17.0
a0_mm = 5.95
B_mm = 8.0
b_mm = W_mm - a0_mm  # ligament length

# 材料参数（Al5052 典型值；请替换为你的实际值）
E_MPa = 70000.0     # MPa = N/mm^2
nu = 0.33
plane_strain = True  # 平面应变（厚、约束强时）

# 位移单位缩放（若 U_y 为米，则设为 1000；若 U_y 已为 mm，则设为 1）
scale_factor_disp_to_mm = 1.0

# 弹性储能采用初始合规 C0（False 改为 True 可切换到瞬时合规）
use_instant_compliance = False

# --------------------------
# CT 试样几何函数
# --------------------------
def f_CT(alpha: float) -> float:
    """
    常用 CT 试样几何函数（工程近似）
    K = P / (B * sqrt(W)) * f_CT(alpha)
    """
    if alpha >= 1.0 or alpha <= 0.0:
        return float('nan')
    term1 = (2.0 + alpha) / ((1.0 - alpha) ** 1.5)
    poly = 0.886 + 4.64*alpha - 13.32*(alpha**2) + 14.72*(alpha**3) - 5.6*(alpha**4)
    return term1 * poly

def eta_CT(alpha: float) -> float:
    # 工程常用近似
    return 2.0 + 0.522*b_mm/W_mm

# --------------------------
# 读取 CSV
# --------------------------
Uy_raw = []
RFy = []
frames = []

if not os.path.exists(csv_path):
    raise FileNotFoundError(f"未找到文件：{csv_path}")

with open(csv_path, 'r', newline='', encoding='utf-8') as f:
    reader = csv.DictReader(f)
    for row in reader:
        try:
            uy = float(row['U_y'])
            rfy = float(row['RF_y'])
        except:
            continue
        Uy_raw.append(uy)
        RFy.append(rfy)
        try:
            frames.append(int(row.get('frame', '0')))
        except:
            frames.append(0)

n = len(Uy_raw)
if n == 0:
    raise ValueError("数据为空或列名不匹配，请确认 CSV 中包含 U_y 与 RF_y。")

# 排序（按位移非降序）
data = list(zip(Uy_raw, RFy, frames))
data.sort(key=lambda x: x[0])
Uy_raw, RFy, frames = zip(*data)

# 位移转为 mm（用于功与图）
Uy_mm = [u * scale_factor_disp_to_mm for u in Uy_raw]

# --------------------------
# 初始刚度与合规
# --------------------------
m = min(3, n)
u0 = Uy_raw[:m]
p0 = RFy[:m]
# 拟合 P = k*u
mean_u = sum(u0) / len(u0)
mean_p = sum(p0) / len(p0)
num = sum((ui - mean_u) * (pi - mean_p) for ui, pi in zip(u0, p0))
den = sum((ui - mean_u) ** 2 for ui in u0)
if den == 0:
    raise ValueError("前若干点位移无变化，无法拟合初始刚度。")
k_initial = num / den  # dP/du，单位：N/原始位移单位
# 柔度换算到 mm/N 体系
C0_mm = (scale_factor_disp_to_mm) / k_initial  # mm/N

# --------------------------
# 梯形积分：外功 U (N·mm)
# --------------------------
U_cum = [0.0]
for i in range(1, n):
    trap = 0.5 * (RFy[i-1] + RFy[i]) * (Uy_mm[i] - Uy_mm[i-1])
    U_cum.append(U_cum[-1] + trap)

# --------------------------
# 弹性储能 U_e (N·mm)
# --------------------------
Ue = []
for i in range(n):
    P_i = RFy[i]
    if use_instant_compliance:
        u_i_mm = Uy_mm[i]
        Ci = (u_i_mm / P_i) if P_i != 0 else 0.0
        Ue_i = 0.5 * P_i * P_i * Ci
    else:
        Ue_i = 0.5 * P_i * P_i * C0_mm
    Ue.append(Ue_i)

# 塑性功
Up = [U_cum[i] - Ue[i] for i in range(n)]

# --------------------------
# J 积分
# --------------------------
alpha0 = a0_mm / W_mm

# E'：MPa
E_prime = E_MPa / (1.0 - nu**2) if plane_strain else E_MPa

# J_e：K^2 / E'
J_e = []
fct = f_CT(alpha0)
for i in range(n):
    P_i = RFy[i]
    K_i = (P_i / (B_mm * math.sqrt(W_mm))) * fct  # N/mm^1.5
    J_e.append((K_i**2) / E_prime)  # N/mm

# J_p：eta * Up / (B * b)
J_p = []
eta = eta_CT(alpha0)
denom = B_mm * b_mm
for i in range(n):
    J_p.append(eta * Up[i] / denom)  # N/mm

J_total = [J_e[i] + J_p[i] for i in range(n)]

# =================================

crack_length = []
with open(crack_path, 'r', newline='', encoding='utf-8') as f:
    reader = csv.DictReader(f)
    for row in reader:
        try:
            ca = float(row['Crack_Area'])
        except:
            continue
        crack_length.append(ca/B_mm)  # 转为长度


n = len(Uy_raw)
if n == 0:
    raise ValueError("数据为空或列名不匹配，请确认 CSV 中包含 U_y 与 RF_y。")

length = min(len(crack_length), len(J_total))
R = [crack_length[i] for i in range(length)]
J = [J_total[i] for i in range(length)]
# --------------------------
# 打印关键参数
# --------------------------
'''
print("数据点数 n =", n)
print("几何：W=%.3f mm, a0=%.3f mm, b0=%.3f mm, B=%.3f mm" % (W_mm, a0_mm, b0_mm, B_mm))
print("alpha0 = a0/W = %.4f" % alpha0)
print("f_CT(alpha0) = %.6f" % fct)
print("材料：E = %.1f MPa, nu = %.3f, E' = %.1f MPa (%s)" % (E_MPa, nu, E_prime, "平面应变" if plane_strain else "平面应力"))
print("初始刚度 k_initial = %.3e (N/原始位移单位)" % k_initial)
print("初始柔度 C0_mm = %.3e (mm/N)" % C0_mm)
'''
# --------------------------
# 绘图
# --------------------------
plt.figure(figsize=(7,5))
plt.plot(Uy_mm, RFy, 'b-', lw=2)
plt.xlabel('Displacement U_y (mm)')
plt.ylabel('Load RF_y (N)')
plt.title('Displacement-Load curve (CT)')
plt.grid(True)
plt.savefig('Displacement-Load_curve.png')

plt.figure(figsize=(7,5))
plt.plot(Uy_mm, J_e, label='J_e (elastic)', lw=2)
plt.plot(Uy_mm, J_p, label='J_p (plastic)', lw=2)
plt.plot(Uy_mm, J_total, label='J (total)', lw=2)
plt.xlabel('Displacement U_y (mm)')
plt.ylabel('J (N/mm)')
plt.title('J integral (CT)')
plt.legend()
plt.grid(True)
plt.savefig('J_integral.png')

plt.figure(figsize=(7,5))
plt.plot(Uy_mm, U_cum, label='U (External Work)', lw=2)
plt.plot(Uy_mm, Ue, label='U_e (Elastic Strain Energy)', lw=2)
plt.plot(Uy_mm, Up, label='U_p (Plastic Work)', lw=2)
plt.xlabel('Displacement U_y (mm)')
plt.ylabel('Work (N·mm)')
plt.title('Work Calculation')
plt.legend()
plt.grid(True)
plt.savefig('Work_Calculation.png')


R_ref, J_ref = [[], [], [], []], [[], [], [], []]
paths = [jr_1_path, jr_2_path, jr_3_path, jr_4_path]

for i, path in enumerate(paths):
    if not os.path.exists(path):
        print("Warning: JR reference file not found, skipping: %s" % path)
        continue
    with open(path, 'r', newline='', encoding='utf-8-sig') as f:  # 处理BOM
        reader = csv.DictReader(f)
        if reader.fieldnames:
            reader.fieldnames = [c.lstrip('\ufeff').strip() for c in reader.fieldnames]
        for row in reader:
            r_str = (row.get('R') or '').strip()
            j_str = (row.get('J') or '').strip()
            # 跳过任何空值或非数字
            if not r_str or not j_str:
                continue
            try:
                R_ref[i].append(float(r_str))
                J_ref[i].append(float(j_str))
            except ValueError:
                # 遇到诸如 'NaN', '—', 'N/A' 等可选处理：continue 或替换
                continue

plt.figure(figsize=(7,5))
plt.xlabel('Crack length (mm)')
plt.ylabel('J intergral (N/mm)')
plt.title('J-R Curve')
plt.plot(R, J, 'r-', lw=2)
markers = ['o', 's', '^', 'D']  # 圆、方、上三角、菱形
colors  = ['C0', 'C1', 'C2', 'C3']  # 可选：不同边框颜色
for i in range(4):
    plt.plot(
        R_ref[i], J_ref[i],
        linestyle='None',
        marker=markers[i],
        mfc='none',          # 空心
        mec=colors[i],       # 边框颜色
        mew=1.5,             # 边框线宽
        ms=7,                # 标记大小
        label=f'JR_{i+1}'
    )
plt.grid(True)
plt.xlim(0,1.6)
plt.ylim(0,200)
plt.savefig('J-R_Curve.png')


plt.close('all')

