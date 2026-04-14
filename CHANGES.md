# 变更日志 — 铝合金辐照 Abaqus 仿真项目

> 基于 `git diff HEAD~1` 整理，记录本次重构的主要修改内容。

---

## 1. `calc_abaqus.py` — 重大重构

### 删除内容

- 移除无用导入：`time`、`glob`、`re`、`numpy`、`csv`
- 删除 `update_fortran_param()` 函数（该函数原用于运行时修改 Fortran 源文件）

### 新增：集中式参数数据库

引入三个集中管理的参数结构：

- **`dose_db`**：剂量 → `{DEFPREDIST, INCLUSF, TMAX}` 的映射字典，新增 `dose=4.5` 条目
- **`model_defaults`**：按模型类型（CT / POLY）分别存储的参数：`POROSITY`、`HPRE`、`PMUL`、`PDYN`、`EVALEPN`、`SEVLEPN`
- **`shared`**：CT 与 POLY 共用的常量：`SIGMA0`、`HRHO`、`SPRE`、`POROS0`、`PORO_A`、`PORO_B`

### 新增函数 `set_all_umat_params()`

- 替代原有的 `change_material_base()` 和 `update_fortran_param()`
- 直接将所有 UMAT 参数写入 PROPS 数组（Fortran 1-based 索引 161–179）
- 参数映射关系已在函数 docstring 中完整记录

### 其他修改

- 剂量比较改用浮点容差（`abs(db_n - dose_val) < 1e-6`），替代原来的 `==` 直接比较
- 新增晶粒取向文件复制逻辑：`grain_euler_CT.dat` 或 `grain_euler_POLY.dat` → `grain_euler.dat`
- CPU 配置调整：`numCpus` 12 → 24，`numDomains` 24 → 48
- 后处理前增加 ODB 文件存在性检查
- 路径拼接统一使用 `os.path.join`

---

## 2. `model/Job-1.inp` 和 `model/Job-2.inp`

- `*User Material, constants=168` → `constants=179`（新增 11 个 PROPS 参数）
- PROPS 最后一行重置为零（实际值将由 `set_all_umat_params()` 在运行时注入）
- **Job-2.inp**：Step-1 初始增量步 `0.05` → `0.01`（改善收敛性）

---

## 3. `postprocess/J_integral_post.py`

- 硬编码的 Windows 绝对路径 → 使用 `os.path.join` 的可移植相对路径
- `b_mm` 变量移至文件顶部（在首次使用之前定义）
- 为缺失的 JR 参考文件添加 `if not os.path.exists(path)` 保护判断

---

## 4. `Calc_Al_v1.0.py`（图形界面）

- 标签文字：`"热中子辐照强度"` → `"热中子辐照剂量"`
- `messagebox.showerror()` 调用改为 `self.root.after(0, lambda: ...)` 包装，确保线程安全

---

## 5. UMAT 目录结构调整

- 原 `umat/` 目录拆分为两个独立目录：
  - `umat-CT/`：包含带内聚区（cohesive zone）的 CT 模型专用文件
    - `umat-CT/AL_IRRA_PORO.for`：CT 版本实现
  - `umat-POLY/`：包含多晶孔隙率与位错演化模型专用文件
