import tkinter as tk
from tkinter import ttk
from tkinter import messagebox
from tkinter import scrolledtext
import subprocess
import os
import threading # 引入多线程，防止界面卡死

class AbaqusLauncherApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Abaqus 自动计算启动器 (单脚本版)")
        self.root.geometry("600x480")
        
        # ==============================
        # 配置：统一使用一个 Abaqus 脚本
        # ==============================
        self.script_name = "calc_abaqus.py"     # 唯一的副程序
        self.param_file = "abaqus_params.txt"   # 参数文件
        
        self.setup_ui()

    def setup_ui(self):
        # --- 顶部参数区 ---
        self.frame_top = ttk.LabelFrame(self.root, text="参数设置", padding=(20, 10))
        self.frame_top.pack(fill="x", padx=15, pady=15)

        # 1. 选择类型
        ttk.Label(self.frame_top, text="选择试样类型:").grid(row=0, column=0, sticky="w", pady=5)
        self.type_var = tk.StringVar()
        self.combo_type = ttk.Combobox(self.frame_top, textvariable=self.type_var, state="readonly")
        self.combo_type['values'] = ("CT试样", "多晶块体")
        self.combo_type.current(1)
        self.combo_type.grid(row=0, column=1, sticky="ew", padx=10, pady=5)

        # 2. 输入辐照强度
        ttk.Label(self.frame_top, text="热中子辐照剂量(x10^26 n/m^2):").grid(row=1, column=0, sticky="w", pady=5)
        self.dose_var = tk.StringVar()
        self.entry_dose = ttk.Entry(self.frame_top, textvariable=self.dose_var)
        self.entry_dose.grid(row=1, column=1, sticky="ew", padx=10, pady=5)
        
        self.frame_top.columnconfigure(1, weight=1)

        # 3. 运行按钮
        self.btn_calc = ttk.Button(self.root, text="写入参数并运行 Abaqus", command=self.run_abaqus_thread)
        self.btn_calc.pack(pady=5, ipadx=20, ipady=5)

        # 4. 日志区
        ttk.Label(self.root, text="运行日志:").pack(anchor="w", padx=15, pady=(10, 0))
        self.log_area = scrolledtext.ScrolledText(self.root, height=12, state='disabled', font=("Consolas", 9))
        self.log_area.pack(fill="both", expand=True, padx=15, pady=5)

    def log(self, message):
        """将日志写入文本框，并滚动到底部"""
        self.log_area.config(state='normal')
        self.log_area.insert(tk.END, message + "\n")
        self.log_area.see(tk.END)
        self.log_area.config(state='disabled')

    def run_abaqus_thread(self):
        """使用线程启动，避免界面卡死"""
        t = threading.Thread(target=self.run_abaqus)
        t.start()

    def run_abaqus(self):
        # --- 步骤1：获取输入 ---
        ui_type = self.type_var.get() # 获取界面上的中文选项
        dose_str = self.dose_var.get().strip()

        if not dose_str:
            self.root.after(0, lambda: messagebox.showerror("错误", "请输入辐照强度数值！"))
            return

        # --- 步骤2：转换参数格式 ---
        # 将中文选项转换为英文代号，方便 Abaqus 脚本处理
        if ui_type == "CT试样":
            type_code = "CT"
        else:
            type_code = "POLY"

        # 组合写入内容，格式：数值, 类型
        # 例如：1.5, CT
        content_to_write = f"{dose_str}, {type_code}"

        self.log("-" * 40)
        self.log(f">> 准备计算: 类型={type_code}, 强度={dose_str}")

        # --- 步骤3：写入 txt 文件 ---
        try:
            with open(self.param_file, "w", encoding="utf-8") as f:
                f.write(content_to_write)
            self.log(f">> 参数文件写入成功: {content_to_write}")
        except Exception as e:
            self.log(f">> [Error] 写入文件失败: {e}")
            return

        # --- 步骤4：调用统一的 Abaqus 脚本 ---
        # 命令：abaqus cae noGUI=calc_abaqus.py
        cmd = f"abaqus cae noGUI={self.script_name}"
        
        self.log(f">> 正在启动 Abaqus 进程...")
        self.log(f">> 执行命令: {cmd}")

        try:
            # 启动子进程
            process = subprocess.Popen(
                cmd,
                shell=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                encoding='gbk', # Windows 控制台默认编码通常是 gbk
                errors='replace'
            )

            # 实时读取输出
            while True:
                line = process.stdout.readline()
                if not line and process.poll() is not None:
                    break
                if line:
                    self.log(line.strip())
            
            return_code = process.poll()
            if return_code == 0:
                self.log(">> Abaqus 计算流程结束 (Success).")
            else:
                self.log(f">> Abaqus 异常退出 (Code: {return_code}).")

        except Exception as e:
            self.log(f">> [Error] 调用 Abaqus 失败: {e}")

if __name__ == "__main__":
    root = tk.Tk()
    app = AbaqusLauncherApp(root)
    root.mainloop()
