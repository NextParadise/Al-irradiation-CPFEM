# -*- coding: utf-8 -*-
try:
    from odbAccess import openOdb
except Exception:
    # Provide a clear error when not running inside Abaqus Python
    def openOdb(path):
        raise ImportError("odbAccess.openOdb not available: run this script inside the Abaqus/CAE Python environment")

import sys
import os
import csv
import csv as _csv

# J_integral_expr.py
# 提取 Abaqus odb 中 Set "RP-1" 的集中力和位移并导出为 CSV
# 用法示例（在 Abaqus Python 环境中运行）:
#   python J_integral_expr.py path/to/your.odb RP-1 output.csv


def find_nodeset(rootAssembly, set_name):
    # 尝试多种访问方式以兼容不同类型的 Repository/dict-like 对象
    ns = None
    # 1) 尝试使用 .get (如果支持)
    try:
        ns = rootAssembly.nodeSets.get(set_name)
    except Exception:
        ns = None
    if ns:
        return ns
    # 2) 尝试使用索引访问
    try:
        ns = rootAssembly.nodeSets[set_name]
    except Exception:
        ns = None
    if ns:
        return ns
    # 3) 在各个 instance 中查找（避免未使用变量警告，直接迭代 values）
    try:
        instances = getattr(rootAssembly, 'instances', {})
        for inst in instances.values():
            nsets = getattr(inst, 'nodeSets', None)
            if not nsets:
                continue
            try:
                ns = nsets.get(set_name)
            except Exception:
                try:
                    ns = nsets[set_name]
                except Exception:
                    ns = None
            if ns:
                return ns
    except Exception:
        pass
    # 4) 再查找 rootAssembly.sets（有些 odb 使用 sets 字典）
    sets_dict = getattr(rootAssembly, 'sets', {})
    if sets_dict:
        try:
            s = sets_dict.get(set_name)
        except Exception:
            try:
                s = sets_dict[set_name]
            except Exception:
                s = None
        if s:
            # sets 中可能是 NodeSet/Surface/Region，尝试取 nodes
            return s
    return None

def get_field_values_for_nodeset(frame, field_name, nodeset):
    # 尝试获取字段输出并按节点集筛选，返回 dict: nodeLabel -> (comp1,comp2,comp3) 或 None
    try:
        fo = frame.fieldOutputs[field_name]
    except Exception:
        return {}
    try:
        subset = fo.getSubset(region=nodeset)
    except Exception:
        # 某些字段不支持 getSubset -> 直接使用全部并筛选
        subset = fo
    values = {}
    for val in subset.values:
        # Node-related values通常有 .nodeLabel 或 .elementLabel/.instance
        label = getattr(val, 'nodeLabel', None)
        if label is None:
            # 有时 .instance is present and .position indicates RP; use .elementLabel fallback
            label = getattr(val, 'label', None)
        comp = None
        if hasattr(val, 'data'):
            comp = val.data
        elif hasattr(val, 'value'):
            comp = val.value
        elif hasattr(val, 'components'):
            # components可能是字典
            c = val.components
            comp = (c.get('1',0.0), c.get('2',0.0), c.get('3',0.0))
        if label is not None and comp is not None:
            # 标准化为三元组
            if isinstance(comp, (int, float)):
                comp = (float(comp), 0.0, 0.0)
            else:
                comp = tuple(float(x) for x in comp) if hasattr(comp, '__iter__') else (float(comp),0.0,0.0)
            values[label] = comp
    return values

def extract(odb_path, set_name='RP-1', out_csv=None):
    try:
        if not out_csv:
            base = os.path.splitext(os.path.basename(odb_path))[0]
            out_csv = base + '_' + set_name + '_forces_disps.csv'
        odb = openOdb(path=odb_path)
        root = odb.rootAssembly
        nodeset = find_nodeset(root, set_name)
        if nodeset is None:
            print("找不到节点集: {}".format(set_name))
            odb.close()
            return
        # 收集所有 node labels in set（NodeSet 对象有 .nodes）
        node_labels = []
        try:
            for n in nodeset.nodes:
                node_labels.append(n.label)
        except Exception:
            # 有时 NodeSet 不是直接有 .nodes，尝试从 members 中读取 labels
            try:
                for n in getattr(nodeset, 'nodes', []):
                    node_labels.append(n.label)
            except Exception:
                pass
        node_labels = sorted(list(set(node_labels)))
        if not node_labels:
            # 可能 sets dict 中直接包含 region 标签（如 RP reference point），使用 labels dict
            try:
                # 有时 nodeset.nodes is empty but values will contain nodeLabel when extracting fields
                pass
            except Exception:
                pass

        # 准备 CSV header
        header = ['step', 'frame', 'frameValue', 'nodeLabel',
                'RF_x','RF_y','RF_z',
                'CF_x','CF_y','CF_z',
                'U_x','U_y','U_z']
        rows = []
        # 遍历 step/frame
        for stepName, step in odb.steps.items():
            for frameIndex, frame in enumerate(step.frames):
                time = getattr(frame, 'frameValue', frameIndex)
                # 尝试获取 'RF' (reaction), 'CF' (concentrated force) 和 'U' (displacement)
                rf_vals = get_field_values_for_nodeset(frame, 'RF', nodeset)
                cf_vals = get_field_values_for_nodeset(frame, 'CF', nodeset)
                u_vals = get_field_values_for_nodeset(frame, 'U', nodeset)
                # 如果 node_labels 列表为空，合并 keys
                labels = node_labels if node_labels else sorted(set(list(rf_vals.keys()) + list(cf_vals.keys()) + list(u_vals.keys())))
                for lbl in labels:
                    rf = rf_vals.get(lbl, (None, None, None))
                    cf = cf_vals.get(lbl, (None, None, None))
                    u = u_vals.get(lbl, (None, None, None))
                    # 将 None 转为空字符串，以便 CSV 写入
                    row = [stepName, frameIndex, time, lbl]
                    for comp in (rf + cf + u):
                        row.append('' if comp is None else float(comp))
                    rows.append(row)
        # 写入 CSV
        with open(out_csv, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(header)
            writer.writerows(rows)
        print("finish: {}".format(out_csv))
    finally:
        odb.close()


#############################################################################################

odb_path = "Job-2.odb"
set_name = 'RP-1'
out_csv = "P-u.csv"

extract(odb_path, set_name, out_csv)


    

    