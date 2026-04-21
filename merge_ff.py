#!/usr/bin/env python3
"""
merge_ff.py - 智能合并 CHARMM 力场文件，支持残基重命名和 END 清理
"""

import argparse
import os
from collections import defaultdict

# ------------------------------------------------------------
# 辅助函数
# ------------------------------------------------------------
def safe_readlines(fpath):
    if not fpath or not os.path.exists(fpath):
        return []
    with open(fpath, 'r') as f:
        return f.readlines()

# ------------------------------------------------------------
# 解析 .str 流文件中的 RTF 部分，只保留指定残基，支持重命名
# ------------------------------------------------------------
def extract_rtf_from_str(fpath, allowed_residues, rename_map=None):
    """
    从 .str 文件中提取 RTF 段，仅保留 allowed_residues 中指定的残基。
    rename_map: 字典 {old_name: new_name}，用于重命名残基（仅修改 RESI 行首）
    返回 (header_lines, mass_lines, resi_blocks)
    """
    if not os.path.exists(fpath):
        return [], [], {}

    with open(fpath, 'r') as f:
        lines = f.readlines()

    header = []
    mass = []
    resi_blocks = {}
    mode = None
    in_resi = False
    cur_name = None
    cur_lines = []
    allowed = set(r.upper() for r in allowed_residues)
    rename = rename_map or {}

    i = 0
    while i < len(lines):
        line = lines[i]
        clean = line.strip().upper()

        if clean.startswith("READ RTF"):
            mode = "RTF"
            i += 1
            # 跳过空行和注释
            while i < len(lines) and (lines[i].strip() == '' or lines[i].strip().startswith('*') or lines[i].strip().startswith('!')):
                i += 1
            if i < len(lines):
                header.append(lines[i])  # 版本号行
                i += 1
            while i < len(lines) and (lines[i].strip().startswith('*') or lines[i].strip().startswith('!')):
                header.append(lines[i])
                i += 1
            continue

        elif clean.startswith("READ PARA") or clean.startswith("READ PAR"):
            mode = "PRM"
            i += 1
            continue

        elif clean.startswith("END") or clean.startswith("RETURN"):
            if mode == "RTF" and in_resi:
                final_name = rename.get(cur_name, cur_name) if cur_name in allowed else cur_name
                if cur_name in allowed:
                    # 如果重命名了，需要修改 RESI 行
                    if final_name != cur_name:
                        new_lines = []
                        for l in cur_lines:
                            if l.strip().upper().startswith("RESI"):
                                parts = l.split()
                                parts[1] = final_name
                                new_lines.append(' '.join(parts) + '\n')
                            else:
                                new_lines.append(l)
                        resi_blocks[final_name] = new_lines
                    else:
                        resi_blocks[cur_name] = cur_lines
                in_resi = False
                cur_lines = []
            mode = None
            i += 1
            continue

        if mode == "RTF":
            s = line.strip()
            if s.startswith("MASS"):
                mass.append(line)
                i += 1
                continue
            elif s.startswith("RESI"):
                if in_resi and cur_name in allowed:
                    final_name = rename.get(cur_name, cur_name)
                    if final_name != cur_name:
                        new_lines = []
                        for l in cur_lines:
                            if l.strip().upper().startswith("RESI"):
                                parts = l.split()
                                parts[1] = final_name
                                new_lines.append(' '.join(parts) + '\n')
                            else:
                                new_lines.append(l)
                        resi_blocks[final_name] = new_lines
                    else:
                        resi_blocks[cur_name] = cur_lines
                parts = s.split()
                cur_name = parts[1] if len(parts) > 1 else ""
                in_resi = True
                cur_lines = [line]
                i += 1
                continue
            else:
                if in_resi:
                    cur_lines.append(line)
                i += 1
                continue
        else:
            i += 1

    if in_resi and mode == "RTF" and cur_name in allowed:
        final_name = rename.get(cur_name, cur_name)
        if final_name != cur_name:
            new_lines = []
            for l in cur_lines:
                if l.strip().upper().startswith("RESI"):
                    parts = l.split()
                    parts[1] = final_name
                    new_lines.append(' '.join(parts) + '\n')
                else:
                    new_lines.append(l)
            resi_blocks[final_name] = new_lines
        else:
            resi_blocks[cur_name] = cur_lines

    return header, mass, resi_blocks

def extract_prm_from_str(fpath):
    """提取 .str 文件中的参数部分（全部保留）"""
    if not os.path.exists(fpath):
        return []
    with open(fpath, 'r') as f:
        lines = f.readlines()

    prm_lines = []
    mode = None
    for line in lines:
        clean = line.strip().upper()
        if clean.startswith("READ RTF"):
            mode = "RTF"
            continue
        elif clean.startswith("READ PARA") or clean.startswith("READ PAR"):
            mode = "PRM"
            continue
        elif clean.startswith("END") or clean.startswith("RETURN"):
            mode = None
            continue
        if mode == "PRM":
            prm_lines.append(line)
    return prm_lines

# ------------------------------------------------------------
# 读取普通 RTF 文件
# ------------------------------------------------------------
def read_plain_rtf(fpath):
    lines = safe_readlines(fpath)
    if not lines:
        return [], [], {}

    header = []
    mass = []
    resi = {}
    in_resi = False
    cur_name = None
    cur_lines = []
    for line in lines:
        s = line.strip()
        if s.startswith("MASS"):
            mass.append(line)
            continue
        if s.startswith("RESI"):
            if in_resi:
                resi[cur_name] = cur_lines
            parts = s.split()
            cur_name = parts[1] if len(parts) > 1 else ""
            in_resi = True
            cur_lines = [line]
            continue
        if in_resi:
            cur_lines.append(line)
        else:
            if not s.startswith("ATOM") and not s.startswith("BOND") and not s.startswith("END"):
                header.append(line)
    if in_resi:
        resi[cur_name] = cur_lines
    return header, mass, resi

def read_plain_prm(fpath):
    return safe_readlines(fpath)

# ------------------------------------------------------------
# 收集原子类型
# ------------------------------------------------------------
def collect_atom_types(resi_blocks):
    types = set()
    for lines in resi_blocks.values():
        for line in lines:
            if line.strip().startswith("ATOM"):
                parts = line.split()
                if len(parts) >= 3:
                    types.add(parts[2])
    return types

# ------------------------------------------------------------
# 构建最终 RTF（去除内部 END，只在末尾加一个）
# ------------------------------------------------------------
def build_merged_rtf(all_headers, all_mass, all_resi, required_atom_types):
    # 选择第一个非空头部
    final_header = []
    for h in all_headers:
        if h:
            final_header = h
            break
    if not final_header:
        final_header = ["* Merged Topology\n", "*\n", "31   1\n"]

    # 去重 MASS
    seen = set()
    final_mass = []
    for mlist in all_mass:
        for line in mlist:
            s = line.strip()
            if s.startswith("MASS"):
                parts = s.split()
                if len(parts) >= 3:
                    atype = parts[2]
                    if atype in required_atom_types and atype not in seen:
                        seen.add(atype)
                        final_mass.append(line)

    # 拼接残基块，并过滤掉块内的 END 行
    final_resi = []
    for rdict in all_resi:
        for lines in rdict.values():
            for line in lines:
                if not line.strip().upper().startswith("END"):
                    final_resi.append(line)

    merged = final_header + final_mass + final_resi
    merged.append("END\n")
    return merged

# ------------------------------------------------------------
# PRM 合并（避免重复节标题）
# ------------------------------------------------------------
def parse_prm_sections(prm_lines):
    sections = defaultdict(list)
    current_section = "HEADER"
    for line in prm_lines:
        s = line.strip().upper()
        if s.startswith("BONDS") or s.startswith("BOND"):
            current_section = "BONDS"
        elif s.startswith("ANGLES") or s.startswith("ANGLE") or s.startswith("THETAS"):
            current_section = "ANGLES"
        elif s.startswith("DIHEDRALS") or s.startswith("DIHE") or s.startswith("PHIS"):
            current_section = "DIHEDRALS"
        elif s.startswith("IMPROPERS") or s.startswith("IMPR"):
            current_section = "IMPROPERS"
        elif s.startswith("NONBONDED") or s.startswith("NBOND"):
            current_section = "NONBONDED"
        elif s.startswith("NBFIX"):
            current_section = "NBFIX"
        elif s.startswith("END"):
            current_section = "END"
        sections[current_section].append(line)
    return sections

def merge_prm(all_prm_sources):
    merged_sections = defaultdict(list)
    section_order = ["HEADER", "ATOMS", "BONDS", "ANGLES", "DIHEDRALS", "IMPROPERS", "NONBONDED", "NBFIX", "END"]
    first_source = True
    for prm_lines in all_prm_sources:
        if not prm_lines:
            continue
        sections = parse_prm_sections(prm_lines)
        for sec in section_order:
            if sec not in sections:
                continue
            sec_lines = sections[sec]
            if first_source:
                merged_sections[sec].extend(sec_lines)
            else:
                data_lines = sec_lines
                if data_lines and data_lines[0].strip().upper().startswith(sec):
                    data_lines = data_lines[1:]
                merged_sections[sec].extend(data_lines)
        first_source = False

    final_lines = []
    for sec in section_order:
        if merged_sections[sec]:
            final_lines.extend(merged_sections[sec])
    return final_lines

# ------------------------------------------------------------
# 主函数
# ------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--match_pdbs", nargs='*', default=[])
    parser.add_argument("--str_files", nargs='*', default=[])
    parser.add_argument("--str_residues", nargs='*', default=[], help="Residue names to keep from stream files")
    parser.add_argument("--rename", nargs='*', default=[], help="Rename residues: OLD=NEW (e.g., TIP3=TIP)")
    parser.add_argument("--custom_rtf", nargs='*', default=[])
    parser.add_argument("--custom_prm", nargs='*', default=[])
    parser.add_argument("--out_rtf", default="merged.rtf")
    parser.add_argument("--out_prm", default="merged.prm")
    args = parser.parse_args()

    # 解析重命名映射
    rename_map = {}
    for r in args.rename:
        if '=' in r:
            old, new = r.split('=', 1)
            rename_map[old.strip().upper()] = new.strip()

    keep_res = set(r.upper() for r in args.str_residues)

    all_headers = []
    all_mass = []
    all_resi = []
    all_prm_sources = []

    # 轨道 A: MATCH
    for pdb in args.match_pdbs:
        base = pdb.replace(".pdb", "")
        rtf_f = f"{base}.rtf"
        prm_f = f"{base}.prm"
        if os.path.exists(rtf_f):
            h, m, r = read_plain_rtf(rtf_f)
            all_headers.append(h)
            all_mass.append(m)
            all_resi.append(r)
        if os.path.exists(prm_f):
            all_prm_sources.append(read_plain_prm(prm_f))

    # 轨道 B: .str 流文件（按指定残基过滤，支持重命名）
    for sfile in args.str_files:
        h, m, r = extract_rtf_from_str(sfile, keep_res, rename_map)
        if h:
            all_headers.append(h)
        if m:
            all_mass.append(m)
        if r:
            all_resi.append(r)
        prm = extract_prm_from_str(sfile)
        if prm:
            all_prm_sources.append(prm)

    # 轨道 C: 自定义
    for rtf in args.custom_rtf:
        if os.path.exists(rtf):
            h, m, r = read_plain_rtf(rtf)
            all_headers.append(h)
            all_mass.append(m)
            all_resi.append(r)
    for prm in args.custom_prm:
        if os.path.exists(prm):
            all_prm_sources.append(read_plain_prm(prm))

    # 收集所需原子类型
    required_atom_types = set()
    for rdict in all_resi:
        required_atom_types.update(collect_atom_types(rdict))

    # 合并 RTF
    merged_rtf = build_merged_rtf(all_headers, all_mass, all_resi, required_atom_types)
    with open(args.out_rtf, 'w') as f:
        f.writelines(merged_rtf)

    # 合并 PRM
    merged_prm = merge_prm(all_prm_sources)
    with open(args.out_prm, 'w') as f:
        f.writelines(merged_prm)

    print(f"Merged topology -> {args.out_rtf}")
    print(f"Merged parameters -> {args.out_prm}")

if __name__ == "__main__":
    main()
