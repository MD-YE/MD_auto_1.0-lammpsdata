#!/usr/bin/env python3
"""
assign_chainid.py - 生成符合 psfgen 要求的独立 chain PDB，残基编号递增，支持重命名
"""

import argparse

def read_pdb_atoms(pdb_file):
    atoms = []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith('ATOM') or line.startswith('HETATM'):
                atoms.append(line.rstrip())
    return atoms

def write_chain_pdb(molecules, output_file, rename_map=None):
    rename = rename_map or {}
    with open(output_file, 'w') as f:
        for mol_idx, atom_lines in enumerate(molecules):
            chain_id = chr(65 + (mol_idx % 26))
            res_num = mol_idx + 1           # 每个分子残基编号递增
            atom_serial = 1
            for line in atom_lines:
                orig_resname = line[17:20].strip()
                new_resname = rename.get(orig_resname.upper(), orig_resname)
                resname = new_resname.ljust(3)[:3]

                new_line = (
                    line[:6] +
                    f"{atom_serial:5d}" +
                    line[11:17] +
                    resname +
                    line[20] +
                    chain_id +
                    f"{res_num:4d}" +
                    line[26:]
                )
                f.write(new_line + '\n')
                atom_serial += 1
        f.write('END\n')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('system_pdb')
    parser.add_argument('--template', action='append', nargs=2, metavar=('PDB','COUNT'))
    parser.add_argument('--segname', action='append')
    parser.add_argument('--out', action='append')
    parser.add_argument('--rename', action='append', help='Residue rename: OLD=NEW')
    args = parser.parse_args()

    rename_map = {}
    if args.rename:
        for r in args.rename:
            if '=' in r:
                old, new = r.split('=', 1)
                rename_map[old.strip().upper()] = new.strip()

    templates = [t for t, c in args.template]
    counts = [int(c) for t, c in args.template]
    template_atoms = [read_pdb_atoms(t) for t in templates]
    atoms_per_mol = [len(ta) for ta in template_atoms]

    system_atoms = read_pdb_atoms(args.system_pdb)
    expected = sum(c * a for c, a in zip(counts, atoms_per_mol))
    if len(system_atoms) != expected:
        raise ValueError(f"原子数不匹配: system.pdb 有 {len(system_atoms)}, 预期 {expected}")

    offset = 0
    for t_idx, (count, mol_len, segname, out_file) in enumerate(zip(counts, atoms_per_mol, args.segname, args.out)):
        molecules = []
        for _ in range(count):
            molecules.append(system_atoms[offset:offset+mol_len])
            offset += mol_len
        write_chain_pdb(molecules, out_file, rename_map)
        print(f"生成 {out_file}，包含 {count} 个分子，残基编号 1-{count}")

if __name__ == '__main__':
    main()
