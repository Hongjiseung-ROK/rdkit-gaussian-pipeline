import os
import argparse
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from tqdm import tqdm

def align_to_z_axis(conf, center_idx, target_idx, direction=1.0):
    """
    center_idx를 원점(0,0,0)에 두고,
    target_idx가 Z축(direction=1.0이면 +Z, -1.0이면 -Z) 상에 놓이도록 전체를 평행이동/회전합니다.
    """
    pos_c = np.array(conf.GetAtomPosition(center_idx))
    for i in range(conf.GetNumAtoms()):
        p = np.array(conf.GetAtomPosition(i))
        conf.SetAtomPosition(i, p - pos_c)
        
    pos_x = np.array(conf.GetAtomPosition(target_idx))
    norm_x = np.linalg.norm(pos_x)
    if norm_x < 1e-4: return
    v = pos_x / norm_x
    z_axis = np.array([0.0, 0.0, float(direction)])
    
    axis = np.cross(v, z_axis)
    sin_angle = np.linalg.norm(axis)
    cos_angle = np.dot(v, z_axis)
    
    if sin_angle > 1e-6:
        axis = axis / sin_angle
        K = np.array([[0, -axis[2], axis[1]],
                      [axis[2], 0, -axis[0]],
                      [-axis[1], axis[0], 0]])
        R = np.eye(3) + sin_angle * K + (1 - cos_angle) * np.dot(K, K)
        for i in range(conf.GetNumAtoms()):
            p = np.array(conf.GetAtomPosition(i))
            conf.SetAtomPosition(i, np.dot(R, p))
    elif cos_angle < 0: # 180 flip
        for i in range(conf.GetNumAtoms()):
            p = np.array(conf.GetAtomPosition(i))
            conf.SetAtomPosition(i, np.array([p[0], -p[1], -p[2]]))

def align_rotation_around_z(conf, anchor_idx, target_vec_xy):
    """
    Z축 정렬이 끝난 상태에서 분자를 Z축을 중심으로 회전시켜
    anchor_idx 원자의 X,Y 좌표가 target_vec_xy의 X,Y 방향과 일치하도록 합니다.
    """
    p = np.array(conf.GetAtomPosition(anchor_idx))
    v = p[:2]
    norm_v = np.linalg.norm(v)
    if norm_v < 1e-4: return
    v = v / norm_v
    
    t = target_vec_xy[:2]
    norm_t = np.linalg.norm(t)
    if norm_t < 1e-4: return
    t = t / norm_t
    
    dot = np.clip(np.dot(v, t), -1.0, 1.0)
    det = v[0]*t[1] - v[1]*t[0]
    angle = np.arctan2(det, dot)
    
    cos_a = np.cos(angle)
    sin_a = np.sin(angle)
    R = np.array([
        [cos_a, -sin_a, 0],
        [sin_a,  cos_a, 0],
        [0,      0,     1]
    ])
    for i in range(conf.GetNumAtoms()):
        p_i = np.array(conf.GetAtomPosition(i))
        conf.SetAtomPosition(i, np.dot(R, p_i))

def get_heavy_neighbor(mol, c_idx, exclude_idx):
    c_atom = mol.GetAtomWithIdx(c_idx)
    for n in c_atom.GetNeighbors():
        if n.GetIdx() != exclude_idx and n.GetAtomicNum() > 1:
            return n.GetIdx()
    for n in c_atom.GetNeighbors():
        if n.GetIdx() != exclude_idx:
            return n.GetIdx()
    return -1

def generate_qst2_input(smiles_nu, smiles_sub, rxn_name, output_dir="data/raw/gaussian_inputs"):
    mol_nu = Chem.MolFromSmiles(smiles_nu)
    mol_sub = Chem.MolFromSmiles(smiles_sub)
    if not mol_nu or not mol_sub: return False, "Invalid SMILES"
    
    mol_nu = Chem.AddHs(mol_nu)
    mol_sub = Chem.AddHs(mol_sub)
    
    # Generate 3D for Reactants
    etkdg_params = AllChem.ETKDGv3()
    etkdg_params.randomSeed = 42

    if AllChem.EmbedMolecule(mol_nu, etkdg_params) == -1:
        return False, f"EmbedMolecule failed for nucleophile: {smiles_nu}"
    if AllChem.EmbedMolecule(mol_sub, etkdg_params) == -1:
        return False, f"EmbedMolecule failed for substrate: {smiles_sub}"
    try:
        AllChem.MMFFOptimizeMolecule(mol_nu)
    except: pass
    try:
        AllChem.MMFFOptimizeMolecule(mol_sub)
    except: pass
    
    # 1. Identify reaction centers
    c_idx, x_idx = -1, -1
    for bond in mol_sub.GetBonds():
        a1 = bond.GetBeginAtom()
        a2 = bond.GetEndAtom()
        if a1.GetSymbol() == 'C' and a2.GetSymbol() in ['F', 'Cl', 'Br', 'I']:
            c_idx, x_idx = a1.GetIdx(), a2.GetIdx()
            break
        elif a2.GetSymbol() == 'C' and a1.GetSymbol() in ['F', 'Cl', 'Br', 'I']:
            c_idx, x_idx = a2.GetIdx(), a1.GetIdx()
            break
    if c_idx == -1: return False, "No C-X reaction center found"
    
    nu_center_idx = -1
    for i, atom in enumerate(mol_nu.GetAtoms()):
        if atom.GetFormalCharge() < 0:
            nu_center_idx = i
            break
    if nu_center_idx == -1: nu_center_idx = 0
    
    # 2. Align Reactants
    conf_sub = mol_sub.GetConformer()
    align_to_z_axis(conf_sub, c_idx, x_idx, direction=1.0)
    
    conf_nu = mol_nu.GetConformer()
    neighbors = mol_nu.GetAtomWithIdx(nu_center_idx).GetNeighbors()
    if neighbors: # 친핵체 꼬리가 기질을 향하지 않게 방향 정렬
        align_to_z_axis(conf_nu, nu_center_idx, neighbors[0].GetIdx(), direction=-1.0)
    else:
        p_c = np.array(conf_nu.GetAtomPosition(nu_center_idx))
        for i in range(mol_nu.GetNumAtoms()):
            conf_nu.SetAtomPosition(i, np.array(conf_nu.GetAtomPosition(i)) - p_c)
            
    # Shift Nu to -Z = 3.5 with off-axis jitter to avoid 180 degree linear angle singularities
    # 0.15 Å jitter (increased from 0.05) is needed for linear nucleophiles like CN- and N3-
    for i in range(mol_nu.GetNumAtoms()):
        p = np.array(conf_nu.GetAtomPosition(i))
        conf_nu.SetAtomPosition(i, p + np.array([0.15, 0.15, -3.5]))
        
    # 3. Create Authentic Product Molecule
    prod_rw = Chem.RWMol()
    sub_idx_map, nu_idx_map = {}, {} # Reactant idx -> Product idx
    
    for i, atom in enumerate(mol_sub.GetAtoms()):
        if i == x_idx: continue
        sub_idx_map[i] = prod_rw.AddAtom(atom)
        
    for bond in mol_sub.GetBonds():
        b_idx, e_idx = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if b_idx == x_idx or e_idx == x_idx: continue
        prod_rw.AddBond(sub_idx_map[b_idx], sub_idx_map[e_idx], bond.GetBondType())
        
    for i, atom in enumerate(mol_nu.GetAtoms()):
        nu_idx_map[i] = prod_rw.AddAtom(atom)
        
    for bond in mol_nu.GetBonds():
        prod_rw.AddBond(nu_idx_map[bond.GetBeginAtomIdx()], nu_idx_map[bond.GetEndAtomIdx()], bond.GetBondType())
        
    # Add new C-Nu bond
    prod_rw.AddBond(sub_idx_map[c_idx], nu_idx_map[nu_center_idx], Chem.BondType.SINGLE)
    
    # Adjust formal charge (Nu loses negative charge, usually)
    orig_charge = mol_nu.GetAtomWithIdx(nu_center_idx).GetFormalCharge()
    prod_rw.GetAtomWithIdx(nu_idx_map[nu_center_idx]).SetFormalCharge(orig_charge + 1)
    
    prod_mol = prod_rw.GetMol()
    try:
        Chem.SanitizeMol(prod_mol)
    except Exception as e:
        return False, f"SanitizeMol failed for product of {rxn_name}: {e}"

    if AllChem.EmbedMolecule(prod_mol, etkdg_params) == -1:
        return False, f"EmbedMolecule failed for product of {rxn_name}"
    try:
        AllChem.MMFFOptimizeMolecule(prod_mol)
    except: pass
    
    # 4. Align Product
    conf_prod = prod_mol.GetConformer()
    # Nu가 생성물에서는 역방향이 아니라 중심에서 -z방향에 위치하게 함 (그래야 Umbrella 구조가 +z를 향함)
    align_to_z_axis(conf_prod, sub_idx_map[c_idx], nu_idx_map[nu_center_idx], direction=-1.0)
    
    anchor_idx = get_heavy_neighbor(mol_sub, c_idx, x_idx)
    if anchor_idx != -1:
        target_vec_xy = np.array(conf_sub.GetAtomPosition(anchor_idx))
        align_rotation_around_z(conf_prod, sub_idx_map[anchor_idx], target_vec_xy)
        
    # 5. Write to Gaussian Input
    charge = Chem.GetFormalCharge(mol_nu) + Chem.GetFormalCharge(mol_sub)
    mult = 1
    
    gjf_path = os.path.join(output_dir, f"{rxn_name}_qst2.gjf")
    with open(gjf_path, "w") as f:
        f.write(f"%chk={rxn_name}.chk\n")
        f.write("%nprocshared=4\n")
        f.write("%mem=4GB\n")
        f.write("#p b3lyp/6-31+g(d) opt=(qst2,calcfc,cartesian,maxcycles=100) freq scf=xqc\n\n")
        
        f.write(f"Reactant state for {rxn_name}\n\n")
        f.write(f"{charge} {mult}\n")
        for i, atom in enumerate(mol_sub.GetAtoms()):
            p = np.array(conf_sub.GetAtomPosition(i))
            f.write(f"{atom.GetSymbol():<2} {p[0]:10.5f} {p[1]:10.5f} {p[2]:10.5f}\n")
        for i, atom in enumerate(mol_nu.GetAtoms()):
            p = np.array(conf_nu.GetAtomPosition(i))
            f.write(f"{atom.GetSymbol():<2} {p[0]:10.5f} {p[1]:10.5f} {p[2]:10.5f}\n")
        f.write("\n")
        
        f.write(f"Product state for {rxn_name}\n\n")
        f.write(f"{charge} {mult}\n")
        for i, atom in enumerate(mol_sub.GetAtoms()):
            if i == x_idx:
                f.write(f"{atom.GetSymbol():<2} {0.15:10.5f} {0.15:10.5f} {3.5:10.5f}\n")
            else:
                p = np.array(conf_prod.GetAtomPosition(sub_idx_map[i]))
                f.write(f"{atom.GetSymbol():<2} {p[0]:10.5f} {p[1]:10.5f} {p[2]:10.5f}\n")
        for i, atom in enumerate(mol_nu.GetAtoms()):
            p = np.array(conf_prod.GetAtomPosition(nu_idx_map[i]))
            f.write(f"{atom.GetSymbol():<2} {p[0]:10.5f} {p[1]:10.5f} {p[2]:10.5f}\n")
        f.write("\n")
        
    return True, gjf_path

def main():
    output_dir = "data/raw/gaussian_inputs"
    os.makedirs(output_dir, exist_ok=True)
    
    reactions = []
    
    # Set A
    nu_dict_a = {
        "OH": "[OH-]", "SH": "[SH-]", "CN": "[C-]#N", 
        "N3": "[N-]=[N+]=[N-]", "OMe": "[O-]C", "SMe": "[S-]C", "Formate": "O=C[O-]"
    }
    for name, smiles in nu_dict_a.items():
        reactions.append((smiles, "CBr", f"SetA_{name}_CBr"))
        
    # Set B
    sub_dict_b = {
        "Methyl": "CBr", "Ethyl": "CCBr", "Propyl": "CCCBr", 
        "Isobutyl": "CC(C)CBr", "Isopropyl": "CC(C)Br"
    }
    for name, smiles in sub_dict_b.items():
        reactions.append(("[C-]#N", smiles, f"SetB_CN_{name}"))
        
    # Set C
    sub_dict_c = {
        "H": "ClCC1=CC=CC=C1",
        "OMe": "COC1=CC=C(CCl)C=C1",
        "Me": "CC1=CC=C(CCl)C=C1",
        "F": "FC1=CC=C(CCl)C=C1",
        "NO2": "O=[N+]([O-])C1=CC=C(CCl)C=C1",
        "CN": "N#CC1=CC=C(CCl)C=C1"
    }
    for name, smiles in sub_dict_c.items():
        reactions.append(("[N-]=[N+]=[N-]", smiles, f"SetC_N3_Benzyl_{name}"))

    success_cnt = 0
    errors = []
    
    print(f"Total reactions to build (Authentic Atom-Mapped QST2): {len(reactions)}")
    for smiles_nu, smiles_sub, rxn_name in tqdm(reactions, desc="Building QST2 geometries"):
        success, msg = generate_qst2_input(smiles_nu, smiles_sub, rxn_name, output_dir)
        if success:
            success_cnt += 1
        else:
            errors.append(msg)
            
    print(f"\nDone! Successfully generated {success_cnt}/{len(reactions)} .gjf files.")
    if errors:
        print("\nErrors encountered:")
        for e in errors:
            print(f" - {e}")

if __name__ == "__main__":
    main()
