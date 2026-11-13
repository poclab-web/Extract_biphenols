import os
import sys
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdmolops, Descriptors

RDLogger.DisableLog("rdApp.*")

def generate_biphenol_smiles(mol_phenol, bond_index):

    mol_h = Chem.AddHs(mol_phenol)

    # Connect two phenol molecules with explicit hydrogen atoms
    combined = Chem.CombineMols(mol_h, mol_h)
    offset = mol_h.GetNumAtoms()

    atom1_idx = bond_index
    atom2_idx = offset + bond_index

    rwmol = Chem.RWMol(combined)

    # Check the atoms to be connected
    for atom_idx in [atom1_idx, atom2_idx]:
        atom = rwmol.GetAtomWithIdx(atom_idx)

        if atom.GetSymbol() != "C":
            raise ValueError(f"Atom {atom_idx} is not carbon.")

        if not atom.GetIsAromatic():
            raise ValueError(f"Atom {atom_idx} is not aromatic.")

    # Find the explicit hydrogen atom attached to each target carbon atom
    h_indices = []

    for atom_idx in [atom1_idx, atom2_idx]:
        atom = rwmol.GetAtomWithIdx(atom_idx)

        h_neighbors = [
            nbr.GetIdx()
            for nbr in atom.GetNeighbors()
            if nbr.GetSymbol() == "H"
        ]

        if len(h_neighbors) == 0:
            raise ValueError(
                f"Atom {atom_idx} has no hydrogen to replace. "
                "This position may already be substituted."
            )

        h_indices.append(h_neighbors[0])

    # Remove hydrogen atoms, starting from the highest atom index to avoid index shifts
    for h_idx in sorted(h_indices, reverse=True):
        rwmol.RemoveAtom(h_idx)

    # Adjust atom indices to account for the removal of hydrogen atoms
    removed = sorted(h_indices)

    def adjust_index(idx, removed_indices):
        return idx - sum(1 for h_idx in removed_indices if h_idx < idx)

    atom1_idx = adjust_index(atom1_idx, removed)
    atom2_idx = adjust_index(atom2_idx, removed)

    # Connect the phenyl rings with a single bond rather than an aromatic bond
    rwmol.AddBond(atom1_idx, atom2_idx, Chem.rdchem.BondType.SINGLE)

    mol_biphenol = rwmol.GetMol()
    Chem.SanitizeMol(mol_biphenol)
    mol_biphenol = Chem.RemoveHs(mol_biphenol)

    smiles_biphenol = Chem.MolToSmiles(mol_biphenol, canonical=True)
    inchi_biphenol = Chem.MolToInchi(mol_biphenol)
    inchikey_biphenol = Chem.MolToInchiKey(mol_biphenol)

    return smiles_biphenol, inchi_biphenol, inchikey_biphenol

def generate_biphenol_smiles_main(smiles_phenol):

    mol_phenol = Chem.MolFromSmiles(smiles_phenol)
    substructure_phenol = Chem.MolFromSmarts("[OH1]c1ccccc1")
    match_atoms = mol_phenol.GetSubstructMatch(substructure_phenol)

    C = []
    for atom in mol_phenol.GetAtoms():
        if atom.GetIdx() in match_atoms:
            if atom.GetSymbol() == "O":
                O = atom.GetIdx()
            else:
                C.append(atom.GetIdx())
    
    ortho = []
    meta = []

    for i in C:
        distance_from_O = rdmolops.GetShortestPath(mol_phenol, O, i)

        if len(distance_from_O) == 3:
            ortho.append(i)
        elif len(distance_from_O) == 4:
            meta.append(i)
        elif len(distance_from_O) == 5:
            para = i
    
    atom_o1 = mol_phenol.GetAtomWithIdx(ortho[0])
    atom_o2 = mol_phenol.GetAtomWithIdx(ortho[1])
    atom_p = mol_phenol.GetAtomWithIdx(para)

    neighbors_o1 = atom_o1.GetNeighbors()
    neighbors_o2 = atom_o2.GetNeighbors()
    neighbors_p = atom_p.GetNeighbors()

    # Generate a biphenol by coupling the two ortho positions
    if len(neighbors_o1) == len(neighbors_o2) == 2:

        # If both ortho positions are unsubstituted, compare the CIP ranks of the two meta-position carbons
        # and generate a biphenol by coupling the ortho positions adjacent to the meta-position carbons
        # with the lower CIP ranks
        
        meta_cip = []
        for i in meta:
            meta_cip.append(int(mol_phenol.GetAtomWithIdx(i).GetProp("_CIPRank")))
        
        if meta_cip[0] == meta_cip[1]:
            biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[0])
        
        elif meta_cip[0] < meta_cip[1]:
            atom_m1 = mol_phenol.GetAtomWithIdx(meta[0])
            
            if atom_o1 in atom_m1.GetNeighbors():
                biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[0])
            else:
                biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[1])
        
        else:
            atom_m2 = mol_phenol.GetAtomWithIdx(meta[1])

            if atom_o1 in atom_m2.GetNeighbors():
                biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[0])
            else:
                biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[1])
    
    elif len(neighbors_o1) == len(neighbors_o2) == 3:
        # If both ortho positions are substituted, do not generate a biphenol through ortho–ortho coupling
        biphenol_o = ['None', 'None', 'None']
    
    elif len(neighbors_o1) < len(neighbors_o2):
        biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[0])
    
    elif len(neighbors_o1) > len(neighbors_o2):
        biphenol_o = generate_biphenol_smiles(mol_phenol, ortho[1])
    
    # Generate a biphenol by coupling the two para positions
    if len(neighbors_p) == 2:
        biphenol_p = generate_biphenol_smiles(mol_phenol, para)
    
    else:
        biphenol_p = ['None', 'None', 'None']
    
    return [biphenol_o[0], biphenol_o[1], biphenol_o[2], biphenol_p[0], biphenol_p[1], biphenol_p[2]]

def filter_compounds(smiles):

    ALLOWED_ATOMS = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        return False

    mol_wt = Descriptors.ExactMolWt(mol)
    if mol_wt >= 1000:
        return False  

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in ALLOWED_ATOMS:
            return False

    return True

def main(input_csv_path):
    df_phenols = pd.read_csv(input_csv_path)
    biphenol_li = []

    for smiles_phenol in df_phenols['smiles']:
        biphenol_li.append(generate_biphenol_smiles_main(smiles_phenol))
    
    df_biphenol = pd.DataFrame(biphenol_li, 
                               columns=['smiles_biphenols_o-o', 'inchi_biphenols_o-o', 'inchikey_biphenols_o-o',
                                        'smiles_biphenols_p-p', 'inchi_biphenols_p-p', 'inchikey_biphenols_p-p'])

    smiles_li = df_biphenol['smiles_biphenols_o-o'].to_list() + df_biphenol['smiles_biphenols_p-p'].to_list()
    inchi_li = df_biphenol['inchi_biphenols_o-o'].to_list() + df_biphenol['inchi_biphenols_p-p'].to_list()
    inchikey_li = df_biphenol['inchikey_biphenols_o-o'].to_list() + df_biphenol['inchikey_biphenols_p-p'].to_list()
    df_biphenol_2 = pd.DataFrame({'inchi': inchi_li, 'inchikey': inchikey_li, 'smiles': smiles_li})
    df_biphenol_2 = df_biphenol_2.dropna()
    df_biphenol_2 = df_biphenol_2.drop_duplicates(subset='inchi')

    df_biphenol_2_filtered = df_biphenol_2[df_biphenol_2['smiles'].apply(filter_compounds)].copy()
    df_biphenol_2_filtered['qed'] = df_biphenol_2_filtered['smiles'].apply(lambda x: Descriptors.qed(Chem.MolFromSmiles(x)))

    parent_dir = os.path.dirname(input_csv_path)
    df_biphenol_2_filtered.to_csv(f'{parent_dir}/biphenols_generated_from_monomers.csv', index=False)

if __name__ == "__main__":
    input_csv_path = sys.argv[1]

    main(input_csv_path)