import sys
import glob
import pandas as pd
from tqdm import tqdm
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors

RDLogger.DisableLog("rdApp.*")

def phenol_scaffold(df):

    phenol_scaffold_mol = Chem.MolFromSmarts("[OH1]c1ccccc1")
    judge = []

    for mol in df["ROMol"]:
        if mol.HasSubstructMatch(phenol_scaffold_mol):
            judge.append(1)
        else:
            judge.append(0)

    df["judge_phenol"] = judge
    df.drop(df[df["judge_phenol"] == 0].index, inplace=True)

    return df

def biphenol_scaffold(df):    

    biphenol_scaffold_o = Chem.MolFromSmarts("[OH]c1c(-c2c([OH])cccc2)cccc1")
    biphenol_scaffold_p = Chem.MolFromSmarts("[OH]c1ccc(-c2ccc([OH])cc2)cc1")
    split_o = AllChem.ReactionFromSmarts('[O:1]-[c:2]1:[c:3](-[c:10]2:[c:11]:[c:12]:[c:13]:[c:14]:[c:9]:2-[O:8]):[c:4]:[c:5]:[c:6]:[c:7]:1 >> [O:1][c:2]1[c:3][c:4][c:5][c:6][c:7]1.[O:8][c:9]1[c:10][c:11][c:12][c:13][c:14]1')
    split_p = AllChem.ReactionFromSmarts('[O:1]-[c:2]1:[c:3]:[c:4]:[c:5](-[c:12]2:[c:13]:[c:14]:[c:9](:[c:10]:[c:11]:2)-[O:8]):[c:6]:[c:7]:1 >> [O:1][c:2]1[c:3][c:4][c:5][c:6][c:7]1.[O:8][c:9]1[c:10][c:11][c:12][c:13][c:14]1')
    
    judge_o = []
    judge_p = []

    for mol in df["ROMol"]:

        if mol.HasSubstructMatch(biphenol_scaffold_o):
            products = split_o.RunReactants([mol])
            products_list = list(x for group in products for x in group)
            products_inchi_li = [Chem.MolToInchi(x) for x in products_list]
            products_inchi_li = list(set(products_inchi_li))

            if len(products_inchi_li) == 1:
                judge_o.append(1)
            else:
                judge_o.append(0)
        
        else:
            judge_o.append(0)
        
        if mol.HasSubstructMatch(biphenol_scaffold_p):
            products = split_p.RunReactants([mol])
            products_list = list(x for group in products for x in group)
            products_inchi_li = [Chem.MolToInchi(x) for x in products_list]
            products_inchi_li = list(set(products_inchi_li))

            if len(products_inchi_li) == 1:
                judge_p.append(1)
            else:
                judge_p.append(0)
        
        else:
            judge_p.append(0)
    
    df["judge_biphenol_o"] = judge_o
    df["judge_biphenol_p"] = judge_p
    df.drop(df[(df["judge_biphenol_o"] == 0) & (df["judge_biphenol_p"] == 0)].index, inplace=True)

    return df

def filter_compounds(mol):

    ALLOWED_ATOMS = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}

    if mol is None:
        return False

    mol_wt = Descriptors.ExactMolWt(mol)
    if mol_wt >= 1000:
        return False  

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in ALLOWED_ATOMS:
            return False

    return True

def process_batch(df, phenol_biphenol):

    if int(phenol_biphenol) == 1:
        df = phenol_scaffold(df)
        df["inchi"] = df["ROMol"].map(Chem.MolToInchi)
        df["inchikey"] = df["ROMol"].map(Chem.MolToInchiKey)
        df["smiles"] = df["ROMol"].map(Chem.MolToSmiles)

        mask = df["ROMol"].apply(filter_compounds).astype(bool)
        df = df.loc[mask].copy()       
        df = df[['inchi', 'inchikey', 'smiles']]
        df = df.dropna()

    elif int(phenol_biphenol) == 2:
        df = biphenol_scaffold(df)
        df["inchi"] = df["ROMol"].map(Chem.MolToInchi)
        df["inchikey"] = df["ROMol"].map(Chem.MolToInchiKey)
        df["smiles"] = df["ROMol"].map(Chem.MolToSmiles)

        mask = df["ROMol"].apply(filter_compounds).astype(bool)
        df = df.loc[mask].copy()
        df["qed"] = df["ROMol"].map(Descriptors.qed)
        df = df[['inchi', 'inchikey', 'smiles', 'qed']]
        df = df.dropna()

    else:
        raise ValueError("Please enter 1 or 2.")

    return df

def main(sdf_folder_path, phenol_biphenol, batch_size=500):

    sdf_list = glob.glob(f'{sdf_folder_path}/*.sdf')
    all_results = []

    for sdf_file in sdf_list:
        suppl = Chem.SDMolSupplier(sdf_file, sanitize=False)
        batch = []
        count = 0

        for mol in tqdm(suppl):
            if mol is None:
                continue

            try:
                Chem.SanitizeMol(mol)
            except:
                continue

            batch.append(mol)
            count += 1

            if len(batch) >= batch_size:
                df = pd.DataFrame({'ROMol': batch})
                df = process_batch(df, phenol_biphenol)
                all_results.append(df)
                batch = []  # Reset

        if batch:
            df = pd.DataFrame({'ROMol': batch})
            df = process_batch(df, phenol_biphenol)
            all_results.append(df)

    if all_results:
        df_all = pd.concat(all_results, ignore_index=True)
        df_all.drop_duplicates(subset="inchi", inplace=True)

        if int(phenol_biphenol) == 1:
            df_all.to_csv(f'{sdf_folder_path}/phenols_list.csv', index=False)

        elif int(phenol_biphenol) == 2:
            df_all.to_csv(f'{sdf_folder_path}/biphenols_list.csv', index=False)

        else:
            raise ValueError("Please enter 1 or 2.")

    else:
        print("No matching compounds were found.")

if __name__ == "__main__":

    sdf_folder_path = sys.argv[1]
    phenol_biphenol = sys.argv[2]

    main(sdf_folder_path, phenol_biphenol)