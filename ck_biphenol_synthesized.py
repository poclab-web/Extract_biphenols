import sys
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

def MolWt_check(df):

    df["MolWt_rea"] = df["mol_rea"].map(Descriptors.ExactMolWt)
    df["MolWt_pro"] = df["mol_pro"].map(Descriptors.ExactMolWt)
    df['MolWt_check'] = df['MolWt_pro']-df['MolWt_rea']*2+2
    df = df[(df['MolWt_check']>-1)&(df['MolWt_check']<1)]
    
    return df

def Stereolysis(df):

    df['smiles_pro'] = [Chem.MolToSmiles(mol, isomericSmiles=False) for mol in df['mol_pro']]
    df['mol_pro'] = [Chem.MolFromSmiles(smiles) for smiles in df['smiles_pro']]
    df['inchi_pro'] = [Chem.MolToInchi(mol) for mol in df['mol_pro']]
    df['inchikey_pro'] = [Chem.MolToInchiKey(mol) for mol in df['mol_pro']]
    
    df = df[['inchi_pro','inchikey_pro','smiles_pro','mol_pro']]
    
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

def main(input_csv_path_1, input_csv_path_2):

    csv_path_li = [input_csv_path_1, input_csv_path_2]
    df_li = []

    for csv in csv_path_li:
        df = pd.read_csv(csv)
        df['mol_rea'] = [Chem.MolFromSmiles(smiles) for smiles in df['smiles_rea']]
        df['mol_pro'] = [Chem.MolFromSmiles(smiles) for smiles in df['smiles_pro']]
        df = df.query('num_rea == 1')
        df = df.query('mol_rea.notnull()', engine='python')
        df = df.query('mol_pro.notnull()', engine='python')

        df = MolWt_check(df)
        df = Stereolysis(df)

        mask = df['mol_pro'].apply(filter_compounds).astype(bool)
        df = df.loc[mask].copy()
        df['qed'] = df['mol_pro'].map(Descriptors.qed)
        df.drop('mol_pro', axis=1, inplace=True)

        df = df.rename(columns={'inchi_pro': 'inchi', 'inchikey_pro': 'inchikey', 
                                'smiles_pro': 'smiles'})
        df_li.append(df)

    df_all = pd.concat(df_li, axis=0)
    df_all.drop_duplicates(subset="inchi", inplace=True)
    df_all.to_csv('Synthesized/biphenol_list.csv', index=False)

if __name__ == "__main__":

    input_csv_path_1 = sys.argv[1]
    input_csv_path_2 = sys.argv[2]

    main(input_csv_path_1, input_csv_path_2)