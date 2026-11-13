import sys
import glob
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

def read_rdf(rdf_list):
    list_ = []
    for _ in rdf_list:
        with open(_, encoding="utf_8") as f:
            rdf = f.read()
        rdf_n = rdf.split("\n")
        rdf_RXN = '\n'.join(rdf_n[3:]).split("$RXN")
        rxn_str = ["$RXN"+s for s in rdf_RXN[1:]]
        df = pd.DataFrame(rxn_str,columns=['rxn_str'])
        list_.append(df)
    df = pd.concat(list_, ignore_index=True, axis=0)
    
    rxns=[]
    for i in range(len(df)):
        with open('rxn.txt', 'w', encoding='utf_8') as f:
            f.write(df["rxn_str"][i])
        rxn = AllChem.ReactionFromRxnFile("rxn.txt")
        rxns.append(rxn)
    df["rxn"] = rxns
    return df

def rxn_analyze(df):
    df['num_rea'] = [rxn.GetNumReactantTemplates() for rxn in df['rxn']]
    df['num_pro'] = [rxn.GetNumProductTemplates() for rxn in df['rxn']]
    df['mols_rea'] = [rxn.GetReactants() for rxn in df['rxn']]
    df['mols_pro'] = [rxn.GetProducts() for rxn in df['rxn']]
    return df

def get_conditions(df):
    for name_ in ['RGT','SOL','CAT']:
        pro = []
        for i in range(len(df)):
            rxn_n = df['rxn_str'][i].split('\n')
            pro_ = []
            i=1
            while True:
                try:
                    pro_.append(rxn_n[rxn_n.index('$DTYPE RXN:VAR(1):'+name_+'('+str(i)+'):CAS_RN')+1].strip('$DATUM '))
                    i+=1
                except: break
            pro.append(pro_)
        df[name_] = pro
    return df

def get_smiles_rea(df):
    smiles_reas = []
    for i in range(len(df)):
        try:
            mol_rea = df['mols_rea'][i][0]
            smiles_rea = Chem.MolToSmiles(mol_rea)
            smiles_reas.append(smiles_rea)
        except:
            smiles_reas.append('error')
    df['smiles_rea'] = smiles_reas
    return df

def get_smiles_pro_yld(df, biphenol_smarts):
    biphenol_mol = Chem.MolFromSmarts(biphenol_smarts)
    smiles_pros = []
    yld = []
    for i in range(len(df)):
        try:
            for j in range(len(df['mols_pro'][i])):
                mol = Chem.MolFromSmiles(Chem.MolToSmiles(df['mols_pro'][i][j]))
                if mol.HasSubstructMatch(biphenol_mol):
                    smiles_pro = Chem.MolToSmiles(mol)
                    smiles_pros.append(smiles_pro)
                    break
        except:
            smiles_pros.append('error')
        
        if i+1 != len(smiles_pros):
            smiles_pros.append('error')
        
        rxn_n = df['rxn_str'][i].split('\n')
        for k in [str(j+1)]:
            try:
                yld.append(int(rxn_n[rxn_n.index('$DTYPE RXN:VAR(1):PRO('+k+'):YIELD')+1].strip('$DATUM ')))
            except:
                yld.append(None)
    
    df['smiles_pro'] = smiles_pros
    df['ylds'] = yld
    return df

def get_reference(df):
    references=[]
    for i in range(len(df)):
        rxn_n=df['rxn_str'][i].split('\n')
        try:
            j=1
            t1=str(rxn_n[rxn_n.index("$DTYPE RXN:VAR(1):REFERENCE(1):TITLE")+j].replace('$DATUM ',''))
            j+=1
            while "$DTYPE" not in str(rxn_n[rxn_n.index("$DTYPE RXN:VAR(1):REFERENCE(1):TITLE")+j]):
                tj=str(rxn_n[rxn_n.index("$DTYPE RXN:VAR(1):REFERENCE(1):TITLE")+j])
                t1=t1+' '+tj
                j+=1
            references.append(t1)
        except:
            references.append('error')
    df['reference']=references
    return df

def main(rdf_folder_path, product):

    rdf_list = glob.glob(f"{rdf_folder_path}/*.rdf")
    if product == 'o-o':
        biphenol_smarts = '[OH]c1c(-c2c([OH])cccc2)cccc1'
    elif product == 'p-p':
        biphenol_smarts = '[OH]c1ccc(-c2ccc([OH])cc2)cc1'
    else:
        raise ValueError("Please enter o-o or p-p.")

    df = read_rdf(rdf_list)
    df = rxn_analyze(df)
    df = get_conditions(df)
    df = get_smiles_rea(df)
    df = get_smiles_pro_yld(df, biphenol_smarts)
    df = get_reference(df)
    df = df[df['smiles_pro']!='error']
    df.to_csv(f'Synthesized/Reaction_{product}_coupling.csv', index=False)

if __name__ == "__main__":
    
    rdf_folder_path = sys.argv[1]
    product = sys.argv[2]

    main(rdf_folder_path, product)