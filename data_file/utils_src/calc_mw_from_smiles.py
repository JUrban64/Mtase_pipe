import rdkit
from rdkit.Chem.Descriptors import ExactMolWt
from rdkit import Chem



def calculate_mw_from_smiles(smiles):
    """
    takes input smiles and create list of mw
    """ 

    mols = [Chem.MolFromSmiles(i) for i in smiles]
    mw = [ExactMolWt(i) for i in mols]
    return mw

