from rdkit import Chem
import argparse




def convert_smiles_file_to_sdf(input_smiles_file, output_sdf_file):
    with open(input_smiles_file, "r", encoding="utf-8") as file:
        smiles_list = [line.strip() for line in file if line.strip()]

    writer = Chem.SDWriter(output_sdf_file)

    for i, smiles in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smiles)
        if mol:  
            mol.SetProp("_Name", f"Molecule_{i+1}")  
            writer.write(mol)

    writer.close()



def main(): 

    parser = argparse.ArgumentParser()

    parser.add_argument("-i", "--input_smiles", type=str, help="path to folder that contais smiles")
    parser.add_argument("-o", "--output_sdf", type=str)



    args = parser.parse_args()


    input_smiles = args.input_smiles 
    output_sdf = args.output_sdf


    convert_smiles_file_to_sdf(input_smiles, output_sdf)


if __name__ == "__main__": 
    main()


