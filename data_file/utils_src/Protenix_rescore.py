from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from vina import Vina




def protenix_rescore(path_to_protenix_ligands,
                     receptor_path="receptor.pdbqt",
                     box_size=[15, 12, 15],
                     box_center=[-43, 32, -44]):
    
    """
    rescore poses form Protenix using AutoDock Vina
    Args:
        path_to_protenix_ligands: path to SDF file with Protenix ligands
        receptor_path: path to receptor in PDBQT format
        box_size: size of the docking box [x, y, z]
        box_center: center of the docking box [x, y, z]
    Returns:
        scores: list of Vina scores
        ligands_pdbqt: list of ligands in PDBQT format
    """

    ligands_pdbqt = []
    prep = MoleculePreparation()

    print("Loading ligands and converting to PDBQT...")
    suppl = Chem.SDMolSupplier(path_to_protenix_ligands, sanitize=False, removeHs=False)
    for idx, mol in enumerate(suppl):
        if mol is None:
            continue
        # Explicitní H
        mol = Chem.RemoveHs(mol)
        mol = Chem.AddHs(mol)

        try:
            setups = prep(mol)
            if not setups:
                continue

            pdbqt_out = PDBQTWriterLegacy.write_string(setups[0])

            # --- Ošetření návratové hodnoty ---
            if isinstance(pdbqt_out, tuple):
                pdbqt_str = pdbqt_out[0]   # první prvek je PDBQT text
            else:
                pdbqt_str = pdbqt_out

            if isinstance(pdbqt_str, bytes):
                pdbqt_str = pdbqt_str.decode("utf-8")

            ligands_pdbqt.append(pdbqt_str)

        except Exception as e:
            print(f"Skip {idx}: {e}")

        

    print(f"Converted {len(ligands_pdbqt)} ligands to PDBQT format.")

    # Vina instanci můžeme recyklovat (mapy jen jednou)
    v = Vina(sf_name='vina')
    v.set_receptor(receptor_path)
    v.compute_vina_maps(center=box_center, box_size=box_size)

    scores = []
    scores_opt = []
    for i, pdbqt_str in enumerate(ligands_pdbqt):
        try:
            v.set_ligand_from_string(pdbqt_str)
            score = v.score()[0]
            scores.append(score)
            energy_minimized = v.optimize()
            scores_opt.append(energy_minimized[0])
            print(f"Ligand {i+1}: score = {score}, optimized score = {energy_minimized[0]}")
        except Exception as e:
            print(f"Ligand {i+1} scoring failed: {e}")
            scores.append(None)
            scores_opt.append(None)  # ← zajistí stejnou délku obou polí

    return scores, ligands_pdbqt, scores_opt



