import argparse
import os
import yaml
import json
from pxdock import ProtenixDock
from pxdock.common import get_logger
from rdkit import Chem

logger = get_logger(__name__)

def load_config(path):
    if not os.path.exists(path):
        return {}
    with open(path, "r") as f:
        return yaml.safe_load(f) or {}

def main():
    parser = argparse.ArgumentParser(description="Run docking with ProtenixDock (native cache support).")
    parser.add_argument("-cfile", "--config-file", type=str, default="config.yaml")
    parser.add_argument("-r", "--receptor", type=str)
    parser.add_argument("-l", "--ligand", type=str)
    parser.add_argument("-c", "--center", type=float, nargs=3)
    parser.add_argument("-s", "--size", type=float, nargs=3)
    parser.add_argument("--cache-dir", type=str, help="Cesta k adresáři pro uložení/načtení map.")
    parser.add_argument("-o", "--outdir", type=str)
    parser.add_argument("-n", "--num-walker", type=int)
    parser.add_argument("--original-sdf", type=str, help="Path to original multi-ligand SDF.")
    parser.add_argument("--smiles-file", type=str, help="Path to original SMILES (.smi).")
    args = parser.parse_args()

    config = load_config(args.config_file)
    receptor = args.receptor or config.get("receptor")
    ligand_sdf_path = args.ligand or config.get("ligand")
    center = args.center or config.get("center", [-43, 32, -44])
    size = args.size or config.get("size", [15, 12, 15])
    outdir = args.outdir or config.get("outdir", "Protenix_meta_result")
    num_walker = args.num_walker or config.get("num_walker", 20)
    
    original_sdf_path = args.original_sdf if getattr(args, "original_sdf", None) else ligand_sdf_path

    if not receptor or not ligand_sdf_path:
        raise ValueError("Receptor and ligand files must be specified.")

    smiles_source = args.smiles_file if args.smiles_file else original_sdf_path
    
    # 1. Inicializace a příprava receptoru (set_box se musí volat vždy, inicializuje engine)
    logger.info("Initializing ProtenixDock and preparing receptor structure...")
    dock_instance = ProtenixDock(receptor)
    dock_instance.set_box(center, size)

    # 2. Logika pro Cache Mapy
    # Používáme metody restore_cache_maps a generate_cache_maps z vašeho zdrojáku
    
    cache_path = None
    if args.cache_dir:
        cache_path = args.cache_dir
    else:
        cache_path = os.path.join(outdir, "cache_maps")

    maps_loaded = False
    
    # Kontrola, zda existují mapy (.npy nebo .bin soubory uvnitř složky)
    if os.path.exists(cache_path) and os.listdir(cache_path):
        logger.info(f"Found existing cache directory: {cache_path}")
        try:
            # SPRÁVNÝ NÁZEV METODY: restore_cache_maps
            dock_instance.restore_cache_maps(output_dir=cache_path)
            logger.info("Interaction maps successfully restored from cache.")
            maps_loaded = True
        except Exception as e:
            logger.warning(f"Failed to restore maps: {e}. Will regenerate.")
    
    if not maps_loaded:
        logger.info(f"Generating new interaction maps (output to {cache_path})...")
        os.makedirs(cache_path, exist_ok=True)
        # SPRÁVNÝ NÁZEV METODY: generate_cache_maps s parametrem output_dir
        dock_instance.generate_cache_maps(spacing=0.175, output_dir=cache_path)
        logger.info("Maps generated and saved.")

    # ---------------------------------------------------------
    
    json_out_dir = os.path.join(outdir, "json_results")
    os.makedirs(json_out_dir, exist_ok=True)
    
    failed_ligands_log = os.path.join(outdir, "failed_ligands.log")
    smiles_map_path = os.path.join(outdir, "smiles_map.json")
    smiles_map = {}

    try:
        suppl_dock = list(Chem.SDMolSupplier(ligand_sdf_path, removeHs=False, sanitize=False))
        if not suppl_dock:
            logger.error(f"No molecules in SDF: {ligand_sdf_path}")
            return

        original_smiles_list = []
        if args.smiles_file and os.path.exists(args.smiles_file):
            with open(args.smiles_file, "r") as f:
                original_smiles_list = [ln.strip() for ln in f if ln.strip()]
        else:
            suppl_smiles = Chem.SDMolSupplier(original_sdf_path, removeHs=False, sanitize=True)
            original_smiles_list = [Chem.MolToSmiles(m, canonical=True) for m in suppl_smiles if m is not None]

        with open(failed_ligands_log, 'w') as f_failed:
            for i, mol in enumerate(suppl_dock):
                if mol is None: continue

                ligand_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"ligand_{i+1}"
                original_smiles = original_smiles_list[i] if i < len(original_smiles_list) else "SMILES_NOT_FOUND"
                map_key = f"_temp_ligand_{i}"
                smiles_map[map_key] = original_smiles

                temp_ligand_file = os.path.join(outdir, f"{map_key}.sdf")
                with Chem.SDWriter(temp_ligand_file) as writer:
                    writer.write(mol)
                
                try:
                    logger.info(f"Docking {ligand_name} ({i+1}/{len(suppl_dock)})...")
                    dock_instance.run_docking(temp_ligand_file, out_dir=json_out_dir, num_walker=num_walker, include_affinity=True)
                except Exception as e:
                    logger.error(f"Docking failed for {ligand_name}: {e}")
                    f_failed.write(f"{original_smiles}\t{ligand_name}\t{e}\n")
                finally:
                    if os.path.exists(temp_ligand_file): os.remove(temp_ligand_file)

        # Úklid map z paměti (volitelné)
        dock_instance.drop_cache_maps()

    finally:
        print(f"--> Writing SMILES map to: {os.path.abspath(smiles_map_path)}")
        with open(smiles_map_path, 'w') as f:
            json.dump(smiles_map, f, indent=4)

    print("Docking finished.")

if __name__ == "__main__":
    main()