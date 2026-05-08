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
    parser = argparse.ArgumentParser(description="Run docking with ProtenixDock (Optimized Bulk Support).")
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
    parser.add_argument("--spacing", type=float, default=0.25, help="Grid resolution pro cache mapy.")
    args = parser.parse_args()

    config = load_config(args.config_file)
    receptor = args.receptor or config.get("receptor")
    ligand_sdf_path = args.ligand or config.get("ligand")
    center = args.center or config.get("center", [-43, 32, -44])
    size = args.size or config.get("size", [15, 12, 15])
    outdir = args.outdir or config.get("outdir", "Protenix_meta_result")
    
    # OPTIMIZATION: Doporučeno zarovnat walkers s počtem CPU (např. 32 pro 8 jader)
    num_walker = args.num_walker or config.get("num_walker", 32) 
    
    original_sdf_path = args.original_sdf if getattr(args, "original_sdf", None) else ligand_sdf_path

    if not receptor or not ligand_sdf_path:
        raise ValueError("Receptor and ligand files must be specified.")

    logger.info("Initializing ProtenixDock and preparing receptor structure...")
    dock_instance = ProtenixDock(receptor)
    dock_instance.set_box(center, size)

    # Cache Logic 
    cache_path = args.cache_dir if args.cache_dir else os.path.join(outdir, "cache_maps")
    maps_loaded = False
    
    if os.path.exists(cache_path) and os.listdir(cache_path):
        logger.info(f"Found existing cache directory: {cache_path}")
        try:
            dock_instance.restore_cache_maps(output_dir=cache_path)
            logger.info("Interaction maps successfully restored from cache.")
            maps_loaded = True
        except Exception as e:
            logger.warning(f"Failed to restore maps: {e}. Will regenerate.")
    
    if not maps_loaded:
        logger.info(f"Generating new interaction maps (output to {cache_path}) with spacing {args.spacing}...")
        os.makedirs(cache_path, exist_ok=True)
        dock_instance.generate_cache_maps(spacing=args.spacing, output_dir=cache_path)
        logger.info("Maps generated and saved.")

    json_out_dir = os.path.join(outdir, "json_results")
    os.makedirs(json_out_dir, exist_ok=True)
    smiles_map_path = os.path.join(outdir, "smiles_map.json")
    smiles_map = {}

    # Extract original SMILES 
    original_smiles_list = []
    if args.smiles_file and os.path.exists(args.smiles_file):
        with open(args.smiles_file, "r") as f:
            original_smiles_list = [ln.strip() for ln in f if ln.strip()]

    # Build SMILES map based on ligand names to keep compatibility with postprocessing
    suppl_dock = Chem.SDMolSupplier(ligand_sdf_path, removeHs=False, sanitize=False)
    for i, mol in enumerate(suppl_dock):
        if mol is None: continue
        # Protenix creates JSONs usually based on the ligand's _Name property
        ligand_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"ligand_{i+1}"
        original_smiles = original_smiles_list[i] if i < len(original_smiles_list) else "SMILES_NOT_FOUND"
        
        # We store the ligand_name as the key so the postprocessor knows what SMILES belongs to which output file
        smiles_map[ligand_name] = original_smiles

    try:
        # OPTIMIZATION: Vložit celý SDF soubor do engine naráz (bez for-cyklu)
        logger.info(f"Running bulk docking for {len(smiles_map)} ligands in {ligand_sdf_path}...")
        dock_instance.run_docking(
            ligand_sdf_path, 
            out_dir=json_out_dir, 
            num_walker=num_walker, 
            include_affinity=True
        )

        # Volitelné úklid paměti
        dock_instance.drop_cache_maps()

    except Exception as e:
        logger.error(f"Bulk docking failed: {e}")

    finally:
        print(f"--> Writing SMILES map to: {os.path.abspath(smiles_map_path)}")
        with open(smiles_map_path, 'w') as f:
            json.dump(smiles_map, f, indent=4)

    print("Docking finished.")

if __name__ == "__main__":
    main()