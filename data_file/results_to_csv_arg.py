import pandas as pd
import yaml
import numpy as np
from pathlib import Path
import argparse
import os
from rdkit import Chem
from rdkit.Chem.SaltRemover import SaltRemover
import traceback

# Vlastní moduly
from utils_src.easydock_processor import process_easydock_db
from utils_src.score_decor import score_decor
from utils_src.calc_mw_from_smiles import calculate_mw_from_smiles
from utils_src.Protenix_rescore import protenix_rescore
from utils_src.json_processor import JsonProcesor

def _resolve_px_json_dir(base_dir: Path) -> Path:
    """
    Vrátí správný adresář s Protenix JSONy a smiles_map.json.
    Pokud existuje podadresář 'json_results', použije se ten, jinak base_dir.
    """
    cand = base_dir / "json_results"
    return cand if cand.exists() else base_dir

def get_inchikey_prefix(smiles_string):
    """
    Vygeneruje InChI klíč a vrátí pouze jeho první blok (konektivitu).
    Tato verze nejprve kanonizuje SMILES, aby byla robustnější vůči
    různým formátům zápisu stejné molekuly.
    """
    if not isinstance(smiles_string, str) or not smiles_string.strip():
        return None
    try:
        # Krok 1: Vytvoření molekuly z SMILES
        mol = Chem.MolFromSmiles(smiles_string)
        if not mol:
            return None

        # Krok 2: Odstranění solí a výběr největšího fragmentu (dobrá praxe)
        mol = SaltRemover().StripMol(mol, dontRemoveEverything=True)
        frags = Chem.GetMolFrags(mol, asMols=True)
        if frags:
            mol = max(frags, key=lambda m: m.GetNumAtoms())

        # Krok 3: Vygenerování kanonického SMILES, které sjednotí formát
        canonical_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
        canonical_mol = Chem.MolFromSmiles(canonical_smiles)

        # Krok 4: Vygenerování InChIKey z kanonické a sjednocené reprezentace
        if canonical_mol:
            return Chem.MolToInchiKey(canonical_mol).split('-')[0]
        return None
    except Exception:
        return None


def results_to_csv(path_vina_db, path_gnina_db, path_protenix_res, path_prot_conf, output_path):
    """
    Zpracuje výsledky z různých dokovacích programů a sloučí je do jednoho CSV souboru
    na základě InChI klíče (pouze konektivita).
    """
    # --- 1. Načtení Vina dat jako základu ---
    if not Path(path_vina_db).exists():
        print(f"Chyba: Soubor Vina DB nebyl nalezen v '{path_vina_db}'. Ukončuji.")
        Path(output_path).touch()
        return

    vina_smiles, vina_scores, vina_sdfs = process_easydock_db(path_vina_db)
    data = pd.DataFrame({
        "smiles": vina_smiles,
        "vina_score": vina_scores,
        "vina_sdf": vina_sdfs
    })
    print(f"Načteno {len(data)} výsledků z Viny.")

    # Vytvoření robustního slučovacího klíče z InChI
    data['merge_key'] = data['smiles'].apply(get_inchikey_prefix)
    original_smiles_count = len(data)
    data.dropna(subset=['merge_key'], inplace=True)
    if len(data) < original_smiles_count:
        print(f"Varování: {original_smiles_count - len(data)} řádků z Viny bylo odstraněno kvůli neplatným SMILES.")

    # --- 2. Výpočet MW a korekce Vina skóre ---
    data['mw'] = calculate_mw_from_smiles(data["smiles"].tolist())
    data["vina_score_corrected"] = score_decor(data['mw'], data["vina_score"])

    # --- 3. Zpracování a spojení GNINA dat pomocí 'merge_key' ---
    try:
        if Path(path_gnina_db).exists():
            gnina_smiles, gnina_scores, gnina_sdfs = process_easydock_db(path_gnina_db)
            gnina_df = pd.DataFrame({
                'smiles_gnina': gnina_smiles,
                'gnina_score': gnina_scores,
                'gnina_sdf': gnina_sdfs
            })
            gnina_df['merge_key'] = gnina_df['smiles_gnina'].apply(get_inchikey_prefix)
            data = pd.merge(data, gnina_df.drop(columns=['smiles_gnina']), on='merge_key', how='left')
            data["gnina_score_corrected"] = score_decor(data['mw'], data["gnina_score"])
            print(f"Data z Gniny sloučena. Nalezeno shod pro {data['gnina_score'].notna().sum()} molekul.")
        else:
            print(f"Varování: Soubor Gnina DB nebyl nalezen v '{path_gnina_db}'. Přeskakuji.")
    except Exception as e:
        print(f"Nepodařilo se zpracovat nebo sloučit data z Gniny: {e}")

    # --- 4. Zpracování a spojení Protenix dat pomocí 'merge_key' ---
    try:
        protenix_full_path = Path(path_protenix_res)
        print(f"Hledám výsledky Protenixu v: {protenix_full_path.resolve()}")

        # Předávej kořenový adresář; JsonProcesor si sám najde json_results i smiles_map.json
        json_p = JsonProcesor(protenix_full_path)
        json_p.extract_energy_and_pscore("temp_protenix.txt")

        if Path("temp_protenix.txt").exists() and Path("temp_protenix.txt").stat().st_size > 0:
            protenix_df = pd.read_csv("temp_protenix.txt", sep='\t', header=0, engine='python', dtype={'smiles': str})
            protenix_df.columns = [str(c).strip().lower() for c in protenix_df.columns]

            protenix_df.rename(columns={'smiles': 'smiles_protenix'}, inplace=True)
            protenix_df['merge_key'] = protenix_df['smiles_protenix'].apply(get_inchikey_prefix)
            protenix_df.dropna(subset=['merge_key'], inplace=True)

            rename_map = {'score': 'protenix_score', 'pscore': 'protenix_pscore', 'bscore': 'protenix_bscore'}
            protenix_df.rename(columns=rename_map, inplace=True)

            for col in ['protenix_score', 'protenix_pscore', 'protenix_bscore']:
                if col in protenix_df.columns:
                    protenix_df[col] = pd.to_numeric(protenix_df[col], errors='coerce')

            # Získej (smiles, sdf) páry a namapuj SDF přes merge_key (InChIKey)
            sdf_pairs = json_p.extract_sdf_with_smiles()
            if sdf_pairs:
                sdf_df = pd.DataFrame(sdf_pairs, columns=['smiles_pxmap', 'protenix_sdf'])
                sdf_df['merge_key'] = sdf_df['smiles_pxmap'].apply(get_inchikey_prefix)
                protenix_df = pd.merge(protenix_df, sdf_df[['merge_key', 'protenix_sdf']], on='merge_key', how='left')

            data = pd.merge(data, protenix_df.drop(columns=['smiles_protenix']), on='merge_key', how='left')
            print(f"Data z Protenixu sloučena. Nalezeno shod pro {data['protenix_score'].notna().sum()} molekul.")

            # Doplnění chybějících hodnot a korekce
            for col in ['protenix_score', 'protenix_pscore', 'protenix_bscore']:
                if col in data.columns and data[col].isnull().any():
                    mean_val = data[col].mean()
                    if pd.notna(mean_val): data[col].fillna(mean_val, inplace=True)

            for score_type in ["protenix_score", "protenix_pscore", "protenix_bscore"]:
                if score_type in data.columns:
                    data[f"{score_type}_corrected"] = score_decor(data['mw'], data[score_type])

            if 'protenix_sdf' in data.columns:
                data['protenix_sdf'] = np.where(
                    data['protenix_sdf'].astype(str).str.strip() == '',
                    np.nan,
                    data['protenix_sdf']
                )
                # reset index pro bezpečné iloc
                valid_sdf_series = data.dropna(subset=['protenix_sdf']).reset_index(drop=True)
                if not valid_sdf_series.empty:
                    print("Přeskórovávám pózy z Protenixu pomocí Viny...")
                    temp_sdf_path = "temp_protenix_sdf.sdf"
                    valid_sdf_blocks = [blk for blk in valid_sdf_series['protenix_sdf'].tolist() if isinstance(blk, str) and blk.strip()]
                    if valid_sdf_blocks:
                        with open(temp_sdf_path, "w") as f:
                            f.write("".join(valid_sdf_blocks))
                        if Path(temp_sdf_path).stat().st_size > 0:
                            with open(path_prot_conf, 'r') as f:
                                prot_conf = yaml.safe_load(f)
                            px_scores, px_pdbqt, px_scores_opt = protenix_rescore(
                                path_to_protenix_ligands=temp_sdf_path,
                                receptor_path=prot_conf.get('receptor'),
                                box_center=prot_conf.get('center'),
                                box_size=prot_conf.get('size')
                            )
                            if px_scores:
                                # Pojistky délek
                                px_scores = list(px_scores)
                                px_scores_opt = list(px_scores_opt) if px_scores_opt is not None else []
                                if len(px_scores_opt) < len(px_scores):
                                    px_scores_opt += [None] * (len(px_scores) - len(px_scores_opt))
                                conv_n = len(px_pdbqt) if px_pdbqt is not None else len(px_scores)
                                n = min(len(px_scores), len(px_scores_opt), conv_n, len(valid_sdf_series))
                                if n > 0:
                                    merge_keys_for_scores = valid_sdf_series['merge_key'].iloc[:n].to_list()
                                    rescore_df = pd.DataFrame({
                                        'merge_key': merge_keys_for_scores,
                                        'px_vina_score': px_scores[:n],
                                        'px_vina_score_optimized': px_scores_opt[:n],
                                    })
                                    data = pd.merge(data, rescore_df, on='merge_key', how='left')
                                    for score_col in ['px_vina_score', 'px_vina_score_optimized']:
                                        if score_col in data.columns:
                                            data[score_col] = pd.to_numeric(data[score_col], errors='coerce')
                                            data[score_col].fillna(data[score_col].mean(), inplace=True)
                                            data[f"{score_col}_corrected"] = score_decor(data['mw'], data[score_col])
                                    if 'px_vina_score_corrected' in data.columns and 'vina_score_corrected' in data.columns:
                                        data["Protenix_vina_linComb"] = data["px_vina_score_corrected"].add(data["vina_score_corrected"], fill_value=0)
                                    print("Pózy z Protenixu byly úspěšně přeskórovány.")
                else:
                    print("Nejsou dostupné žádné SDF bloky z Protenixu. Přeskakuji rescoring.")
        else:
            print("Soubor 'temp_protenix.txt' nebyl nalezen nebo je prázdný. Přeskakuji zpracování Protenixu.")
    except Exception as e:
        print(f"Zpracování Protenixu selhalo s chybou: {e}")
        traceback.print_exc()
    finally:
        for temp_file in ["temp_protenix.txt", "temp_protenix_sdf.sdf"]:
            if Path(temp_file).exists(): os.remove(temp_file)

    # --- 5. Finalizace a uložení ---
    if 'merge_key' in data.columns:
        data.drop(columns=['merge_key'], inplace=True)

    final_columns = [
        "smiles", "mw", "vina_score", "vina_score_corrected", "gnina_score", "gnina_score_corrected",
        "protenix_score", "protenix_score_corrected", "protenix_pscore", "protenix_pscore_corrected",
        "protenix_bscore", "protenix_bscore_corrected", "px_vina_score", "px_vina_score_corrected",
        "px_vina_score_optimized", "px_vina_score_optimized_corrected", "Protenix_vina_linComb",
        "vina_sdf", "gnina_sdf", "protenix_sdf"
    ]
    for col in final_columns:
        if col not in data.columns: data[col] = np.nan

    data = data.reindex(columns=final_columns)
    data.to_csv(output_path, index=False)
    print(f"Výsledky byly úspěšně uloženy do souboru: {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Zpracuje výsledky dokování a exportuje je do CSV.")
    parser.add_argument("--vina_db", required=True, help="Cesta k databázi vina_result.db")
    parser.add_argument("--gnina_db", required=True, help="Cesta k databázi gnina_result.db")
    parser.add_argument("--protenix_res", required=True, help="Cesta k adresáři s výsledky Protenix")
    parser.add_argument("--prot_conf", required=True, help="Cesta ke konfiguračnímu YAML souboru pro Protenix")
    parser.add_argument("--output", default="docking_results.csv", help="Cesta k výstupnímu CSV souboru")
    args = parser.parse_args()
    results_to_csv(
        path_vina_db=args.vina_db, path_gnina_db=args.gnina_db,
        path_protenix_res=args.protenix_res, path_prot_conf=args.prot_conf,
        output_path=args.output
    )