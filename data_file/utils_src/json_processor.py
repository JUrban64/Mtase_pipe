from pathlib import Path
from typing import List, Dict, Optional, Tuple
from tempfile import TemporaryDirectory
import json
import re

# pxdock je volitelný (v postprocess env nemusí být)
try:
    from pxdock.common.rmsd_calculator import write_ligand_to_sdf
except Exception:
    write_ligand_to_sdf = None

def _load_json_lenient(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        txt = p.read_text(encoding="utf-8", errors="ignore")
        # odstraň jednoduché "trailing comma"
        txt = re.sub(r",\s*([}\]])", r"\1", txt)
        return json.loads(txt)

class JsonProcesor:
    def __init__(self, base_dir: Path):
        """
        base_dir = kořenový adresář výstupu Protenixu (typicky obsahuje smiles_map.json).
        JSONy bývají v podadresáři json_results (pokud existuje).
        """
        self.base_dir = Path(base_dir)
        self.json_folder = self.base_dir / "json_results" if (self.base_dir / "json_results").exists() else self.base_dir
        root_map = self.base_dir / "smiles_map.json"
        sub_map = self.json_folder / "smiles_map.json"
        self.smiles_map_path = root_map if root_map.exists() else sub_map

    def _sorted_map_keys(self, smiles_map: Dict[str, str]) -> List[str]:
        return list(smiles_map.keys())

    def _find_json_for_key(self, key: str) -> Optional[Path]:
        # preferuj "*out*.json"
        cands = sorted(self.json_folder.glob(f"{key}*out*.json"))
        if not cands:
            cands = sorted(self.json_folder.glob(f"{key}*.json"))
        return cands[0] if cands else None

    def extract_energy_and_pscore(self, out_file: str):
        if not self.smiles_map_path.exists():
            print(f"Warning: Smiles map file not found at {self.smiles_map_path}")
            Path(out_file).write_text("smiles\tscore\tpscore\tbscore\n", encoding="utf-8")
            return

        smiles_map = _load_json_lenient(self.smiles_map_path)
        with open(out_file, "w", encoding="utf-8") as fw:
            fw.write("smiles\tscore\tpscore\tbscore\n")
            for key in self._sorted_map_keys(smiles_map):
                smi = str(smiles_map.get(key, "")).replace("\t", " ").replace("\n", " ").strip()
                energy = pscore = bscore = ""
                jf = self._find_json_for_key(key)
                if jf and jf.exists():
                    try:
                        data = _load_json_lenient(jf)
                        poses = data.get("poses", [])
                        pose0 = poses[0] if poses else {}
                        energy = pose0.get("score", pose0.get("energy", ""))
                        pscore = pose0.get("pscore", data.get("pscore", ""))
                        bscore = (data.get("best_pose", {}) or {}).get("bscore", pose0.get("bscore", ""))
                    except Exception:
                        pass
                fw.write(f"{smi}\t{energy}\t{pscore}\t{bscore}\n")

    def _reconstruct_sdf_from_ligand(self, mapped_smiles: str, ligand_xyz) -> str:
        if write_ligand_to_sdf is None:
            return ""
        content = ""
        with TemporaryDirectory() as tmpdir:
            tmp_sdf = Path(tmpdir) / "lig.sdf"
            try:
                write_ligand_to_sdf(mapped_smiles=mapped_smiles, xyz=[ligand_xyz], output_fpath=str(tmp_sdf))
                content = tmp_sdf.read_text(encoding="utf-8")
                if content and not content.rstrip().endswith("$$$$"):
                    content = content.rstrip("\n") + "\n$$$$\n"
            except Exception:
                content = ""
        return content

    def extract_sdf_with_smiles(self) -> List[Tuple[str, str]]:
        """Vrátí list (smiles, sdf_block) ve stejném pořadí jako v smiles_map.json."""
        results: List[Tuple[str, str]] = []
        if not self.smiles_map_path.exists():
            print(f"Warning: Smiles map file not found at {self.smiles_map_path}")
            return results

        smiles_map = _load_json_lenient(self.smiles_map_path)
        for key in self._sorted_map_keys(smiles_map):
            smi = str(smiles_map.get(key, "")).replace("\t", " ").replace("\n", " ").strip()
            block = ""
            jf = self._find_json_for_key(key)
            if jf and jf.exists():
                try:
                    data = _load_json_lenient(jf)
                    block = (data.get("best_pose", {}) or {}).get("mol_block", "") or \
                            (data.get("poses", [{}])[0] or {}).get("mol_block", "") or \
                            (data.get("poses", [{}])[0] or {}).get("sdf", "")
                    if not block:
                        poses = data.get("poses", [])
                        pose0 = poses[0] if poses else {}
                        ligand = pose0.get("ligand") or data.get("ligand")
                        if ligand and ligand.get("xyz"):
                            mapped_smiles = data.get("mapped_smiles", smi)
                            block = self._reconstruct_sdf_from_ligand(mapped_smiles, ligand["xyz"])
                except Exception:
                    block = ""
            results.append((smi, block))
        return results

    def extract_sdf(self) -> List[str]:
        return [b for _, b in self.extract_sdf_with_smiles()]