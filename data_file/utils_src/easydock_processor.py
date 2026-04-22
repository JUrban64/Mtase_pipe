import sqlite3
from pathlib import Path

def process_easydock_db(db_path):
    db_path = Path(db_path)
    if not db_path.exists():
        print(f"Varování: DB neexistuje: {db_path}")
        return [], [], []
    conn = sqlite3.connect(str(db_path))
    try:
        cur = conn.cursor()
        cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name='mols'")
        if cur.fetchone() is None:
            print(f"Varování: v {db_path} chybí tabulka 'mols'")
            return [], [], []
        rows = cur.execute("SELECT smi, docking_score, mol_block FROM mols").fetchall()
        smiles = [r[0] for r in rows]
        scores = [r[1] for r in rows]
        mol_blocks = [r[2] for r in rows]
        return smiles, scores, mol_blocks
    finally:
        conn.close()

