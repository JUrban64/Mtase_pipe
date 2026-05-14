import pandas as pd
from pathlib import Path
from sklearn.preprocessing import MinMaxScaler
import glob

# 1. Nastavení cest a parametrů
base_dir = Path('parallel_results_/')
cols_to_keep = ['smiles', 'vina_score_corrected', 'gnina_score_corrected', "protenix_bscore_corrected", "vina_sdf", "gnina_sdf", "protenix_sdf"]
output_file = '45K_HUGO.csv'

all_data = []

# 2. Iterace přes složky a sběr dat
print("Načítám CSV soubory...")
csv_files = base_dir.glob('results_chunk_*/docking_result_*.csv')

for file_path in csv_files:
    try:
        df = pd.read_csv(file_path, usecols=cols_to_keep)
        all_data.append(df)
    except Exception as e:
        print(f"Chyba při čtení {file_path}: {e}")

# Spojení všech tabulek do jedné
final_df = pd.concat(all_data, ignore_index=True)


# ---------------------------------------------------------
# 3. ODSTRANĚNÍ ODLEHLÝCH HODNOT (OUTLIERS) POMOCÍ IQR
# ---------------------------------------------------------
print(f"Původní počet řádků před filtrací: {len(final_df)}")

# Výpočet 1. a 3. kvartilu a mezikvartilového rozpětí (IQR) pro Protenix
Q1 = final_df['protenix_bscore_corrected'].quantile(0.25)
Q3 = final_df['protenix_bscore_corrected'].quantile(0.75)
IQR = Q3 - Q1

# Definice povolených hranic
# Násobič 1.5 je standard, pro volnější filtraci lze použít 3.0
lower_bound = Q1 - 1.5 * IQR
upper_bound = Q3 + 1.5 * IQR

# Odfiltrování celých řádků, které u Protenixu ustřelily
final_df = final_df[
    (final_df['protenix_bscore_corrected'] >= lower_bound) &
    (final_df['protenix_bscore_corrected'] <= upper_bound)
].reset_index(drop=True)

print(f"Počet řádků po odstranění extrémů: {len(final_df)}")
# ---------------------------------------------------------


# 4. Normalizace skóre
print("Normalizuji skóre...")
scaler = MinMaxScaler()

score_cols = ['vina_score_corrected', 'gnina_score_corrected', "protenix_bscore_corrected"]

# Obrácení znamének před normalizací
final_df["vina_score_corrected"] = -1 * final_df["vina_score_corrected"]
final_df["protenix_bscore_corrected"] = -1 * final_df["protenix_bscore_corrected"]

final_df[[f'{c}_norm' for c in score_cols]] = scaler.fit_transform(final_df[score_cols])


# 5. Kombinace skóre (Meta-skóre)
final_df['final_combo_score'] = (
    final_df['vina_score_corrected_norm'] + 
    final_df['gnina_score_corrected_norm'] +
    final_df['protenix_bscore_corrected_norm']
) / 3

# 6. Uložení výsledku
final_df.sort_values('final_combo_score', ascending=False, inplace=True)
final_df.to_csv(output_file, index=False)
print(f"Hotovo! Výsledky uloženy do {output_file}")