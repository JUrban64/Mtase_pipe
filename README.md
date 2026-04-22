# Mtase_pipe

Pipeline pro dávkové dokování (Vina/GNINA/Protenix) nad SMILES vstupem v HPC prostředí (PBS).

## Struktura projektu

- `bin/` - orchestrace a spouštěcí shell skripty
  - `run_driver.sh` - driver job (spouští throttled launcher)
  - `run_throttled.sh` - rozsekání SMILES + postupné qsub s limitem fronty
  - `main_par.sh` - worker job pro jeden chunk
  - `dock-tms.sh` - vlastní docking pipeline ve scratch
- `data_file/` - data a Python skripty pipeline
  - `convert_smiles_to_sdf.py`
  - `results_to_csv_arg.py`
  - `protenix_arg_cache.py`
  - `*.yaml`, `*.pdbqt`, `utils_src/`
- root wrappery (`run_driver.sh`, `run_throttled.sh`, `main_par.sh`) - zachovaná zpětná kompatibilita, delegují do `bin/`

## Rychlé spuštění

1. Zkontroluj vstupní soubor:
   - `SA_chembl_smiles.smi`
2. Spusť driver přes PBS:
   - `qsub run_driver.sh`

Wrapper v rootu zavolá `bin/run_driver.sh`, takže stávající způsob spuštění zůstává stejný.

## Jak pipeline běží

1. `bin/run_throttled.sh` rozdělí `SA_chembl_smiles.smi` na `smi_chunks/chunk_XXXXX.smi`.
2. Podle limitu `MAX_JOBS` odesílá worker úlohy (`bin/main_par.sh`).
3. Worker zkopíruje potřebné soubory do `SCRATCHDIR`.
4. Spustí `bin/dock-tms.sh`, který:
   - převádí SMILES -> SDF,
   - spouští Vina/GNINA/Protenix podle přepínačů,
   - dělá postprocessing do CSV.
5. Výsledky ukládá do `parallel_results_/results_chunk_XXXXX/`.

## Důležité proměnné

V `bin/run_throttled.sh`:
- `CHUNK_SIZE` - velikost chunku
- `MAX_JOBS` - max počet současně čekajících/běžících úloh

V `bin/main_par.sh`:
- `RUN_VINA`, `RUN_GNINA`, `RUN_PROT`
- `CPU`

## Poznámky ke stabilitě

- Skripty v `bin/` běží s `set -euo pipefail` (fail-fast).
- Ošetřené kopírování CSV, když žádné nevznikne.
- Opravené volání `results_to_csv_arg.py` bez neviditelných znaků v příkazu.

## Lokální test syntaxe shell skriptů

```bash
bash -n bin/run_driver.sh
bash -n bin/run_throttled.sh
bash -n bin/main_par.sh
bash -n bin/dock-tms.sh
```

## Licence

Doplň podle toho, jak chceš projekt publikovat (např. MIT).
