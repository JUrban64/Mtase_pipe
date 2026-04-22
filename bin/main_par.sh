#!/bin/bash
#PBS -N Enamine_Sa1
#PBS -l select=1:ncpus=8:mem=12gb:scratch_ssd=30gb
#PBS -l walltime=00:40:00
set -euo pipefail

clean_up_job() {
  # Na některých clusterech je clean_scratch shell funkce, na jiných ne.
  if type clean_scratch >/dev/null 2>&1; then
    clean_scratch
  fi
}
trap clean_up_job TERM EXIT

: "${PROJECT_DIR:?PROJECT_DIR nebyl predan pres qsub -v}"
: "${CHUNKS_DIR:?CHUNKS_DIR nebyl predan pres qsub -v}"
: "${PBS_ARRAY_INDEX:?PBS_ARRAY_INDEX nebyl predan pres qsub -v}"
: "${SCRATCHDIR:?SCRATCHDIR neni nastaven}"

CHUNK_INDEX=$(printf "%05d" $((PBS_ARRAY_INDEX - 1)))
INPUT_SMI_CHUNK="chunk_${CHUNK_INDEX}.smi"
FINAL_OUTPUT_DIR="$PROJECT_DIR/parallel_results_/results_chunk_${CHUNK_INDEX}"

echo ">>> Job Array Index: $PBS_ARRAY_INDEX"
echo ">>> Zpracovávám chunk: $INPUT_SMI_CHUNK"
echo ">>> Výsledky budou uloženy do: $FINAL_OUTPUT_DIR"

echo ">>> Kopíruji data do scratch..."
cd "$SCRATCHDIR"

cp "$PROJECT_DIR/data_file"/*.py .
cp "$PROJECT_DIR/data_file"/*.txt .
cp "$PROJECT_DIR/data_file"/*.yaml .
cp "$PROJECT_DIR/data_file"/*.pdbqt .
cp "$PROJECT_DIR/bin/dock-tms.sh" .
cp -r "$PROJECT_DIR/data_file"/utils_src .
cp "$CHUNKS_DIR/$INPUT_SMI_CHUNK" .

echo ">>> Běžím z adresáře: $PWD"

chmod +x dock-tms.sh
export INPUT="$INPUT_SMI_CHUNK"
export OUTPUT="temp_results"
export VINA_CONF="vina_config.yaml"
export GNINA_CONF="gnina_config.yaml"
export PROT_CONF="config_prox.yaml"
export RUN_VINA=true
export RUN_GNINA=true
export RUN_PROT=false
export CPU=8
./dock-tms.sh

mkdir -p "$FINAL_OUTPUT_DIR"
if [[ -d "$OUTPUT" ]]; then
  shopt -s nullglob
  csv_files=("$OUTPUT"/*.csv)
  if (( ${#csv_files[@]} > 0 )); then
    cp -r "${csv_files[@]}" "$FINAL_OUTPUT_DIR/"
  else
    echo "Varování: V '$OUTPUT' nebyly nalezeny žádné CSV soubory."
  fi
  shopt -u nullglob
else
  echo "Chyba: Dočasný výstupní adresář '$OUTPUT' nebyl nalezen ve scratchi."
fi

if [[ -d "MTase_1766_cache" ]] && [[ -n "$(ls -A MTase_1766_cache)" ]]; then
  echo ">>> Aktualizuji cache na trvalém úložišti..."
  CACHE_STORAGE="$PROJECT_DIR/data_file/MTase_1766_cache"
  mkdir -p "$CACHE_STORAGE"
  cp -r MTase_1766_cache/* "$CACHE_STORAGE/"
  echo ">>> Cache aktualizována."
fi
