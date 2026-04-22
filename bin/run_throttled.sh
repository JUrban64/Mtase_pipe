#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
MAIN_SMILES_FILE="$PROJECT_DIR/SA_chembl_smiles.smi"
CHUNK_SIZE=1
CHUNKS_DIR="$PROJECT_DIR/smi_chunks"
SCRIPT_TO_RUN="$PROJECT_DIR/bin/main_par.sh"

# MAXIMÁLNÍ POČET SOUBĚŽNÝCH ÚLOH (běžících + čekajících ve frontě)
MAX_JOBS=200

echo ">>> Příprava dat..."
mkdir -p "$CHUNKS_DIR"
rm -f "$CHUNKS_DIR"/chunk_*.smi

if [[ ! -f "$MAIN_SMILES_FILE" ]]; then
  echo "Chyba: Vstupní soubor '$MAIN_SMILES_FILE' nebyl nalezen."
  exit 1
fi

TOTAL_LINES=$(wc -l < "$MAIN_SMILES_FILE")
if [[ "$TOTAL_LINES" -eq 0 ]]; then
  echo "Chyba: Vstupní soubor je prázdný!"
  exit 1
fi
NUM_JOBS=$(( (TOTAL_LINES + CHUNK_SIZE - 1) / CHUNK_SIZE ))

echo ">>> Rozděluji soubor..."
split -l "$CHUNK_SIZE" -d -a 5 --additional-suffix=.smi "$MAIN_SMILES_FILE" "$CHUNKS_DIR/chunk_"
echo "Vstupní soubor rozdělen na $NUM_JOBS částí."

echo ">>> Začínám odesílat úlohy (Limit: $MAX_JOBS souběžně)..."

for (( i=1; i<=NUM_JOBS; i++ )); do
  while true; do
    # Počítáme jen úlohy aktuálního uživatele ve stavu Q/R (čeká/běží).
    CURRENT_JOBS=$(qstat -u "$USER" | awk 'NR>2 && ($10=="Q" || $10=="R") {c++} END {print c+0}')

    if [[ "$CURRENT_JOBS" -lt "$MAX_JOBS" ]]; then
      break
    fi

    echo "    Fronta je plná ($CURRENT_JOBS úloh). Čekám..."
    sleep 300
  done

  echo "Odesílám úlohu $i z $NUM_JOBS"
  qsub -v PROJECT_DIR="$PROJECT_DIR",CHUNKS_DIR="$CHUNKS_DIR",PBS_ARRAY_INDEX="$i" "$SCRIPT_TO_RUN"

  # Krátká pauza, aby se plánovač nezahltil požadavky.
  sleep 1
done

echo ">>> Všechny úlohy byly odeslány do fronty."
