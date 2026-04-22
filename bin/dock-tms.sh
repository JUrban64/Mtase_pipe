#!/bin/bash
set -euo pipefail

if [[ -z "${INPUT:-}" || -z "${OUTPUT:-}" ]]; then
  echo "Error: Musíš nastavit INPUT a OUTPUT jako proměnné prostředí."
  exit 1
fi

: "${CPU:=2}"
: "${RUN_VINA:=true}"
: "${RUN_GNINA:=true}"
: "${RUN_PROT:=true}"
: "${VINA_CONF:=vina_conf.yaml}"
: "${GNINA_CONF:=gnina_conf.yaml}"
: "${PROT_CONF:=config_prox.yaml}"

TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
VINA_OUT_FILE="vina_result_${TIMESTAMP}.db"
GNINA_OUT_FILE="gnina_result_${TIMESTAMP}.db"
PROTENIX_OUT_DIR="protenix_res_${TIMESTAMP}"
PROTENIX_OUT_ABS="$(pwd)/${PROTENIX_OUT_DIR}"
RESULT_DF="docking_result_${TIMESTAMP}.csv"

echo "INPUT: $INPUT"
echo "OUTPUT: $OUTPUT"
echo "TIMESTAMP: $TIMESTAMP"

[[ -f "convert_smiles_to_sdf.py" ]] || { echo "Error: convert_smiles_to_sdf.py nebyl nalezen v $PWD"; exit 1; }
[[ -f "results_to_csv_arg.py" ]] || { echo "Error: results_to_csv_arg.py nebyl nalezen v $PWD"; exit 1; }

module add mambaforge
module add libxml2/2.9.13-gcc-10.2.1-ov3wk3g
module add cuda/12.6.1-gcc-10.2.1-hplxoqp
export PATH=/storage/brno2/home/urbany/gnina:$PATH
export LD_LIBRARY_PATH=/storage/brno2/home/urbany/.conda/envs/easydock/lib:$LD_LIBRARY_PATH

conda activate /storage/brno2/home/urbany/.conda/envs/easydock
echo "Number of ligands in this run is: $(wc -l < "$INPUT")"
python3 ./convert_smiles_to_sdf.py -i "$INPUT" -o ligands.sdf

if [[ "$RUN_VINA" == "true" ]]; then
  echo "Running Vina..."
  easydock -i "$INPUT" -o "$VINA_OUT_FILE" --program vina --config "$VINA_CONF" -c "$CPU" --sdf --protonation molgpka || echo "vina failed"
fi

if [[ "$RUN_GNINA" == "true" ]]; then
  echo "Running GNINA..."
  easydock -i "$INPUT" -o "$GNINA_OUT_FILE" --program gnina --config "$GNINA_CONF" -c "$CPU" --sdf --protonation molgpka || echo "gnina failed"
fi

if [[ "$RUN_PROT" == "true" ]]; then
  echo "Running Protenix..."
  conda deactivate
  conda activate /storage/brno2/home/urbany/.conda/envs/protenix-dock
  mkdir -p "$PROTENIX_OUT_ABS"
  INPUT_ABS="$(pwd)/$INPUT"

  python3 protenix_arg_cache.py \
    -l ligands.sdf \
    --smiles-file "$INPUT_ABS" \
    -o "$PROTENIX_OUT_ABS" \
    --config-file "$PROT_CONF" \
    --cache-dir "MTase_1766_cache" || echo "protenix failed"
fi

echo "Starting Postprocessing..."
conda deactivate
conda activate /storage/brno2/home/urbany/.conda/envs/postprocessing

python3 ./results_to_csv_arg.py \
  --vina_db "$VINA_OUT_FILE" \
  --gnina_db "$GNINA_OUT_FILE" \
  --protenix_res "$PROTENIX_OUT_ABS" \
  --prot_conf "$PROT_CONF" \
  --output "$RESULT_DF"

echo "Moving results to temporary output directory '$OUTPUT'..."
mkdir -p "$OUTPUT"
[[ -f "$VINA_OUT_FILE" ]] && mv "$VINA_OUT_FILE" "$OUTPUT/"
[[ -f "$GNINA_OUT_FILE" ]] && mv "$GNINA_OUT_FILE" "$OUTPUT/"
[[ -d "$PROTENIX_OUT_ABS" ]] && mv "$PROTENIX_OUT_ABS" "$OUTPUT/"
[[ -f "$RESULT_DF" ]] && mv "$RESULT_DF" "$OUTPUT/"

echo "Pipeline finished for this chunk."
