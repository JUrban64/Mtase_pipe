#!/bin/bash
#PBS -N driver
#PBS -l select=1:ncpus=1:mem=5gb
#PBS -l walltime=01:00:00
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Vrátí se zpět do pracovní složky odkud jsi qsuboval.
cd "${PBS_O_WORKDIR:-$PWD}"

echo "=== DRIVER START === $(date)"
echo "Pracuji v: $(pwd)"

chmod +x "$SCRIPT_DIR/run_throttled.sh"
"$SCRIPT_DIR/run_throttled.sh"

echo "=== DRIVER END === $(date)"
