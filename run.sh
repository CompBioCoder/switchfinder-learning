#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -eq 0 ]]; then
  echo "Usage: ./run.sh lesson [--step] | human_pilot | rfam_pilot | human_full | rfam_full"
  exit 2
fi
if [[ ! -f upstream/SwitchFinder/wrappers/apply_classifier.py ]]; then
  echo "Fetch the upstream code with: git submodule update --init"
  exit 1
fi
image=$(cat image.txt)
docker run -i --rm --platform linux/amd64 --network none \
  --cpus "${SWITCH_CPUS:-4}" -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "SWITCH_IMAGE=$image" -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD:/study" -w /study "$image" bash -ec '
    export PATH="/opt/conda/envs/switch_finder_env/bin:$PATH"
    export PYTHONPATH=/study/upstream
    if [[ "$1" == lesson ]]; then
      shift
      exec bash scripts/lesson.sh "$@"
    fi
    exec python -u scripts/run.py "$@"
  ' bash "$@"
