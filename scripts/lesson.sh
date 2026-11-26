#!/usr/bin/env bash
# Called inside the pinned authors' container by ./run.sh lesson.
set -euo pipefail
case "${1:-}" in ""|--step) ;; *) echo "Usage: ./run.sh lesson [--step]"; exit 2 ;; esac
step=${1:-}
mkdir -p results
out=$(mktemp -d results/lesson.XXXXXX)
scratch=$(mktemp -d)
mkdir "$out/stems"
input=data/lesson.fa
focus=ENST00000383827_part_6
echo "本次练习的输出目录为 $out，输入为 $input。"
show_stage() {
  echo "$1"
  if [[ "$step" == --step ]]; then
    read -r -p "按回车继续，或按 Ctrl-C 结束。 " unused
  fi
}
run_stage() {
  local log="$1"
  shift
  python -m "SwitchFinder.wrappers.$1" "${@:2}" >"$log" 2>&1 || {
    tail -n 20 "$log" >&2
    return 1
  }
}
preview() {
  # Parallel stages may write records in a different order. Follow the same RNA.
  awk -v id="$focus" -v n="$2" '$0 == id {left=n} left>0 {print; left--}' "$1"
}
show_stage "1. 从每个片段的结构样本中寻找竞争茎。"
run_stage "$out/1.log" find_mutually_exclusive_stems \
  -f "$input" -o "$out/stems" --temp_files_folder "$scratch" \
  --RNAstructure_path "$RNAstructure_path" --num_processes 2
echo "跟踪片段 $focus。竞争茎的完整列表在 $out/stems/output.txt。"
preview "$out/stems/output.txt" 5
show_stage "2. 分别固定一段竞争茎，预测两套完整结构。"
run_stage "$out/2.log" fold_mutually_exclusive_structures \
  -f "$input" -s "$out/stems/output.txt" -o "$out/folds.txt" \
  --temp_files_folder "$scratch" --RNAstructure_path "$RNAstructure_path" --num_processes 2
preview "$out/folds.txt" 6
show_stage "3. 计算构象自由能，并搜索转换路径的能垒。"
run_stage "$out/3.log" calculate_energy_barriers \
  --dotbracket "$out/folds.txt" -o "$out/energies.txt" \
  --temp_files_folder "$scratch" --path_rnapathfinder "$RNApathfinder_path" --num_processes 2
if [[ ! -s "$out/energies.txt" ]]; then
  echo "这批片段没有产生有效能量记录。请检查 $out/3.log。" >&2
  exit 1
fi
preview "$out/energies.txt" 9
show_stage "4. 在这批可评分片段中标准化能量特征，用已训练好的权重排序。"
run_stage "$out/4.log" apply_classifier \
  --energies_filename "$out/energies.txt" --dataframe_output "$out/scores.tsv" \
  --text_output "$out/structures_with_energies.txt" --text_output_short "$out/structures.txt"
cat "$out/scores.tsv"
