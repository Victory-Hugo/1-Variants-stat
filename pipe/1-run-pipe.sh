#!/usr/bin/env bash
set -euo pipefail

CONF_FILE="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-Variants-stat/conf/1-run-pipe.conf"

if [[ ! -f "$CONF_FILE" ]]; then
    echo "配置文件不存在: $CONF_FILE" >&2
    exit 1
fi

# 加载配置变量
# shellcheck disable=SC1090
source "$CONF_FILE"

mkdir -p "$OUTPUT_DIR" "$STATS_OUT_DIR" "$RESULTS_VAR_DIR" "$RESULTS_CSV_DIR"

process_file() {
    SAMPLE_FILE="$1"
    BASENAME=$(basename "$SAMPLE_FILE" .txt)
    OUTPUT_VCF="${OUTPUT_DIR%/}/${BASENAME}.vcf.gz"

    echo "正在处理样本文件: $SAMPLE_FILE"

    bcftools view \
        --force-samples \
        --threads "$BCFTOOLS_THREADS" \
        --samples-file "$SAMPLE_FILE" \
        -Oz \
        "$VCF_FILE" \
        -o "$OUTPUT_VCF"

    bcftools index "$OUTPUT_VCF"
}

export -f process_file
export INPUT_DIR
export OUTPUT_DIR
export VCF_FILE
export BCFTOOLS_THREADS

parallel -j "$PARALLEL_JOBS" process_file {} ::: "$INPUT_DIR"/*.txt

echo "VCF 子集提取完成。"

export PYTHON_BIN
export STATS_SCRIPT
export STATS_OUT_DIR

find "$STATS_INPUT_DIR" -maxdepth 1 -type f -name '*.vcf.gz' | \
parallel -j "$STATS_JOBS" '
  infile={}
  base=$(basename "$infile" .vcf.gz)
  "$PYTHON_BIN" "$STATS_SCRIPT" \
    --vcf "$infile" \
    --out  "$STATS_OUT_DIR/${base}.csv" \
    --var-out "$STATS_OUT_DIR/${base}.var.csv"
'

echo "变异统计完成。"

for file in "$STATS_OUT_DIR"/*.var.csv; do
  mv "$file" "$RESULTS_VAR_DIR/"
done

for file in "$STATS_OUT_DIR"/*.csv; do
  mv "$file" "$RESULTS_CSV_DIR/"
done

"$PYTHON_BIN" \
    "$MERGE_SCRIPT" \
  --merge-dir "$RESULTS_CSV_DIR/" \
  --merge-out "$RESULTS_CSV_DIR/$MERGE_CSV_NAME" \
  --var-dir "$RESULTS_VAR_DIR/" \
  --out "$RESULTS_VAR_DIR/$MERGE_VAR_NAME"

"$PYTHON_BIN" \
  "$VENN_SCRIPT" \
  --input  "$RESULTS_VAR_DIR/$MERGE_VAR_NAME" \
  --output "$RESULTS_VAR_DIR/$VENN_OUT_NAME"

echo "全部流程完成。"
