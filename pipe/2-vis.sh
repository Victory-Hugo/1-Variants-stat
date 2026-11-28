#!/usr/bin/env bash
set -euo pipefail

CONF_FILE="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-Variants-stat/conf/2-vis.conf"

if [[ ! -f "$CONF_FILE" ]]; then
  echo "配置文件不存在: $CONF_FILE" >&2
  exit 1
fi

# shellcheck disable=SC1090
source "$CONF_FILE"

mkdir -p "$OUT_FREQ_DIR" "$OUT_MAF_DIR"

"$R_BIN" "$VIS_FREQ_SCRIPT" \
  --input "$INPUT_FREQ_CSV" \
  --out-dir "$OUT_FREQ_DIR"

"$R_BIN" "$VIS_MAF_SCRIPT" \
  --input "$INPUT_MAF_CSV" \
  --out-dir "$OUT_MAF_DIR"
