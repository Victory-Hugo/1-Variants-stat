#!/bin/bash


CONF_FILE="/mnt/f/OneDrive/文档（科研）/脚本/Download/1-Variants-stat/conf/1-run-pipe.conf"

if [[ ! -f "$CONF_FILE" ]]; then
    echo "配置文件不存在: $CONF_FILE" >&2
    exit 1
fi

# 加载配置变量
# shellcheck disable=SC1090
source "$CONF_FILE"
mkdir -p "$OUTPUT_DIR"
# 定义处理单个样本文件的函数
process_file() {
    SAMPLE_FILE="$1"
    BASENAME=$(basename "$SAMPLE_FILE" .txt)
    OUTPUT_VCF="${OUTPUT_DIR%/}/${BASENAME}.vcf.gz"

    echo "正在处理样本文件: $SAMPLE_FILE"

    # 使用 bcftools 提取 VCF 子集
    bcftools view \
        --force-samples \
        --threads "$BCFTOOLS_THREADS" \
        --samples-file "$SAMPLE_FILE" \
        -Oz \
        "$VCF_FILE" \
        -o "$OUTPUT_VCF"

    # 为生成的 VCF 文件建立索引
    bcftools index "$OUTPUT_VCF"
}

# 导出函数和变量，以便 GNU parallel 在子进程中可以访问
export -f process_file
export INPUT_DIR
export OUTPUT_DIR
export VCF_FILE

# 使用 GNU parallel 并行处理所有 .txt 文件，-j 9 表示同时最多运行 9 个任务
parallel -j "$PARALLEL_JOBS" process_file {} ::: "$INPUT_DIR"/*.txt

echo "全部文件处理完毕！"
