#!/bin/bash

MR_TSV="MR.tsv"
PI_DIR="pop_pi"
OUTPUT_TSV="MR_with_pi.tsv"

# 处理MR.tsv并计算pi值
awk -v pi_dir="$PI_DIR" '
BEGIN {
    OFS = "\t"
}

# 处理表头
NR == 1 {
    print $0, "location", "avg_pi"
    next
}

{
    # 提取地点前缀
    location = $1
    sub(/[0-9]+$/, "", location)
    
    # 只处理每个地点的第一个样本
    if (!seen[location]) {
        seen[location] = 1
        
        # 计算该地点的平均pi
        pi_file = pi_dir "/" location ".windowed.pi"
        avg_pi = "NA"
        
        # 读取pi文件计算平均值
        sum = 0
        count = 0
        while ((getline line < pi_file) > 0) {
            if (line !~ /^CHROM/ && line != "") {
                split(line, fields, "\t")
                if (fields[5] != "") {
                    sum += fields[5]
                    count++
                }
            }
        }
        close(pi_file)
        
        if (count > 0) {
            avg_pi = sum / count
        }
        
        print $0, location, avg_pi
    }
}' "$MR_TSV" > "$OUTPUT_TSV"

echo "处理完成！结果保存在: $OUTPUT_TSV"
