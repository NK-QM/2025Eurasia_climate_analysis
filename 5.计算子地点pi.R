#!/bin/bash

#拆分sample.txt到子集
# 直接根据前缀分组并写入文件
awk '{
    prefix = substr($1, 1, length($1)-1);
    print $1 >> (prefix ".txt")
}' sample.txt
# 创建pop文件夹
mkdir -p pop

# 移动所有按地点分组的文件到pop文件夹）
for file in *.txt; do
    if [ "$file" != "sample.txt" ]; then
        mv "$file" pop/
    fi
done



# 输入文件路径
VCF_FILE="/mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/vcf/MR_non_climate_snps.vcf"
POP_DIR="pop"
OUTPUT_DIR="pop_pi"

# 创建输出目录
mkdir -p "$OUTPUT_DIR"

# 检查VCF文件是否存在
if [ ! -f "$VCF_FILE" ]; then
    echo "错误: VCF文件不存在: $VCF_FILE"
    exit 1
fi

# 检查pop文件夹是否存在
if [ ! -d "$POP_DIR" ]; then
    echo "错误: pop文件夹不存在: $POP_DIR"
    exit 1
fi

# 遍历pop文件夹中的所有txt文件
echo "开始批量计算pi值..."
for pop_file in "$POP_DIR"/*.txt; do
    # 获取文件名（不含路径和扩展名）
    pop_name=$(basename "$pop_file" .txt)
    
    # 输出文件路径
    output_file="$OUTPUT_DIR/${pop_name}.windowed.pi"
    
    echo "正在处理: $pop_name"
    
    # 运行vcftools计算pi值
    vcftools --vcf "$VCF_FILE" \
             --keep "$pop_file" \
             --window-pi 50000 \
             --window-pi-step 50000 \
             --out "$OUTPUT_DIR/$pop_name"
    
    # 检查是否成功
    if [ $? -eq 0 ]; then
        echo "✓ 完成: $pop_name"
    else
        echo "✗ 失败: $pop_name"
    fi
done

echo "所有计算完成！结果保存在: $OUTPUT_DIR"
echo "生成的文件列表:"
ls -l "$OUTPUT_DIR"/*.windowed.pi
