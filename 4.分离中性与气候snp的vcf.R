# 提取降水相关SNP位置（格式：第一列染色体 第三列位置）
awk 'NR>1 {print $1 "\t" $3}' /mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/LFMM/Prec/LFMM/MR_Prec_LFMM_FDR_top1pct.tsv > prec_snps.txt

# 提取温度相关SNP位置（格式：染色体 位置）
awk 'NR>1 {print $1 "\t" $3}' /mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/LFMM/Temp/LFMM/MR_Temp_LFMM_FDR_top1pct.tsv > temp_snps.txt

# 合并并去重，方便最后剔除
cat prec_snps.txt temp_snps.txt | sort -k1,1 -k2,2n | uniq > climate_snps.txt

# 提取降水相关SNP的VCF
bcftools view -T prec_snps.txt /mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/LD_removed/MR_LD_removed_final.vcf -o MR_prec_snps.vcf

# 提取温度相关SNP的VCF
bcftools view -T temp_snps.txt /mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/LD_removed/MR_LD_removed_final.vcf -o MR_temp_snps.vcf

# 提取非气候相关SNP的VCF（剔除所有气候相关位点）
bcftools view -T ^climate_snps.txt /mnt/d5731a35-8673-40fa-a538-205b43936368/QM/MR/LD_removed/MR_LD_removed_final.vcf -o MR_non_climate_snps.vcf
