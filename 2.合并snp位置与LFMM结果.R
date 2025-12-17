#这之前要用vcftools，bcftools等工具从lfmm分析用的原始vcf文件中导出snp位置信息all_snps.txt
#第一列为染色体，第二列为snp在染色体上的位置
#注意全局替换bio20为对应的环境因子
#通过搜索mean_pvalue,将所有mean_pvalue文件负值到all_snp.txt所在文件夹下，运行该脚本
#最终会输出combined_mean_pvalues_AP_bio20.tsv，里面首字母大写的Position是snp真实位置

library(gtools)
library(tidyverse)
library(data.table)

# ----------------------------
# 步骤1：安全读取SNP位置数据
# ----------------------------
snp_positions <- tryCatch(
  {
    fread("all_snps.txt", sep = "\t", 
          col.names = c("Chr", "Position")) %>%
      group_by(Chr) %>%
      nest(Positions = Position) %>%
      deframe()
  },
  error = function(e) {
    stop(paste("读取all_snps.txt失败:", e$message))
  }
)

# ----------------------------
# 步骤3：安全获取并验证输入文件
#注意全局替换bio20为对应的环境因子
# ----------------------------
input_files <- list.files(pattern = "mean_pvalues_AP_Chr\\d{2}_bio20\\.csv", 
                         full.names = TRUE) %>%
  str_subset("Chr\\d{2}")  # 严格匹配两位数字编号

if (length(input_files) == 0) {
  stop("找不到符合要求的CSV文件，请检查：\n1. 文件命名格式是否正确\n2. 是否在正确的工作目录")
}

# 自然排序实现（无需外部包）
file_order <- input_files %>%
  str_extract("Chr\\d{2}") %>%
  str_remove("Chr") %>%
  as.numeric() %>%
  order()

sorted_files <- input_files[file_order]

# ----------------------------
# 步骤4：强化数据处理流程
# ----------------------------
process_safe <- function(file_list) {
  # 获取首个文件的列名
  col_names <- tryCatch(
    {
      names(fread(file_list[1], nrows = 0))
    },
    error = function(e) {
      stop(paste("读取首个文件失败:", file_list[1], "\n错误信息:", e$message))
    }
  )
  
  # 处理每个文件
  map_dfr(file_list, function(.x) {
    # 提取染色体编号
    chr <- str_extract(.x, "Chr\\d{2}")
    if (is.na(chr)) {
      stop(paste("文件名格式错误，无法提取染色体编号:", .x))
    }
    
    # 读取数据文件
    df <- tryCatch(
      {
        fread(.x, 
             skip = ifelse(.x == file_list[1], 0, 1), 
             col.names = col_names,
             showProgress = FALSE)
      },
      error = function(e) {
        stop(paste("读取文件失败:", .x, "\n错误信息:", e$message))
      }
    )
    
    # 验证数据完整性
    if (nrow(df) == 0) {
      warning(paste("空文件跳过:", .x))
      return(NULL)
    }
    
    # 添加染色体列
    df[, Chr := chr]
    
    # 添加位置信息
    if (!chr %in% names(snp_positions)) {
      warning(paste("染色体", chr, "缺少位置信息，已填充NA"))
      df[, Position := NA_integer_]
    } else {
      positions <- snp_positions[[chr]]$Position
      if (length(positions) != nrow(df)) {
        stop(paste("染色体", chr, "位置数量不匹配，文件行数:", nrow(df), "位置数量:", length(positions)))
      }
      df[, Position := positions]
    }
    
    # 调整列顺序
    setcolorder(df, c("Chr", col_names, "Position"))
    df
  })
}

# ----------------------------
# 步骤5：执行处理并保存结果
# ----------------------------
tryCatch(
  {
    combined_data <- process_safe(sorted_files)
    fwrite(combined_data, 
           "combined_mean_pvalues_AP_bio20.tsv",
           sep = "\t",
           na = "NA",
           quote = FALSE)
    message("\n处理成功完成！输出文件: combined_mean_pvalues_AP_bio20.tsv")
  },
  error = function(e) {
    message("\n处理过程中发生错误:")
    message(e$message)
    message("\n建议检查：")
    message("1. 所有CSV文件结构是否一致")
    message("2. 染色体编号是否匹配（CSV文件与SNP文件）")
    message("3. 文件行数是否与位置数量一致")
  }
)
