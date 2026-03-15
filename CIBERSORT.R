library(ggplot2)
library(limma)
library(pheatmap)
library(ggsci)
library(dplyr)
lapply(c('clusterProfiler','enrichplot','patchwork'), function(x) {library(x, character.only = T)})
library(org.Hs.eg.db)
library(patchwork)
library(GSEABase)
library(tibble)
library(GEOquery)
library(readxl)
rt <- read_excel("GSE230397_Phases_norm_counts_78_files_.xlsx")
rt <- column_to_rownames(rt, var = "GeneID")
exp=rt[,3:ncol(rt)]
dimnamese = list(rownames(exp),colnames(exp))
rt = matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnamese)
rt=avereps(rt)
GSE="GSE230397"
IA="IA"
IC="IC"
IT="IT"
ENEG="ENEG"
HC="HC"
IAcol="#FE0000"
ICcol="yellow"
ITcol="#FEA400"
ENEGcol="#9F1FEF"
HCcol="blue"
rt = as.matrix(rt)
gse<-getGEO('GSE230397',destdir = '.',AnnotGPL = F,getGPL = F)
pdata <- pData(gse[[1]]) 
pdata$title
pdata$sample <- gsub("[0-99]", "", pdata$title)
pdata$sample
sample = data.frame(sample = pdata$sample, row.names = pdata$description)
rt=rt[,rownames(sample)]
max(rt)
data=rt
any(is.na(rownames(data)))
table(sample$sample)
IAsample = subset(sample, sample %in% c("IA"))
ICsample = subset(sample, sample %in% c("IC"))
ITsample = subset(sample, sample %in% c("IT"))
ENEGsample = subset(sample, sample %in% c("ENEG"))
HCsample = subset(sample, sample %in% c("HC"))
IAData=data[,rownames(IAsample)]
dim(IAData)
ICData=data[,rownames(ICsample)]
dim(ICData)
ITData=data[,rownames(ITsample)]
dim(ITData)
ENEGData=data[,rownames(ENEGsample)]
dim(ENEGData)
HCData=data[,rownames(HCsample)]
dim(HCData)
rt=cbind(IAData,HCData)
IANum=ncol(IAData)
HCNum=ncol(HCData)
#加载表达矩阵和免疫细胞比例矩阵
library(tidyverse)
library(dplyr)
expr <- read.table("expr_for_cibersort.txt", header = TRUE, row.names = 1)
expr_log <- log2(expr + 1)
immune <- read.table("CIBERSORTx_Job283_Results.txt", header = TRUE, row.names = 1,
                     sep = "\t")
head(readLines("CIBERSORTx_Job283_Results.txt"), 3)#查看前3行
has_na <- any(is.na(immune))#检查是否有NA数据
cat("是否存在NA:",has_na, "\n")#输出是否有NA的结果
genes_of_interest <- c("SLC24A4", "CCR5", "IL10RA", "KCNA3")

#确保样本名一致
common_samples <- intersect(colnames(expr_log),rownames(immune))#查看expr_log与immune的交集，存入向量common_sample
expr_subset <- expr_log[genes_of_interest, common_samples]#提取感兴趣的gene与样本
expr_subset <-expr_log[genes_of_interest,]
immune_cells <- immune[common_samples, !(colnames(immune) %in% c("P.value","Correlation","RMSE"))]

#计算相关性矩阵
result_list <- list()#创建空间向量用于后续步骤储存

identical(colnames(expr_subset), common_samples)#检查二者排序顺序是否一致，下同
identical(colnames(expr_subset),rownames(immune_cells))

# 执行循环，对感兴趣的gene与免疫细胞进行相关分析
results_list <- list()

# 检查并筛选出有变化的免疫细胞类型（标准差不为零）
valid_cell_types <- apply(immune_cells, 2, function(x) sd(x, na.rm = TRUE) > 0)
immune_cells_filtered <- immune_cells[, valid_cell_types, drop = FALSE]

cat("过滤后保留的免疫细胞类型:", colnames(immune_cells_filtered), "\n")

for (gene in genes_of_interest) {
  if(!gene %in% rownames(expr_log)) {
    warning(paste("Gene", gene, "not found in expression matrix. Skipping."))
    next
  }
  
  # 提取基因表达数据
  gene_expr <- as.numeric(expr_log[gene, common_samples])
  names(gene_expr) <- common_samples
  
  # 确保样本顺序一致
  if(!all(rownames(immune_cells_filtered) == common_samples)) {
    immune_cells_filtered <- immune_cells_filtered[common_samples, , drop = FALSE]
  }
  
  # 对每个免疫细胞类型计算相关性
  correlations <- numeric()
  p_values <- numeric()
  
  for (cell_type in colnames(immune_cells_filtered)) {
    cell_values <- immune_cells_filtered[, cell_type]
    
    # 检查是否有有效的数据点
    valid_indices <- !is.na(gene_expr) & !is.na(cell_values)
    
    if (sum(valid_indices) >= 3) {  # 至少需要3个数据点计算相关性
      cor_result <- tryCatch({
        cor.test(gene_expr[valid_indices], 
                 cell_values[valid_indices], 
                 method = "spearman",
                 exact = FALSE)
      }, error = function(e) {
        return(NULL)
      })
      
      if (!is.null(cor_result)) {
        correlations <- c(correlations, cor_result$estimate)
        p_values <- c(p_values, cor_result$p.value)
      } else {
        correlations <- c(correlations, NA)
        p_values <- c(p_values, NA)
      }
    } else {
      correlations <- c(correlations, NA)
      p_values <- c(p_values, NA)
    }
  }
  
  # 构建数据框
  cor_df <- data.frame(
    Gene = gene,
    CellType = colnames(immune_cells_filtered),
    Correlation = correlations,
    P.value = p_values,
    stringsAsFactors = FALSE
  )
  
  # 添加FDR校正的p值
  cor_df$FDR <- p.adjust(cor_df$P.value, method = "fdr")
  
  # 存储到列表
  results_list[[gene]] <- cor_df
}

# 合并所有基因的结果
if (length(results_list) > 0) {
  final_cor_df <- do.call(rbind, results_list)
  rownames(final_cor_df) <- NULL
  
  # 按相关性和显著性排序
  final_cor_df <- final_cor_df[order(abs(final_cor_df$Correlation), decreasing = TRUE, na.last = TRUE), ]
  
  # 查看结果
  print(head(final_cor_df, 20))
  
  # 查看显著相关的结果
  significant_cor <- final_cor_df[final_cor_df$FDR < 0.05 & !is.na(final_cor_df$Correlation), ]
  
  if (nrow(significant_cor) > 0) {
    cat("\n显著相关的结果:\n")
    print(significant_cor)
  } else {
    cat("\n没有发现FDR < 0.05的显著相关结果\n")
  }
  
} else {
  cat("没有生成任何相关结果\n")
}


library(dplyr)

result_list <- list()

for (gene in genes_of_interest) {
  if (!gene %in% rownames(expr_log)) {
    next
  }
  
  # 提取基因在 common_samples 中的表达值（保持顺序！）
  gene_expr <- as.numeric(expr_log[gene, common_samples])
  
  # 确保 immune_cells 的行（样本）与 common_samples 顺序一致
  # 假设 immune_cells 的行名是样本ID
  immune_sub <- immune_cells[common_samples, , drop = FALSE]
  
  # 初始化向量
  n_cells <- ncol(immune_sub)
  cors <- numeric(n_cells)
  pvals <- numeric(n_cells)
  
  for (i in seq_len(n_cells)) {
    cell <- immune_sub[, i]
    
    # 检查是否两个向量都有变异
    if (var(cell, na.rm = TRUE) == 0 || var(gene_expr, na.rm = TRUE) == 0) {
      cors[i] <- NA
      pvals[i] <- NA
    } else {
      # 计算相关性和p值
      test_res <- cor.test(cell, gene_expr, method = "spearman", use = "complete.obs")
      cors[i] <- test_res$estimate
      pvals[i] <- test_res$p.value
    }
  }
  
  # 构建结果数据框
  cor_df <- data.frame(
    Gene = gene,
    CellType = colnames(immune_sub),
    Correlation = cors,
    Pvalue = pvals
  ) %>%
    mutate(
      Signif = cut(Pvalue,
                   breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                   labels = c("***", "**", "*", "ns"),  # ✅ 修正拼写：labels
                   right = FALSE
      )
    )
  
  result_list[[gene]] <- cor_df
}

# 合并所有结果（可选）
final_result <- bind_rows(result_list)
library(ggrepel)
library(ggplot2)
library(forcats)
library(patchwork)
library(ggplot2)
library(cowplot)

polt_correlation_with_annotation_3plots <- function(df, gene_name) {
  # 筛选基因并清理 NA
  df_gene <- df %>%
    filter(Gene == gene_name) %>%
    # 移除 Correlation 或 Pvalue 为 NA 的行（避免绘图和图例问题）
    filter(!is.na(Correlation) & !is.na(Pvalue)) %>%
    mutate(CellType = factor(CellType)) %>%
    arrange(Correlation) %>%
    mutate(CellType = fct_reorder(CellType, Correlation, .na_rm = TRUE))
  
  # 如果清理后无数据，报错
  if (nrow(df_gene) == 0) {
    stop("No valid data (non-NA) found for gene: ", gene_name)
  }
  
  # 主图
  p_main <- ggplot(df_gene, aes(x = Correlation, y = CellType)) +
    geom_segment(aes(x = 0, xend = Correlation, yend = CellType),
                 color = "grey30", linewidth = 0.8) +
    geom_point(aes(size = abs(Correlation), color = Pvalue)) +
    scale_color_gradient2(
      low = "red", 
      mid = "skyblue", 
      high = "skyblue", 
      midpoint = 0.3,
      name = "P-value"
    ) +
    scale_size_continuous(range = c(1, 6)) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
    theme_classic(base_size = 13) +
    theme(
      panel.border = element_rect(color = "black", fill = NA),
      axis.title.y = element_blank(),
      plot.margin = margin(5.5, 10, 5.5, 5.5),
      # text = element_text(size = 14, family = "Arial")  # 注释掉 Arial 避免字体警告
      text = element_text(size = 14)
    ) +
    labs(
      title = paste0("Immune Cell Correlation with ", gene_name),
      x = "Spearman Correlation",
      color = "P-value",
      size = "|R|"
    )
  
  # 添加显著性标签（确保 Signif 存在）
  if (!"Signif" %in% names(df_gene)) {
    df_gene$Signif <- ""
  }
  df_gene <- df_gene %>%
    mutate(
      # 生成格式化的P值（保留3位有效数字）
      p_fmt = format.pval(Pvalue, digits = 3),
      # 根据显著性决定星号部分（如果Signif列存在，可提取星号部分）
      # 这里直接根据Pvalue添加星号，保持原有级别：***, **, *
      sig_star = case_when(
        Pvalue < 0.001 ~ "***",
        Pvalue < 0.01  ~ "**",
        Pvalue < 0.05  ~ "*",
        TRUE           ~ ""   # 不显著时不加星号
      ),
      # 拼接标签：R = 0.35, p=0.023** （或p=0.12）
      R_label = paste0("R = ", round(Correlation, 3), 
                       ", p = ", p_fmt, sig_star)
    )
  
  # 注释图
  p_ann <- ggplot(df_gene, aes(y = CellType, x = 1, label = R_label)) +
    geom_text(hjust = 0, size = 3.5) +  # 去掉 family="Arial"
    xlim(1, 3) +
    theme_void() +
    theme(plot.margin = margin(5.5, 5.5, 5.5, 0))
  
  # === 安全提取图例 ===
  g <- ggplotGrob(p_main)
  legend_pos <- which(sapply(g$grobs, function(x) !is.null(x$name) && x$name == "guide-box"))
  
  p_main_no_legend <- p_main + theme(legend.position = "none")
  left_part <- p_main_no_legend + p_ann + plot_layout(widths = c(3, 1.5))
  
  if (length(legend_pos) > 0) {
    legend_grob <- g$grobs[[legend_pos[1]]]
    final_plot <- plot_grid(left_part, legend_grob, ncol = 2, rel_widths = c(4.5, 1))
  } else {
    warning("No legend generated (possibly all P-values are identical or missing).")
    final_plot <- left_part
  }
  
  return(final_plot)
}
polt_correlation_with_annotation_3plots(final_result,"SLC24A4")
polt_correlation_with_annotation_3plots(final_result,"IL10RA")
polt_correlation_with_annotation_3plots(final_result,"KCNA3")
polt_correlation_with_annotation_3plots(final_result,"CCR5")

# 假设 immune_cells 已存在（行名为样本，列为免疫细胞类型）
# 假设 sample 数据框已存在（包含 sample 列分组标签，行名为样本ID）

# 1. 构建 cibersort_result 数据框（保留行名）
cibersort_result <- as.data.frame(immune_cells)

# 2. 添加分组信息
# 确保 sample 数据框的行名与 cibersort_result 的行名一致
group_info <- data.frame(
  sample = sample$sample,
  row.names = rownames(sample)
)
cibersort_result$group <- group_info$sample[match(rownames(cibersort_result), rownames(group_info))]

# 3. 转换为长格式
library(tidyr)
cibersort_data <- cibersort_result %>%
  tibble::rownames_to_column('sample') %>%
  pivot_longer(cols = -c(group, sample), names_to = 'cell', values_to = 'score')

# 4. 绘制堆叠条形图
p1 <- ggplot(cibersort_data, aes(x = sample, y = score, fill = cell)) +
  geom_col(position = 'fill', alpha = 0.7) +
  labs(x = '', y = 'Estimated proportion', fill = 'Cell type') +
  guides(fill = guide_legend(ncol = 1)) +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 15, color = 'black'),
    axis.title = element_text(size = 18, color = 'black'),
    axis.ticks.x = element_blank(),
    legend.title = element_text(size = 18, colour = 'black'),
    legend.text = element_text(size = 12, colour = 'black'),
    legend.key.size = unit(2, 'mm'),
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = 'gray', colour = 'black'),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = NA, color = NA)
  ) +
  facet_grid(. ~ group, scales = 'free_x', space = 'free_x')  # 按分组分面，x轴自由缩放

print(p1)


# 假设我们要比较 IA 和 HC
group1 <- "IA"
group2 <- "HC"

# 从 cibersort_data 中筛选出这两个组
cibersort_sub <- cibersort_data %>% filter(group %in% c(group1, group2))

# 进行差异分析
library(dplyr)
library(tidyr)
library(rstatix)
library(ggpubr)
library(ggplot2)
# 检查每个细胞类型在两组中的样本数
# 先计算每个细胞类型在每组中的样本数和变异情况
cell_summary <- cibersort_sub %>%
  group_by(cell, group) %>%
  summarise(
    n = n(),
    sd = sd(score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(cell) %>%
  filter(all(n >= 3) & all(sd > 0, na.rm = TRUE)) %>%  # 确保每组至少3个样本且标准差>0
  pull(cell) %>%
  unique()

# 只保留这些细胞类型
cibersort_filtered <- cibersort_sub %>%
  filter(cell %in% cell_summary)

# 然后对过滤后的数据进行 wilcox_test
stat_result <- cibersort_filtered %>%
  group_by(cell) %>%
  wilcox_test(score ~ group, p.adjust.method = "BH") %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")
stat_result <- cibersort_sub %>%
  group_by(cell) %>%
  wilcox_test(score ~ group, p.adjust.method = "BH") %>%
  add_significance("p")  # 可选，可以自动生成显著性标记

# 或者按照模板手动生成 p.label
stat_result <- stat_result %>%
  mutate(
    p = signif(p, 3),
    p.label = case_when(
      p < 0.0001 ~ "****",
      p < 0.001  ~ "***",
      p < 0.01   ~ "**",
      p < 0.05   ~ "*",
      TRUE       ~ "ns"
    )
  )

# 计算差异方向
change_all <- cibersort_sub %>%
  group_by(cell) %>%
  summarise(
    case_median = median(score[group == group1]),
    control_median = median(score[group == group2]),
    signif = ifelse(case_median > control_median, "sig_high", "sig_low")
  ) %>%
  mutate(
    signif = ifelse(stat_result$p.label[match(cell, stat_result$cell)] == "ns",
                    "not significant", signif)
  )

cibersort_sub$change <- change_all$signif[match(cibersort_sub$cell, change_all$cell)]

# 排序细胞类型
cibersort_sub <- cibersort_sub %>% arrange(cell)
cibersort_sub$cell <- factor(cibersort_sub$cell, levels = unique(cibersort_sub$cell))

# 确保 stat_result 有 y.position 列（可以手动计算最大值的1.1倍）
max_score <- max(cibersort_sub$score, na.rm = TRUE)
stat_result <- stat_result %>%
  mutate(y.position = max_score * 1.1)

# 绘制箱线图
p2 <- ggplot(cibersort_sub, aes(x = cell, y = score, fill = group)) +
  geom_boxplot() +
  scale_fill_manual(values = setNames(c("#DA635D", "#4E4E56"), c(group1, group2))) +
  stat_pvalue_manual(
    stat_result,
    x = "cell",
    y.position = "y.position",
    size = 4.5,
    color = "red",
    label = "p.label"
  ) +
  labs(x = "", y = "Estimated Proportion", fill = "Group") +
  theme_minimal() +
  theme(
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12, color = "black"),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 15),
    legend.position = 'top',
    legend.title = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )
print(p2)

# 加载必要的包
library(ggplot2)
library(ggpubr)
BiocManager::install("ggExtra")
library(ggExtra)

# 定义要分析的基因和细胞类型
gene_of_interest <- "SLC24A4"
cell_types <- c("Macrophages.M1", "Macrophages.M2")

# 确保样本顺序一致
common_samples <- intersect(colnames(expr_log), rownames(immune_cells))
expr_log <- expr_log[, common_samples, drop = FALSE]
immune_cells <- immune_cells[common_samples, , drop = FALSE]

# 提取基因表达值
gene_expr <- as.numeric(expr_log[gene_of_interest, ])

# 循环生成散点图
for (cell in cell_types) {
  # 提取细胞丰度
  cell_frac <- immune_cells[, cell]
  
  # 构建数据框
  df <- data.frame(
    Gene = gene_expr,
    Cell = cell_frac,
    stringsAsFactors = FALSE
  )
  
  # 计算Spearman相关性（用于手动标注，stat_cor会自动计算）
  cor_test <- cor.test(gene_expr, cell_frac, method = "spearman")
  rho <- round(cor_test$estimate, 3)
  p_val <- format(cor_test$p.value, scientific = TRUE, digits = 3)
  
  # 绘制基础散点图
  p <- ggplot(df, aes(x = Gene, y = Cell)) +
    geom_point(color = "#2E86AB", size = 2, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, color = "#A23B72", fill = "#F0E2A3") +
    labs(
      x = paste0(gene_of_interest, " expression (log2)"),
      y = paste0(cell, " fraction"),
      title = paste0(gene_of_interest, " vs ", cell)
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.minor = element_blank()
    ) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top")
  
  # 添加边际密度图
  p_marginal <- ggMarginal(p, type = "density", 
                           xparams = list(fill = "#F37748", alpha = 0.5),
                           yparams = list(fill = "#4A9AA5", alpha = 0.5))
  
  # 显示图形
  print(p_marginal)
  
  # 保存图形（可选）
  ggsave(filename = paste0(gene_of_interest, "_vs_", cell, ".pdf"), 
         plot = p_marginal, width = 6, height = 5, dpi = 300)
}
# 加载必要的包
library(ggplot2)
library(ggpubr)
library(ggExtra)

# 定义基因和细胞类型
gene_of_interest <- "SLC24A4"
cell_types <- c("Macrophages.M1", "Macrophages.M2")

# 确保样本顺序一致
common_samples <- intersect(colnames(expr_log), rownames(immune_cells))
expr_log <- expr_log[, common_samples, drop = FALSE]
immune_cells <- immune_cells[common_samples, , drop = FALSE]

# 提取基因表达值
gene_expr <- as.numeric(expr_log[gene_of_interest, ])

# 定义一个函数，生成带边际密度的图
create_scatter_with_marginal <- function(cell_type) {
  df <- data.frame(Gene = gene_expr, Cell = immune_cells[, cell_type])
  p <- ggplot(df, aes(x = Gene, y = Cell)) +
    geom_point(color = "#2E86AB", size = 2, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, color = "#A23B72", fill = "#F0E2A3") +
    labs(x = paste0(gene_of_interest, " expression (log2)"),
         y = paste0(cell_type, " fraction")) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank()) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top")
  
  p_marginal <- ggMarginal(p, type = "density",
                           xparams = list(fill = "#F37748", alpha = 0.5),
                           yparams = list(fill = "#4A9AA5", alpha = 0.5))
  return(p_marginal)
}

# 生成 p1（M1）和 p2（M2）
p1 <- create_scatter_with_marginal("Macrophages.M1")
p2 <- create_scatter_with_marginal("Macrophages.M2")

# 分别保存（因为 ggMarginal 对象无法直接用 patchwork 组合）
ggsave("D://GB//SLC24A4_vs_M1_w_marginal_1.pdf", plot = p1, width = 6, height = 5, dpi = 300)
ggsave("D://GB//SLC24A4_vs_M2_w_marginal.pdf", plot = p2, width = 6, height = 5, dpi = 300)

# 如果需要并排显示，可以使用 cowplot 的 plot_grid，但可能需先转换为 ggplot 对象（复杂），建议直接保存为两个文件，然后在论文中并排放置。