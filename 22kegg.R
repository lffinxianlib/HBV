library(clusterProfiler)
library(org.Hs.eg.db)
disease <- read.table("G:/github/GSE230397/disease.txt", quote="\"", comment.char="")
candidate_22 = disease$V1
gene_df <- bitr(candidate_22, 
                fromType = "SYMBOL",
                toType = c("ENTREZID", "ENSEMBL"),
                OrgDb = org.Hs.eg.db)

# 提取ENTREZID向量
entrez_ids <- gene_df$ENTREZID
library(DOSE)   # 用于DO分析
dgn_enrich <- enrichDGN(gene = entrez_ids, pvalueCutoff = 0.05, readable = TRUE)
do_enrich <- enrichDO(gene = entrez_ids,
                      pvalueCutoff = 0.05,
                      pAdjustMethod = "BH",
                      minGSSize = 5,
                      maxGSSize = 500,
                      readable = TRUE)   # readable = TRUE将ENTREZID转回SYMBOL

# 条形图
p_do_bar <- barplot(do_enrich, 
                    showCategory = 10, 
                    title = "Disease Ontology Enrichment (Top10)",
                    font.size = 12)

ggsave("Figure_S5A_DO_barplot.pdf", p_do_bar, width = 8, height = 6)

p_do_cnet <- cnetplot(do_enrich, 
                      showCategory = 5)         # 没有logFC信息，可不提供

ggsave("Figure_S5B_DO_cnetplot.pdf", p_do_cnet, width = 10, height = 8)

# GO BP
ego_bp <- enrichGO(gene = entrez_ids,
                   OrgDb = org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

# GO CC
ego_cc <- enrichGO(gene = entrez_ids,
                   OrgDb = org.Hs.eg.db,
                   ont = "CC",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

# GO MF
ego_mf <- enrichGO(gene = entrez_ids,
                   OrgDb = org.Hs.eg.db,
                   ont = "MF",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

library(patchwork)

p_bp <- dotplot(ego_bp, showCategory = 5) + ggtitle("Biological Process")
p_cc <- dotplot(ego_cc, showCategory = 5) + ggtitle("Cellular Component")
p_mf <- dotplot(ego_mf, showCategory = 5) + ggtitle("Molecular Function")

# 拼图
p_go_combined <- (p_bp | p_cc | p_mf) + 
  plot_annotation(title = "GO Enrichment of 22 Candidate Genes")

ggsave("Figure_S5C_GO_dotplot.pdf", p_go_combined, width = 15, height = 6)

kk <- enrichKEGG(gene = entrez_ids,
                 organism = "hsa",
                 pvalueCutoff = 0.5,
                 pAdjustMethod = "BH",
                 minGSSize = 5,
                 maxGSSize = 500,
                 use_internal_data = FALSE,
                 readable = TRUE)

p_kegg_dot <- dotplot(kk, showCategory = 10, 
                      title = "KEGG Pathway Enrichment (Top10)")

ggsave("Figure_S6A_KEGG_dotplot.pdf", p_kegg_dot, width = 8, height = 6)

p_kegg_cnet <- cnetplot(kk, 
                        showCategory = 5)   # 没有logFC可不填

ggsave("Figure_S6B_KEGG_cnetplot.pdf", p_kegg_cnet, width = 10, height = 8)

p_kegg_emap <- emapplot(pairwise_termsim(kk), showCategory = 10)
ggsave("Figure_S6B_KEGG_emapplot.pdf", p_kegg_emap, width = 10, height = 8)

kk@result
# --- KEGG 分析优化版 ---
# 确保 kk 存在且非空
if (!exists("kk") || is.null(kk) || nrow(kk@result) == 0) {
  stop("KEGG富集结果为空，请检查基因列表或调整阈值")
}

# ================= Figure S6A: 气泡图 =================
library(dplyr)
library(ggplot2)

# 准备绘图数据
kegg_plotdata <- kk@result[, c("Description", "Count", "GeneRatio", "pvalue", "ID")]
kegg_plotdata <- kegg_plotdata %>%
  arrange(pvalue) %>%           # 按P值升序排序
  slice(1:10) %>%               # 取前10个最显著通路
  mutate(
    log10P = -log10(pvalue),    # 计算 -log10(P值)
    Description = factor(Description, levels = rev(unique(Description))),
    # 将GeneRatio（如 "10/100"）转换为数值
    GeneRatio_numeric = as.numeric(sapply(strsplit(GeneRatio, "/"), "[", 1)) /
      as.numeric(sapply(strsplit(GeneRatio, "/"), "[", 2))
  )

# 自定义颜色（紫灰色渐变）
custom_colors <- colorRampPalette(c("#E097D1", "#CE8BC3", "#C08DB4", 
                                    "#B389A2", "#9F8B9C"))(100)

kegg_dotplot <- ggplot(kegg_plotdata, aes(x = Description, y = GeneRatio_numeric)) +
  coord_flip() +
  geom_point(
    aes(size = Count, color = log10P),
    shape = 16
  ) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_gradientn(
    colors = custom_colors,
    name = expression(-log[10](pvalue))
  ) +
  labs(x = NULL, y = "Gene Ratio", size = "Count") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12)
  )

# 保存 Figure S6A
ggsave("Figure_S6A_KEGG_bubble.pdf", kegg_dotplot, width = 12, height = 8)
ggsave("Figure_S6A_KEGG_bubble.png", kegg_dotplot, width = 12, height = 8, dpi = 300)

# ================= Figure S6B: 网络图 =================
library(enrichplot)

# 生成基因-通路网络图（显示前10个通路）
p_kegg_cnet <- cnetplot(kegg_plotdata)          # 无表达变化信息

# 保存 Figure S6B
ggsave("Figure_S6B_KEGG_network.pdf", p_kegg_cnet, width = 12, height = 10)
ggsave("Figure_S6B_KEGG_network.png", p_kegg_cnet, width = 12, height = 10, dpi = 300)
install.packages('aPEAR')

library(aPEAR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)
library(ggplot2)
library(cols4all)

# 假设你已有原始的 gene_df（包含 SYMBOL 和 ENTREZID）
# 注意：gene_df 可能有重复（一个 SYMBOL 对应多个 ENSEMBL），但我们只关心 SYMBOL -> ENTREZID 映射

# 构建唯一映射（ENTREZID -> SYMBOL）
# 注意：一个 ENTREZID 只对应一个 SYMBOL，所以可以去重
entrez2symbol <- unique(gene_df[, c("ENTREZID", "SYMBOL")])
entrez2symbol$ENTREZID <- as.character(entrez2symbol$ENTREZID)

# 将 kk@result$geneID（如 "6891/3119/3718"）拆开，转 SYMBOL，再合并
convert_geneID_to_symbol <- function(geneid_str, map_df) {
  if (is.na(geneid_str)) return(NA)
  ids <- unlist(strsplit(geneid_str, "/"))
  symbols <- map_df$SYMBOL[match(ids, map_df$ENTREZID)]
  # 移除 NA（如果某些 ID 无法映射）
  symbols <- symbols[!is.na(symbols)]
  if (length(symbols) == 0) return(NA)
  return(paste(symbols, collapse = "/"))
}

# 应用转换
kk_manual <- kk
kk_manual@result$geneID <- sapply(kk_manual@result$geneID, convert_geneID_to_symbol, map_df = entrez2symbol)

# 然后再按 pvalue 排序取前10
res2 <- kk_manual@result %>%
  filter(!is.na(pvalue)) %>%
  arrange(pvalue) %>%
  head(10)

kk_top_manual <- kk_manual
kk_top_manual@result <- res2

p_kegg_cnet2 <- cnetplot(kk_top_manual, showCategory = 10, foldChange = NULL)

# 按 pvalue 升序排序，取前10
library(dplyr)

# 提取结果表
res <- kk_manual@result

# 按 pvalue 排序，取前10（注意：有些行可能 pvalue 为 NA，需过滤）
res_top10 <- res %>%
  filter(!is.na(pvalue)) %>%
  arrange(pvalue) %>%
  head(10)

# 更新 enrichResult 对象的 @result 槽
kk_top_pval <- kk
kk_top_pval@result <- res_top10

# 现在用这个新对象画图
p_kegg_cnet <- cnetplot(kk_top_pval, 
                        showCategory = nrow(res_top10),  # 或直接写 10
                        foldChange = NULL)

# 可选：美化
p_kegg_cnet <- p_kegg_cnet +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10)
  )

ggsave("Figure_S6B_KEGG_cnet_by_pvalue.pdf", p_kegg_cnet, width = 12, height = 8)

head(kk_top_pval@result)
head(gene_df)
