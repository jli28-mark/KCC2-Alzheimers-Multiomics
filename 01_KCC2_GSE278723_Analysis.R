# ============================================================
# KCC2 (SLC12A5) 与阿尔兹海默症海马体转录组分析
# 数据集：GSE278723
# 分析：DESeq2 差异表达 + NKCC1/KCC2 E/I 比值
# ============================================================

# ------------------------------------------------------------
# 0. 安装并加载所需包
# ------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

bioc_pkgs <- c("DESeq2", "apeglm")
cran_pkgs <- c("dplyr", "tidyr", "stringr", "tibble",
               "ggplot2", "ggrepel", "ggpubr",
               "pheatmap", "RColorBrewer",
               "writexl", "scales")

for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p)
  library(p, character.only = TRUE)
}
for (p in cran_pkgs) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p); library(p, character.only = TRUE)
  }
}

# ------------------------------------------------------------
# 1. 路径设置
# ------------------------------------------------------------
data_dir <- "D:/My Desktop/KCC2/1.Transcriptomic/1.GSE278723"
setwd(data_dir)

# ------------------------------------------------------------
# 2. 读取原始数据
# ------------------------------------------------------------

## 2a. Count 矩阵
counts_raw <- read.table(
  "GSE278723_Counts.txt",
  header = TRUE, row.names = 1,
  sep = "\t", check.names = FALSE
)
cat("原始矩阵维度 (基因 × 样本):", dim(counts_raw), "\n")

## 2b. 修正打字错误：451 -> 45
colnames(counts_raw) <- gsub("^451\\.", "45.", colnames(counts_raw))

## 2c. 确认目标基因存在
cat("KCC2  (SLC12A5) 存在:", "SLC12A5" %in% rownames(counts_raw), "\n")
cat("NKCC1 (SLC12A2) 存在:", "SLC12A2" %in% rownames(counts_raw), "\n")

## 2d. Series Matrix 分组信息
meta_raw <- read.table(
  "Series_Matrix.txt",
  header = TRUE, sep = "\t",
  stringsAsFactors = FALSE
)
cat("元数据行数:", nrow(meta_raw), "\n")

# ------------------------------------------------------------
# 3. 构建样本元数据
# ------------------------------------------------------------

## 3a. 从 count 矩阵列名解析供体 ID 和亚区
##     列名格式：[供体编号].[亚区]，例如 35.CA1、01.NX
sample_info <- data.frame(
  count_col = colnames(counts_raw),
  stringsAsFactors = FALSE
) %>%
  mutate(
    donor_raw   = sub("\\.(CA[1-4]|NX)$", "", count_col),
    subfield_raw = sub("^[^.]+\\.", "", count_col),
    # 统一内嗅皮层命名：NX（中文拼音缩写）-> EC
    subfield     = ifelse(subfield_raw == "NX", "EC", subfield_raw),
    # 去除前导零，便于与 Series Matrix 匹配
    donor_id_num = as.character(as.integer(donor_raw))
  )

## 3b. 从 Series Matrix 提取供体分组
##     Sample_title 格式：01CA1 / 35EC
meta_clean <- meta_raw %>%
  mutate(
    # 去掉亚区后缀，提取供体编号
    donor_id_num = as.character(
      as.integer(sub("(CA[1-4]|EC)$", "", Sample_title))
    ),
    subfield = trimws(Brain),
    group    = gsub("group: ", "", trimws(characteristics))
  ) %>%
  select(donor_id_num, subfield, group) %>%
  distinct()

## 3c. 合并元数据
sample_info <- sample_info %>%
  left_join(meta_clean,
            by = c("donor_id_num" = "donor_id_num",
                   "subfield"     = "subfield"))

## 3d. 检查未匹配样本
n_unmatched <- sum(is.na(sample_info$group))
if (n_unmatched > 0) {
  cat("\n警告：以下样本未能匹配分组信息，请检查:\n")
  print(sample_info[is.na(sample_info$group), ])
  stop("存在未匹配样本，请排查后重新运行")
} else {
  cat("所有样本匹配成功\n")
}

## 3e. 重命名 AD+CAA -> ADpCAA（避免 DESeq2 contrast 中的 + 号问题）
sample_info$group <- gsub("AD\\+CAA", "ADpCAA", sample_info$group)

## 3f. 设置因子水平（NC 为参考组）
sample_info$group <- factor(
  sample_info$group,
  levels = c("NC", "AD", "CAA", "ADpCAA")
)
sample_info$subfield <- factor(
  sample_info$subfield,
  levels = c("CA1", "CA2", "CA3", "CA4", "EC")
)
sample_info$donor_id <- factor(sample_info$donor_id_num)

rownames(sample_info) <- sample_info$count_col

## 确保 count 矩阵列顺序与元数据行顺序一致
stopifnot(all(colnames(counts_raw) == rownames(sample_info)))

cat("\n各分组供体数:\n")
donor_group_tbl <- unique(sample_info[, c("donor_id_num", "group")])
print(table(donor_group_tbl$group))

cat("\n各分组 × 亚区样本数:\n")
print(table(sample_info$group, sample_info$subfield))

# ------------------------------------------------------------
# 4. 过滤低表达基因
# ------------------------------------------------------------
# 策略：至少在 10 个样本中 count >= 5
keep        <- rowSums(counts_raw >= 5) >= 10
counts_filt <- counts_raw[keep, ]
cat("\n过滤前基因数:", nrow(counts_raw), "\n")
cat("过滤后基因数:", nrow(counts_filt), "\n")
cat("KCC2  保留:", "SLC12A5" %in% rownames(counts_filt), "\n")
cat("NKCC1 保留:", "SLC12A2" %in% rownames(counts_filt), "\n")

# ------------------------------------------------------------
# 5. 全局 DESeq2 分析
#    设计：~ subfield + group
#    说明：每个供体只属于一个分组（供体嵌套于分组内），
#          故不能将 donor_id 加入设计矩阵。
#          用 subfield 控制亚区差异，group 检验疾病效应。
# ------------------------------------------------------------
dds_global <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData   = sample_info,
  design    = ~ subfield + group
)
dds_global <- DESeq(dds_global, parallel = FALSE)
cat("\n全局 DESeq2 完成\n")

## VST 标准化（用于可视化和比值计算）
vst_global <- vst(dds_global, blind = FALSE)
vst_mat    <- assay(vst_global)

# ------------------------------------------------------------
# 6. 五组对比 —— 全局（所有亚区合并）
# ------------------------------------------------------------
contrasts_list <- list(
  "AD_vs_NC"      = c("group", "AD",      "NC"),
  "CAA_vs_NC"     = c("group", "CAA",     "NC"),
  "ADpCAA_vs_NC"  = c("group", "ADpCAA",  "NC"),
  "ADpCAA_vs_AD"  = c("group", "ADpCAA",  "AD"),
  "ADpCAA_vs_CAA" = c("group", "ADpCAA",  "CAA")
)

## 提取 KCC2 和 NKCC1 的全局结果
global_results <- lapply(names(contrasts_list), function(cname) {
  res <- results(dds_global,
                 contrast = contrasts_list[[cname]],
                 alpha    = 0.05)
  data.frame(
    contrast    = cname,
    gene        = c("SLC12A5", "SLC12A2"),
    baseMean    = c(res["SLC12A5", "baseMean"],
                    res["SLC12A2", "baseMean"]),
    log2FC      = c(res["SLC12A5", "log2FoldChange"],
                    res["SLC12A2", "log2FoldChange"]),
    lfcSE       = c(res["SLC12A5", "lfcSE"],
                    res["SLC12A2", "lfcSE"]),
    pvalue      = c(res["SLC12A5", "pvalue"],
                    res["SLC12A2", "pvalue"]),
    padj        = c(res["SLC12A5", "padj"],
                    res["SLC12A2", "padj"]),
    significant = c(
      !is.na(res["SLC12A5", "padj"]) & res["SLC12A5", "padj"] < 0.05,
      !is.na(res["SLC12A2", "padj"]) & res["SLC12A2", "padj"] < 0.05
    )
  )
})
global_df <- do.call(rbind, global_results)

cat("\n=== KCC2 & NKCC1 全局差异分析结果 ===\n")
print(global_df)

# ------------------------------------------------------------
# 7. 按亚区分别分析（核心分析）
#    每个亚区内每个供体只有 1 个样本，设计：~ group
# ------------------------------------------------------------
subfields <- c("CA1", "CA2", "CA3", "CA4", "EC")

## 主要对比：AD vs NC；补充对比：CAA vs NC
subfield_contrasts <- list(
  "AD_vs_NC"  = c("NC", "AD"),
  "CAA_vs_NC" = c("NC", "CAA")
)

subfield_results <- list()

for (sf in subfields) {
  for (cname in names(subfield_contrasts)) {
    
    grps <- subfield_contrasts[[cname]]
    
    idx        <- sample_info$subfield == sf &
                  sample_info$group %in% grps
    sub_counts <- counts_filt[, idx]
    sub_meta   <- droplevels(sample_info[idx, ])
    sub_meta$group <- factor(sub_meta$group, levels = grps)
    
    n_case <- sum(sub_meta$group == grps[2])
    n_ctrl <- sum(sub_meta$group == grps[1])
    
    if (n_case < 3 || n_ctrl < 3) {
      cat(sf, cname, ": 样本量不足 (n =", n_case, "vs", n_ctrl, ")，跳过\n")
      next
    }
    
    tryCatch({
      dds_sf <- DESeqDataSetFromMatrix(
        countData = sub_counts,
        colData   = sub_meta,
        design    = ~ group
      )
      dds_sf <- DESeq(dds_sf, quiet = TRUE)
      
      res_sf <- results(dds_sf,
                        contrast = c("group", grps[2], grps[1]),
                        alpha    = 0.05)
      
      key <- paste(sf, cname, sep = "_")
      subfield_results[[key]] <- data.frame(
        subfield    = sf,
        contrast    = cname,
        gene        = c("SLC12A5", "SLC12A2"),
        log2FC      = c(res_sf["SLC12A5", "log2FoldChange"],
                        res_sf["SLC12A2", "log2FoldChange"]),
        lfcSE       = c(res_sf["SLC12A5", "lfcSE"],
                        res_sf["SLC12A2", "lfcSE"]),
        pvalue      = c(res_sf["SLC12A5", "pvalue"],
                        res_sf["SLC12A2", "pvalue"]),
        padj        = c(res_sf["SLC12A5", "padj"],
                        res_sf["SLC12A2", "padj"]),
        n_disease   = n_case,
        n_control   = n_ctrl,
        significant = c(
          !is.na(res_sf["SLC12A5", "padj"]) &
            res_sf["SLC12A5", "padj"] < 0.05,
          !is.na(res_sf["SLC12A2", "padj"]) &
            res_sf["SLC12A2", "padj"] < 0.05
        )
      )
      cat(sf, cname, ": 完成 (n =", n_case, "vs", n_ctrl, ")\n")
      
    }, error = function(e) {
      cat(sf, cname, ": 错误 -", conditionMessage(e), "\n")
    })
  }
}

subfield_df <- do.call(rbind, subfield_results)
cat("\n=== KCC2 & NKCC1 亚区分析结果 ===\n")
print(subfield_df)

# ------------------------------------------------------------
# 8. NKCC1/KCC2 比值分析（E/I 平衡指标）
# ------------------------------------------------------------
## 使用 VST 标准化值
sample_info$KCC2_vst  <- as.numeric(vst_mat["SLC12A5", ])
sample_info$NKCC1_vst <- as.numeric(vst_mat["SLC12A2", ])
sample_info$EI_ratio  <- sample_info$NKCC1_vst / sample_info$KCC2_vst

## 按亚区比较 NC vs AD（Wilcoxon，BH 校正）
ratio_summary <- sample_info %>%
  filter(group %in% c("NC", "AD")) %>%
  group_by(subfield) %>%
  summarise(
    mean_NC     = mean(EI_ratio[group == "NC"], na.rm = TRUE),
    mean_AD     = mean(EI_ratio[group == "AD"], na.rm = TRUE),
    delta_ratio = mean_AD - mean_NC,
    p_value     = tryCatch(
      wilcox.test(EI_ratio[group == "AD"],
                  EI_ratio[group == "NC"])$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    padj        = p.adjust(p_value, method = "BH"),
    significant = !is.na(padj) & padj < 0.05
  )

cat("\n=== NKCC1/KCC2 比值 (AD vs NC，按亚区) ===\n")
print(ratio_summary)

# ------------------------------------------------------------
# 9. 全基因组差异分析结果（AD vs NC，用于火山图）
# ------------------------------------------------------------
res_AD_NC_full <- as.data.frame(
  results(dds_global,
          contrast = c("group", "AD", "NC"),
          alpha    = 0.05)
) %>%
  tibble::rownames_to_column("gene") %>%
  filter(!is.na(padj)) %>%
  mutate(
    regulation = case_when(
      padj < 0.05 & log2FoldChange >  0.5 ~ "Up in AD",
      padj < 0.05 & log2FoldChange < -0.5 ~ "Down in AD",
      TRUE ~ "NS"
    ),
    label = ifelse(gene %in% c("SLC12A5", "SLC12A2"), gene, NA_character_)
  )

# ------------------------------------------------------------
# 10. 导出结果表格
# ------------------------------------------------------------
writexl::write_xlsx(
  list(
    "Global_KCC2_NKCC1"    = global_df,
    "Subfield_KCC2_NKCC1"  = subfield_df,
    "EI_Ratio_by_Subfield"  = ratio_summary,
    "DEG_AD_vs_NC_full"     = res_AD_NC_full
  ),
  path = "KCC2_analysis_results.xlsx"
)
cat("\n结果表格已保存至 KCC2_analysis_results.xlsx\n")

# ============================================================
# 11. 可视化
# ============================================================

## ---- 图1：KCC2 表达箱线图（AD vs NC，按亚区）----
p1_data <- sample_info %>%
  filter(group %in% c("NC", "AD")) %>%
  mutate(group = factor(group, levels = c("NC", "AD")))

p1 <- ggplot(p1_data,
             aes(x = subfield, y = KCC2_vst, fill = group)) +
  geom_boxplot(outlier.size = 0.8, width = 0.6, alpha = 0.85) +
  scale_fill_manual(values = c("NC" = "#4E9AF1", "AD" = "#E05C5C")) +
  stat_compare_means(
    aes(group = group),
    method   = "wilcox.test",
    label    = "p.signif",
    hide.ns  = FALSE
  ) +
  labs(
    x     = "Hippocampal Subfield",
    y     = "KCC2 (SLC12A5) VST Expression",
    title = "KCC2 Expression: AD vs NC by Subfield",
    fill  = "Group"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("Fig1_KCC2_boxplot_by_subfield.pdf", p1,
       width = 8, height = 5)
cat("图1 已保存\n")

## ---- 图2：KCC2 log2FC 热图（亚区 × 对比）----
heatmap_data <- subfield_df %>%
  filter(gene == "SLC12A5") %>%
  mutate(sig_label = case_when(
    !is.na(padj) & padj < 0.001 ~ "***",
    !is.na(padj) & padj < 0.01  ~ "**",
    !is.na(padj) & padj < 0.05  ~ "*",
    TRUE ~ ""
  ))

heatmap_mat <- heatmap_data %>%
  select(subfield, contrast, log2FC) %>%
  tidyr::pivot_wider(names_from = contrast,
                     values_from = log2FC) %>%
  tibble::column_to_rownames("subfield") %>%
  as.matrix()

sig_mat <- heatmap_data %>%
  select(subfield, contrast, sig_label) %>%
  tidyr::pivot_wider(names_from = contrast,
                     values_from = sig_label) %>%
  tibble::column_to_rownames("subfield") %>%
  as.matrix()

max_val <- max(abs(heatmap_mat), na.rm = TRUE)

pdf("Fig2_KCC2_logFC_heatmap.pdf", width = 7, height = 5)
pheatmap(
  heatmap_mat,
  display_numbers  = sig_mat,
  color            = colorRampPalette(
    c("#4E9AF1", "white", "#E05C5C"))(100),
  breaks           = seq(-max_val, max_val, length.out = 101),
  cluster_rows     = FALSE,
  cluster_cols     = FALSE,
  main             = "KCC2 log2FC by Subfield and Contrast\n(* p<0.05, ** p<0.01, *** p<0.001)",
  fontsize         = 11,
  fontsize_number  = 12,
  na_col           = "grey90"
)
dev.off()
cat("图2 已保存\n")

## ---- 图3：NKCC1/KCC2 比值变化柱状图（E/I 平衡）----
p3 <- ggplot(ratio_summary,
             aes(x = subfield, y = delta_ratio,
                 fill = delta_ratio > 0)) +
  geom_bar(stat = "identity", width = 0.6, alpha = 0.85) +
  geom_text(
    aes(
      label = case_when(
        !is.na(padj) & padj < 0.001 ~ "***",
        !is.na(padj) & padj < 0.01  ~ "**",
        !is.na(padj) & padj < 0.05  ~ "*",
        TRUE ~ "ns"
      ),
      y = delta_ratio + sign(delta_ratio) * 0.03
    ),
    size = 5
  ) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  scale_fill_manual(
    values = c("FALSE" = "#4E9AF1", "TRUE" = "#E05C5C"),
    labels = c("Decreased ratio\n(KCC2 relatively↑)",
               "Increased ratio\n(KCC2 relatively↓)")
  ) +
  labs(
    x     = "Hippocampal Subfield",
    y     = "Δ NKCC1/KCC2 Ratio (AD − NC)",
    title = "E/I Balance Shift in AD Hippocampus\n(NKCC1/KCC2 ratio change)",
    fill  = "Direction"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("Fig3_EI_ratio_barplot.pdf", p3, width = 6, height = 5)
cat("图3 已保存\n")

## ---- 图4：火山图（AD vs NC，全亚区，标注 KCC2 & NKCC1）----
n_up   <- sum(res_AD_NC_full$regulation == "Up in AD")
n_down <- sum(res_AD_NC_full$regulation == "Down in AD")

p4 <- ggplot(res_AD_NC_full,
             aes(x = log2FoldChange,
                 y = -log10(padj),
                 color = regulation)) +
  geom_point(alpha = 0.35, size = 0.7) +
  geom_point(
    data  = filter(res_AD_NC_full, !is.na(label)),
    size  = 3.5, alpha = 1
  ) +
  ggrepel::geom_label_repel(
    data         = filter(res_AD_NC_full, !is.na(label)),
    aes(label    = label),
    fontface     = "bold",
    size         = 4,
    box.padding  = 0.6,
    max.overlaps = 20,
    show.legend  = FALSE
  ) +
  scale_color_manual(
    values = c(
      "Up in AD"   = "#E05C5C",
      "Down in AD" = "#4E9AF1",
      "NS"         = "grey70"
    ),
    labels = c(
      "Up in AD"   = paste0("Up in AD (n=", n_up, ")"),
      "Down in AD" = paste0("Down in AD (n=", n_down, ")"),
      "NS"         = "Not significant"
    )
  ) +
  geom_vline(xintercept = c(-0.5, 0.5),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  labs(
    x      = "log2 Fold Change (AD vs NC)",
    y      = expression(-log[10](adj.p)),
    title  = "Volcano Plot: AD vs NC (All Subfields Combined)",
    color  = "Regulation"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title  = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  )

ggsave("Fig4_volcano_AD_vs_NC.pdf", p4, width = 8, height = 6)
cat("图4 已保存\n")

## ---- 图5：KCC2 & NKCC1 四组小提琴图（按亚区分面）----
p5_data <- sample_info %>%
  select(group, subfield, KCC2_vst, NKCC1_vst) %>%
  tidyr::pivot_longer(
    cols      = c(KCC2_vst, NKCC1_vst),
    names_to  = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    gene = recode(gene,
                  "KCC2_vst"  = "KCC2 (SLC12A5)",
                  "NKCC1_vst" = "NKCC1 (SLC12A2)"),
    group = factor(group, levels = c("NC", "AD", "CAA", "ADpCAA"))
  )

p5 <- ggplot(p5_data,
             aes(x = group, y = expression, fill = group)) +
  geom_violin(alpha = 0.7, width = 0.8, trim = TRUE) +
  geom_boxplot(width = 0.12, fill = "white",
               outlier.size = 0.3, alpha = 0.8) +
  facet_grid(gene ~ subfield, scales = "free_y") +
  scale_fill_manual(values = c(
    "NC"      = "#4E9AF1",
    "AD"      = "#E05C5C",
    "CAA"     = "#F5A623",
    "ADpCAA"  = "#7B68EE"
  )) +
  labs(
    x     = "Group",
    y     = "VST Normalized Expression",
    title = "KCC2 and NKCC1 Expression across Groups and Subfields",
    fill  = "Group"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold"),
    plot.title       = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Fig5_KCC2_NKCC1_violin_all_groups.pdf", p5,
       width = 14, height = 7)
cat("图5 已保存\n")

## ---- 图6：KCC2 全对比摘要点图（全局结果）----
p6 <- ggplot(
  filter(global_df, gene == "SLC12A5"),
  aes(x = log2FC, y = contrast, color = significant,
      size = -log10(pvalue + 1e-300))
) +
  geom_point(alpha = 0.9) +
  geom_errorbarh(
    aes(xmin = log2FC - 1.96 * lfcSE,
        xmax = log2FC + 1.96 * lfcSE),
    height = 0.2, linewidth = 0.6
  ) +
  geom_vline(xintercept = 0,
             linetype = "dashed", color = "grey40") +
  scale_color_manual(
    values = c("TRUE" = "#E05C5C", "FALSE" = "grey60"),
    labels = c("TRUE" = "adj.p < 0.05", "FALSE" = "adj.p ≥ 0.05")
  ) +
  scale_size_continuous(range = c(3, 8), name = "-log10(p-value)") +
  labs(
    x     = "log2 Fold Change (95% CI)",
    y     = "Contrast",
    title = "KCC2 (SLC12A5) Differential Expression\nAcross All Contrasts (Global)",
    color = "Significance"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("Fig6_KCC2_global_summary.pdf", p6, width = 7, height = 5)
cat("图6 已保存\n")

# ============================================================
# 12. 完成汇报
# ============================================================
cat("\n======================================\n")
cat("所有分析完成！输出文件清单：\n")
cat("  KCC2_analysis_results.xlsx\n")
cat("  Fig1_KCC2_boxplot_by_subfield.pdf\n")
cat("  Fig2_KCC2_logFC_heatmap.pdf\n")
cat("  Fig3_EI_ratio_barplot.pdf\n")
cat("  Fig4_volcano_AD_vs_NC.pdf\n")
cat("  Fig5_KCC2_NKCC1_violin_all_groups.pdf\n")
cat("  Fig6_KCC2_global_summary.pdf\n")
cat("======================================\n")
