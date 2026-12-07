# ============================================================
# 每条路径前20基因GO富集分析
# 背景：100个spliceJAC候选基因
# 物种：小鼠
# ============================================================

# 1.加载R包
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
  library(dplyr)
})


# 2. 路径和参数
input_dir <- paste0(
  "E:/upgrate/spliceJAC_lung/step1_300_official/",
  "GO_input_step1_300_official"
)

output_dir <- file.path(input_dir, "GO_results_top20")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

background_file <- file.path(input_dir, "background_300_genes.txt")

TOP_N       <- 20
FDR_CUTOFF  <- 0.05
SHOW_NUMBER <- 15


# 3. 辅助函数

# 读取基因文件，去掉空行和重复基因
read_genes <- function(file) {
  x <- trimws(readLines(file, warn = FALSE, encoding = "UTF-8"))
  x <- sub("^\ufeff", "", x)
  unique(x[nzchar(x)])
}

# 把“7/47”转换为数值
ratio_num <- function(x) {
  sapply(strsplit(x, "/"), function(z) {
    as.numeric(z[1]) / as.numeric(z[2])
  })
}

# 绘制柱形图或气泡图
plot_GO <- function(result, pathway, ont, type, file) {
  
  # 无显著结果时生成提示图
  if (nrow(result) == 0) {
    p <- ggplot() +
      annotate(
        "text", x = 0.5, y = 0.5,
        label = "No GO terms with BH FDR < 0.05",
        size = 6
      ) +
      xlim(0, 1) +
      ylim(0, 1) +
      theme_void()
  } else {
    d <- result %>%
      arrange(p.adjust) %>%
      slice_head(n = SHOW_NUMBER) %>%
      arrange(desc(p.adjust))
    
    d$Description <- factor(
      d$Description,
      levels = d$Description
    )
    
    if (type == "bar") {
      p <- ggplot(
        d,
        aes(
          x = RichFactor,
          y = Description,
          fill = -log10(p.adjust)
        )
      ) +
        geom_col() +
        scale_fill_gradient(
          low = "#67A9CF",
          high = "#B2182B",
          name = expression(-log[10](FDR))
        ) +
        labs(x = "Rich factor", y = NULL)
    } else {
      p <- ggplot(
        d,
        aes(
          x = GeneRatio_numeric,
          y = Description,
          size = Count,
          color = p.adjust
        )
      ) +
        geom_point() +
        scale_color_gradient(
          low = "#B2182B",
          high = "#2166AC",
          name = "BH FDR"
        ) +
        labs(x = "Gene ratio", y = NULL)
    }
    
    p <- p +
      theme_bw(base_size = 12) +
      theme(
        panel.grid.major.y = element_blank(),
        plot.title = element_text(
          hjust = 0.5,
          face = "bold"
        )
      )
  }
  
  p <- p + labs(
    title = paste(pathway, paste0("GO-", ont), type, "plot")
  )
  
  # 去掉传入文件名的扩展名
  file_base <- tools::file_path_sans_ext(file)
  
  # PNG：用于预览
  ggsave(
    paste0(file_base, ".png"),
    plot = p,
    width = 11,
    height = 7,
    dpi = 300,
    bg = "white"
  )
  
  # SVG：另一种可编辑矢量格式
  ggsave(
    paste0(file_base, ".svg"),
    plot = p,
    device = svglite::svglite,
    width = 11,
    height = 7,
    bg = "white"
  )
}


# 4. 读取背景和前景文件
background <- read_genes(background_file)

foreground_files <- list.files(
  input_dir,
  pattern = "_top50\\.txt$",
  full.names = TRUE
)

if (length(foreground_files) == 0)
  stop("没有找到 *_top50.txt 前景基因文件")

cat("背景基因数：", length(background), "\n")
cat("路径数量：", length(foreground_files), "\n")


# 5. GO富集分析
all_results <- list()
all_significant <- list()
summary_list <- list()

for (file in foreground_files) {
  
  pathway <- sub("_top50\\.txt$", "", basename(file))
  
  # 前50文件已经按official_weight排序，直接取前20
  foreground <- head(read_genes(file), TOP_N)
  foreground <- foreground[foreground %in% background]
  
  cat("\n", pathway, "：前景基因", length(foreground), "个\n")
  
  pathway_dir <- file.path(output_dir, pathway)
  dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 保存实际使用的前20基因
  write.csv(
    data.frame(
      rank = seq_along(foreground),
      gene = foreground
    ),
    file.path(pathway_dir, paste0(pathway, "_top20_genes_used.csv")),
    row.names = FALSE
  )
  
  for (ont in c("BP", "CC", "MF")) {
    
    ego <- enrichGO(
      gene          = foreground,
      universe      = background,
      OrgDb         = org.Mm.eg.db,
      keyType       = "SYMBOL",
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      minGSSize     = 3,
      maxGSSize     = 500,
      readable      = TRUE
    )
    
    result <- as.data.frame(ego)
    
    if (nrow(result) > 0) {
      result$GeneRatio_numeric <- ratio_num(result$GeneRatio)
      
      if (!"RichFactor" %in% names(result)) {
        result$RichFactor <-
          ratio_num(result$GeneRatio) /
          ratio_num(result$BgRatio)
      }
      
      result <- result %>%
        mutate(
          pathway = pathway,
          ontology = ont
        ) %>%
        relocate(pathway, ontology) %>%
        arrange(p.adjust)
      
      significant <- result %>%
        filter(
          !is.na(p.adjust),
          p.adjust < FDR_CUTOFF
        )
    } else {
      significant <- result
    }
    
    # 保存表格
    prefix <- file.path(
      pathway_dir,
      paste0(pathway, "_GO_", ont)
    )
    
    write.csv(
      result,
      paste0(prefix, "_all_results.csv"),
      row.names = FALSE
    )
    
    write.csv(
      significant,
      paste0(prefix, "_significant_FDR005.csv"),
      row.names = FALSE
    )
    
    # 绘图
    plot_GO(
      significant, pathway, ont, "bar",
      paste0(prefix, "_barplot.png")
    )
    
    plot_GO(
      significant, pathway, ont, "dot",
      paste0(prefix, "_dotplot.png")
    )
    
    if (nrow(result) > 0)
      all_results[[length(all_results) + 1]] <- result
    
    if (nrow(significant) > 0)
      all_significant[[length(all_significant) + 1]] <- significant
    
    summary_list[[length(summary_list) + 1]] <- data.frame(
      pathway = pathway,
      ontology = ont,
      foreground_genes = length(foreground),
      tested_GO = nrow(result),
      raw_P_less_0.05 = ifelse(
        nrow(result) > 0,
        sum(result$pvalue < 0.05, na.rm = TRUE),
        0
      ),
      significant_FDR_0.05 = nrow(significant),
      minimum_P = ifelse(
        nrow(result) > 0,
        min(result$pvalue, na.rm = TRUE),
        NA
      ),
      minimum_FDR = ifelse(
        nrow(result) > 0,
        min(result$p.adjust, na.rm = TRUE),
        NA
      )
    )
    
    cat(
      "  ", ont,
      "：检验", nrow(result),
      "个GO条目，显著", nrow(significant),
      "个\n"
    )
  }
}


# 6. 保存合并结果
combined_all <- bind_rows(all_results)
combined_sig <- bind_rows(all_significant)
summary_table <- bind_rows(summary_list)

# 如果没有显著结果，保留完整表的列名
if (nrow(combined_sig) == 0 && nrow(combined_all) > 0)
  combined_sig <- combined_all[0, ]

write.csv(
  combined_all,
  file.path(output_dir, "all_pathways_all_GO_results.csv"),
  row.names = FALSE
)

write.csv(
  combined_sig,
  file.path(output_dir, "all_pathways_significant_GO_FDR005.csv"),
  row.names = FALSE
)

write.csv(
  summary_table,
  file.path(output_dir, "GO_enrichment_summary.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "R_sessionInfo.txt")
)


# 7. 完成提示
cat("\n分析完成\n")
cat("显著GO条目总数：", nrow(combined_sig), "\n")
cat("结果保存位置：", output_dir, "\n")