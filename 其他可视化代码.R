setwd("G:/graduate/")

rm(list = ls())
library(readxl)
data <-read_excel("./代谢物注释.xlsx", sheet = 'Sheet1')

#### 1 分不同区域找差异代谢物-------
#### 1.1 读取数据-------
# 设定 Excel 文件路径
file_path <- "./所有样本脑每个区域平均强度-1.xlsx"

# 获取所有 sheet 的名称
sheet_names <- excel_sheets(file_path)

# 读取每个 sheet 并存入全局环境
for (sheet in sheet_names) {
  # 确保 sheet 名称是合法的 R 变量名
  var_name <- make.names(sheet)
  
  # 读取数据
  df <- read_excel(file_path, sheet = sheet)
  
  # 将第一列作为行名，并删除第一列
  df <- data.frame(df, row.names = df[[1]], check.names = FALSE)  # 设置行名
  df <- df[, -1, drop = FALSE]  # 删除原来的第一列
  rownames(df) <- data$ann
  
  # 存入全局环境
  assign(var_name, df, envir = .GlobalEnv)
}

# 创建 CK 组和 HH 组的数据列表
ck_list <- list(RECK1, RECK3, RECK4)
hh_list <- list(REHH2, REHH3, REHH4)
ck_list <- lapply(ck_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2"), drop = FALSE])
hh_list <- lapply(hh_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2"), drop = FALSE])

#### 1.2 分成不同区域-----
# 拆分每个组的区域数据
all_list <- c(ck_list, hh_list)
split_by_region <- function(sample_list, group_name) {
  # 假设所有数据框的列名中包含所有区域的名称
  regions <- colnames(sample_list[[1]])  # 获取所有区域的列名
  region_data <- list()
  
  for (region in regions) {
    # 合并所有样本的该区域数据
    combined <- do.call(cbind, lapply(sample_list, function(df) df[[region]]))
    
    # 设置合并后的列名为组别名称
    colnames(combined) <- paste0(group_name, "_", seq_along(sample_list))  # 重命名列名
    region_data[[region]] <- combined
  }
  
  return(region_data)
}

# 对各个组进行拆分并传递组别名称
ck_regions <- split_by_region(ck_list, "NC")
hh_regions <- split_by_region(hh_list, "HH")

# 获取所有区域名（假设 ck_regions 和 hh_regions 的名称一致）
region_names <- intersect(names(ck_regions), names(hh_regions))


#### 1.3 分成不同区域找差异代谢物-----
# 保存所有区域结果
all_results <- list()

for (region in region_names) {
  ck_df <- ck_regions[[region]]
  hh_df <- hh_regions[[region]]
  rownames(ck_df) <- rownames(all_list[[1]])
  
  # 初始化结果表
  # results <- data.frame(Metabolite = rownames(ck_df), PValue = NA, log2FC = NA)
  common_metabolites= rownames(ck_df)
  # 初始化结果表
  results <- data.frame(
    Metabolite = common_metabolites,
    PValue = rep(NA, length(common_metabolites)),
    log2FC = rep(NA, length(common_metabolites))
  )
  
  for (i in seq_along(common_metabolites)) {
    ck_values <- as.numeric(ck_df[i, ])
    hh_values <- as.numeric(hh_df[i, ])
    
    if (any(is.na(ck_values)) || any(is.na(hh_values))) next
    
    test <- t.test(ck_values, hh_values)
    results$PValue[i] <- test$p.value
    results$log2FC[i] <- log2(mean(hh_values) / mean(ck_values))
  }
  
  # FDR 校正
  results$FDR <- p.adjust(results$PValue, method = "BH")
  
  all_results[[region]] <- results
}


FC_cutoff <- log2(1.2)
P_cutoff <- 0.05

# 循环处理每个区域
for (region in region_names) {
  results <- all_results[[region]]  # 获取每个区域的结果
  
  # 确保数据框中有 log2FC 和 PValue 列
  if (!all(c("log2FC", "PValue") %in% colnames(results))) {
    next  # 如果某些列缺失，跳过此区域
  }
  
  # 初始化 change 列，默认值为 "Non"
  results$change <- "Non"
  
  # 上调和下调条件
  results$change[results$log2FC > FC_cutoff & results$PValue < P_cutoff] <- "Up"
  results$change[results$log2FC < -FC_cutoff & results$PValue < P_cutoff] <- "Down"
  
  # 保存更新后的结果
  all_results[[region]] <- results
}
library(openxlsx)
# 创建一个新的 Excel 文件
wb <- createWorkbook()

# 循环遍历所有区域并将每个区域的结果添加为单独的工作表
for (region in names(all_results)) {
  addWorksheet(wb, region)  # 为每个区域添加一个工作表
  writeData(wb, region, all_results[[region]])  # 将该区域的数据写入工作表
}

# 保存文件到指定路径
saveWorkbook(wb, "./小鼠脑/每个区域代谢物脑变化情况HHCK.xlsx", overwrite = TRUE)



#### 2 图------
library(ggplot2)
library(dplyr)
library(tidyr)

#### 2.1 把 CK 组和 HH 组数据转换成长格式------
ck_df <- bind_rows(lapply(1:length(ck_list), function(i) {
  df <- ck_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "NC", Sample = paste0("NC", i))  # 添加组别和样本编号
  return(df_long)
}))

hh_df <- bind_rows(lapply(1:length(hh_list), function(i) {
  df <- hh_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "HH", Sample = paste0("HH", i))  # 添加组别和样本编号
  return(df_long)
}))

# 合并 CK 组和 HH 组数据
full_data <- as.data.frame(bind_rows(ck_df, hh_df))
####2.2 画PCA代码------
library(tidyverse)
library(ggplot2)
library(ggforce)

# 合并 CK 和 HH
combined_df <- as.data.frame(bind_rows(ck_df, hh_df))

# 把数据转换为宽格式（每一行是一个样本，每一列是一个代谢物）
pca_input <- combined_df %>%
  pivot_wider(names_from = Metabolite, values_from = Intensity) %>%
  group_by(Sample, Group, Region) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE))) %>%
  ungroup()
colnames(pca_input)[4:255] <- data$ann

# 提取代谢物数据（数值列）
metabo_matrix <- pca_input %>%
  select(-Sample, -Group, -Region) %>%
  replace(is.na(.), 0)  # 将 NA 替换为 0，或者使用 na.omit() 删除缺失行


# 运行 PCA
pca_res <- prcomp(scale(metabo_matrix), center = TRUE, scale. = TRUE)

# 合并 PCA 得分与样本注释
pca_df <- cbind(pca_input[, c("Sample", "Group", "Region")], pca_res$x[, 1:2])

# 区域颜色映射
region_colors <- c(
  "BG" = "#4E79A7",
  "BS" = "#F28E2B",
  "CC" = "#E15759",
  "CB" = "#76B7B2",
  "CTX" = "#B0D79D",
  "HC" = "#EDC948",
  "HT" = "#B07AA1",
  "MB" = "#FF9DA7",
  "TL" = "#9C755F"
)

# 形状映射
shape_map <- c("NC" = 16, "HH" = 17)

# 作图
ggplot(pca_df, aes(x = PC1, y = PC2)) +
  
  # 大椭圆（Group）
  geom_mark_ellipse(
    aes(group = Group, fill = Group),
    alpha = 0.1, color = NA, expand = unit(2, "mm")
  ) +
  
  # 小椭圆（Region × Group），无填充，仅灰边
  # geom_mark_ellipse(
  #   aes(group = interaction(Region, Group)),
  #   fill = NA, color = "black", linetype = "dashed", expand = unit(1, "mm")
  # )+
  # 小椭圆（Region × Group），虚线边框颜色按脑区
  geom_mark_ellipse(
    aes(group = interaction(Region, Group), color = Region),
    fill = NA, alpha = 0.1,linetype = "dashed", expand = unit(1, "mm")
  )+
  # 散点
  geom_point(aes(color = Region, shape = Group), size = 2, alpha = 0.9) +
  
  # 手动颜色与形状映射
  scale_color_manual(values = region_colors) +
  scale_shape_manual(values = shape_map) +
  scale_fill_manual(values = c("NC" = "#BEBDBD", "HH"="#CF2528")) +
  
  # 美化
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_line(size = 0.5),
    axis.title.x = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 12, color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x  = element_text(size = 10, color = "black"),
    axis.text.y  = element_text(size = 10, color = "black"),
    # legend.title = element_text(size = 12, color = "black"), # 图例标题样式
    legend.text = element_text(size = 12, color = "black")   # 图例内容样式
  ) +
  
  # 标签
  labs(
    title = "",
    x = paste0("PC1 (", round(summary(pca_res)$importance[2, 1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca_res)$importance[2, 2] * 100, 1), "%)")
  )+  coord_fixed(clip = "off", 
                  xlim = c(min(pca_df$PC1) - 2, max(pca_df$PC1) + 2),
                  ylim = c(min(pca_df$PC2) - 2, max(pca_df$PC2) + 2))

ggsave("./小鼠脑/brain_pca_plot_1.svg",
       plot = last_plot(),   # 或者替换为你的图对象，例如 p
       width = 5, height = 4, units = "in",
       dpi = 600,            # 设置分辨率
       # device = "tiff",      # 指定设备
       # compression = "lzw"
)  # 避免文件过大，可选
dev.off()



####2.3 画箱线图代码------
library(ggplot2)
library(dplyr)
library(purrr)
library(ggpubr)


metabolites = c("Citrate","Glucose","Phosphoenolpyruvic_acid",
                "Gluconolactone","erythrose-4-phosphate","F6P","alanine","Aspartic_acid",
                "Fumarate","Succinate","Malate","Aconitate","Ribose-5-phosphate","Glutamine",
                "glutamate","Glyceraldehyde_3-phosphate","fructose-1-6-bisphosphate","Pyruvate"
)

metabolites = c("Uridine_5-diphosphate","CMP","UMP","Uracil","Uridine","cytidine",
                "Adenosine_monophosphate","Adenosine_diphosphate","Guanosine_diphosphate","Inosinic_acid","Adenine",
                "Guanosine",
                "Inosine","Uric_acid","Xanthine",
                "Guanine","Cyclic_AMP"
)

metabolites = c('alanine', 'Aspartic_acid', 'Glutamine', 'glutamate', 
                'N-acetylaspartate','tyrosine','tryptophan','hydroxyphenylpyruvate',
                "histidine","N-Acetyl-L-alanine","N-Acetyl-L-proline","N-Acetyl-L-arginine",
                "N-acetyl-glutamate","Cysteine_S-sulfate")

metabolites = c(# === 脂肪酸 ===
  "FA_20:5", "FA_20:2", "FA_20:0", "Docosahexaenoic_acid",
  "FA_14:0", "FA_16:1", "FA_20:1", "FA_12:1", "FA_18:2", "Stearic_acid",
  
  # === 磷脂及衍生物 ===
  "LPA(16:0)", "LPI(18:1)", "LPI(18:0)", "PA(34:2)", "PA(34:0)",
  "PA(35:1)", "LPC(28:1)", "PA(36:3)", "PC(31:1)", "PA(38:6)",
  "PA(38:5)", "PC(32:5)", "PA(38:4)", "PA(38:2)", "PC(33:4)",
  "PC(33:2)", "PC(33:1)", "PE(36:0)", "PA(42:2)", "PA(42:1)",
  "PE(40:5)", "PS(38:4)", "PE(42:7)", "PI(34:0)", "PE(44:10)",
  "PS(40:1)", "PG(41:0)", "PG(P-44:8)", "PS(42:5)", "PI(38:6)",
  "LPE(16:1)", "LPE(16:0)", "LPA(20:2)", "GPE(18:2)", "LPE(20:5)",
  "LPE(22:2)", "LPE(24:4)", "PA(33:0)", "PE(34:2)", "PA(37:1)",
  "PA(38:3)", "PE(O-36:1)", "PC(33:3)", "PS(34:1)", "PE(38:5)",
  "PG(36:3)", "PI(36:2)", "PI(36:1)", "PA(23:2)", "PA(36:2)",
  "PS(36:2)", "PS(38:5)", "PA(45:9)", "PS(42:10)", "PS(44:12)",
  "LPE(P-18:0)", "LPS(22:6)", "PA(38:1)", "PA(40:2)", "PA(40:1)",
  "PE(40:1-O)", "PS(42:1)", "PE(23:6)", "SM(d35:2-2OH)", "PE(38:6)",
  "PE(38:2)", "PE(38:1)", "SM(d41:2)", "PI(38:5)", "PI(38:4)",
  "PC(40:1-0)", "PS(42:1-2OH)", "LPE(20:4)", "PS(O-45:6)",
  "PE(38:4)", "PC(37:6)", "LPE(18:2)", "LPE(20:1)", "LPE(22:1)",
  "PE(44:5-2OH)", "PS(44:9)", "LPE(22:5)", "Phosphorylcholine")


### 柱状图
plots <- lapply(metabolites, function(met) {
  data_subset <- full_data %>% 
    filter(Metabolite == met, !Region %in% c("OB", "Other")) %>%  
    mutate(
      Region = factor(Region),
      Group = factor(Group, levels = c("NC", "HH"))
    )
  
  # 计算当前代谢物的最大 Intensity * 1.2
  max_intensity_met <- max(data_subset$Intensity, na.rm = TRUE) * 1.2
  
  # ---- Step 1: 计算每个 Region 的 p 值 ----
  pvals <- data_subset %>%
    group_by(Region) %>%
    summarise(
      p = t.test(Intensity ~ Group, var.equal = FALSE)$p.value,
      y = max(Intensity, na.rm = TRUE) * 1.12   # 星号和横线高度
    ) %>%
    mutate(p.signif = ifelse(p < 0.001, "***",
                             ifelse(p < 0.01, "**",
                                    ifelse(p < 0.05, "*", "ns"))))
  
  # ---- Step 2: 只保留显著 Region ----
  sig_df <- pvals %>% filter(p < 0.05)
  
  # ---- Step 3: 给显著区域准备横线数据 ----
  line_df <- sig_df %>%
    mutate(
      x = as.numeric(Region) - 0.25,
      xend = as.numeric(Region) + 0.25
    )
  
  
  # ---- Step 4: 作图 ----
  ggplot(data_subset, aes(x = Region, y = Intensity, fill = Group)) +
    geom_bar(
      stat = "summary",
      fun = "mean",
      position = position_dodge(width = 0.8),
      color = "black",
      alpha = 0.8,
      linewidth = 0.4,
      width = 0.8
    ) +
    geom_errorbar(
      stat = "summary",
      fun.data = mean_se,
      position = position_dodge(width = 0.8),
      width = 0.3,
      size = 0.6
    ) +
    scale_fill_manual(values = c("NC" = "#BEBDBD", "HH" = "#CF2528")) +
    theme_classic() +
    labs(x = "", y = "Normalized Intensity") +
    theme(
      axis.text.x = element_text(size = 9.5, angle = 0, hjust = 0.5, color = "black"),
      axis.text.y = element_text(size = 9.5, color = "black"),
      axis.title.y = element_text(size = 14, color = "black"),
      legend.title = element_blank(),
      legend.key.size = unit(0.3, "cm"),
      # legend.position = c(1.1, 0.5),
      legend.box.margin = margin(t = -10, r = -10, b = -10, l = -10), 
      axis.line = element_line(size = 1)
    ) +
    ylim(NA, max_intensity_met) +
    
    # ---- Step 5: 仅对显著 region 加星号 ----
  geom_text(
    data = sig_df,
    aes(x = Region, y = y, label = p.signif),
    inherit.aes = FALSE,
    size = 6
  ) +
    
    # ---- Step 6: 仅对显著 region 加横线 ----
  geom_segment(
    data = line_df,
    aes(x = x, xend = xend, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.6
  )
})


# 显示第一个图
plots[[2]]

library(purrr)
# 生成并保存所有代谢物的图
walk2(plots, metabolites, ~ {
  safe_name <- gsub("[:()/]", "_", .y)  # 替换特殊字符
  out_path <- file.path("G:/graduate/小鼠脑/嘌呤嘧啶", 
                        paste0(safe_name, "_boxplot.tiff"))
  ggsave(filename = out_path, plot = .x, 
         width = 3.5, height = 2.5,
         dpi = 1200,
         device = "tiff"
  )
})



####2.4 区域相关性热图------
# 假设你已经读取数据为 df_wide（行为代谢物，列为区域）
# 去掉第一列 metabolite 名称
library(ggcorrplot)
library(corrplot)
mat <- as.matrix(RECK4)
mat <- as.matrix(RECK4[, !colnames(RECK4) %in% "Other"])

# 按行（feature）进行 z-score 标准化
mat_scaled <- t(scale(t(mat)))  

# 计算列与列之间的皮尔森相关性
cor_matrix <- cor(mat_scaled, method = "pearson")
cor_matrix1 <- cor(mat, method = "pearson")
res1 <-corrplot::cor.mtest(cor_matrix, conf.level=0.95)
p.mat_Matrix <- cor_pmat(mat_scaled, method = "pearson")

col = rev(COL2('PiYG', 10))
col


svg("./correlation_plot.svg", width = 6, height = 6)
corrplot(
  cor_matrix,            # M 是你绘制的矩阵对象，可能是相关矩阵或其他相似结构
  method = 'square',     # 使用“方块”表示相关性强度（颜色深浅）
  order = 'alphabet',    # 按变量名字母顺序排列
  type = 'lower',        # 只绘制下三角矩阵
  tl.col = 'black',      # 变量标签字体颜色设为黑色
  tl.pos = 'ld',         # 标签位置设为“左下角”（lower diagonal）
  tl.cex = .8,           # 标签字体大小为 0.8
  tl.srt = 45,           # 标签旋转角度为 45 度，便于阅读
  
  # is.corr = FALSE 表示 M 不是相关矩阵（不自动设定颜色映射范围）
  is.corr = FALSE,
  
  col = rev(COL2('PiYG', 10)),  # 使用调色板 'PiYG' 反转后的 10 个颜色等级
  col.lim = c(-1, 1),           # 颜色映射范围设定为 [-1, 1]
  
  cl.pos = 'b' ,          # 颜色图例（color legend）显示在底部
  addCoef.col = "black" 
)

# 保存为 TIFF 格式
dev.off()  # 关闭图形设备，完成保存



#### 3 四个组别数据分析--------------
setwd("G:/graduate/")

rm(list = ls())
library(readxl)
library(dplyr)
library(openxlsx)

data <-read_excel("./代谢物注释.xlsx", sheet = 'Sheet1')

#### 3.1 分不同区域找差异代谢物-------
file_path <- "./所有样本脑每个区域平均强度-1.xlsx"

# 获取所有 sheet 的名称
sheet_names <- excel_sheets(file_path)

# 读取每个 sheet 并存入全局环境
for (sheet in sheet_names) {
  # 确保 sheet 名称是合法的 R 变量名
  var_name <- make.names(sheet)
  
  # 读取数据
  df <- read_excel(file_path, sheet = sheet)
  
  # 将第一列作为行名，并删除第一列
  df <- data.frame(df, row.names = df[[1]], check.names = FALSE)  # 设置行名
  df <- df[, -1, drop = FALSE]  # 删除原来的第一列
  rownames(df) <- data$ann
  
  # 存入全局环境
  assign(var_name, df, envir = .GlobalEnv)
}

# 创建 CK 组和 HH 组的数据列表
ck_list <- list(RECK1, RECK3, RECK4)
hh_list <- list(REHH2, REHH3, REHH4)
hg_list <- list(REHG2, REHG3, REHG4)
nhg_list <- list(RENHG2, RENHG3, RENHG5)
ck_list <- lapply(ck_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2","Other1"), drop = FALSE])
hh_list <- lapply(hh_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2","Other1"), drop = FALSE])
hg_list <- lapply(hg_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2","Other1"), drop = FALSE])
nhg_list <- lapply(nhg_list, function(df) df[, !colnames(df) %in% c("Other", "OB","Unknown","other1","other2","Other1"), drop = FALSE])


####3.2 分成不同区域-----
# 拆分每个组的区域数据
split_by_region <- function(sample_list, group_name) {
  # 假设所有数据框的列名中包含所有区域的名称
  regions <- colnames(sample_list[[1]])  # 获取所有区域的列名
  region_data <- list()
  
  for (region in regions) {
    # 合并所有样本的该区域数据
    combined <- do.call(cbind, lapply(sample_list, function(df) df[[region]]))
    
    # 设置合并后的列名为组别名称
    colnames(combined) <- paste0(group_name, "_", seq_along(sample_list))  # 重命名列名
    region_data[[region]] <- combined
  }
  
  return(region_data)
}

# 对各个组进行拆分并传递组别名称
ck_regions <- split_by_region(ck_list, "CK")
hh_regions <- split_by_region(hh_list, "HH")
hg_regions <- split_by_region(hg_list, "HG")
nhg_regions <- split_by_region(nhg_list, "NHG")


# 获取两个组中都有的区域名
region_names <- intersect(names(ck_regions), names(hh_regions))
region_names

##3.3 每个区域差异分析并保存差异分析结果----
# 保存所有区域结果
all_results <- list()
all_list <- c(ck_list, hh_list, hg_list, nhg_list)


all_results <- list()

for (region in region_names) {
  ck_df <- ck_regions[[region]]
  hh_df <- hh_regions[[region]]
  hg_df <- hg_regions[[region]]
  nhg_df <- nhg_regions[[region]]
  
  rownames(ck_df) <- rownames(all_list[[1]])
  
  common_metabolites <- rownames(ck_df)
  
  results <- data.frame(
    Metabolite = common_metabolites,
    PValue_HHvsCK = NA,
    log2FC_HHvsCK = NA,
    FDR_HHvsCK = NA,
    
    PValue_HGvsHH = NA,
    log2FC_HGvsHH = NA,
    FDR_HGvsHH = NA,
    
    PValue_NHGvsHH = NA,
    log2FC_NHGvsHH = NA,
    FDR_NHGvsHH = NA
  )
  
  for (i in seq_along(common_metabolites)) {
    ck_values <- as.numeric(ck_df[i, ])
    hh_values <- as.numeric(hh_df[i, ])
    hg_values <- as.numeric(hg_df[i, ])
    nhg_values <- as.numeric(nhg_df[i, ])
    
    # 跳过含NA的代谢物
    if (any(is.na(ck_values)) || any(is.na(hh_values)) ||
        any(is.na(hg_values)) || any(is.na(nhg_values))) next
    
    # HH vs CK
    test_hhck <- t.test(hh_values, ck_values)
    results$PValue_HHvsCK[i] <- test_hhck$p.value
    results$log2FC_HHvsCK[i] <- log2(mean(hh_values) / mean(ck_values))
    
    # HG vs HH
    test_hghh <- t.test(hg_values, hh_values)
    results$PValue_HGvsHH[i] <- test_hghh$p.value
    results$log2FC_HGvsHH[i] <- log2(mean(hg_values) / mean(hh_values))
    
    # NHG vs HH
    test_nhghh <- t.test(nhg_values, hh_values)
    results$PValue_NHGvsHH[i] <- test_nhghh$p.value
    results$log2FC_NHGvsHH[i] <- log2(mean(nhg_values) / mean(hh_values))
  }
  
  # 多重校正
  results$FDR_HHvsCK <- p.adjust(results$PValue_HHvsCK, method = "BH")
  results$FDR_HGvsHH <- p.adjust(results$PValue_HGvsHH, method = "BH")
  results$FDR_NHGvsHH <- p.adjust(results$PValue_NHGvsHH, method = "BH")
  
  # 筛选“缓解HH变化”的代谢物
  # 条件：
  # 1. HH vs CK 显著且有变化 (FDR < 0.05)
  # 2. HG vs HH 或 NHG vs HH 显著且变化方向与 HH vs CK 相反
  all_results[[region]] <- results
}



FC_cutoff <- log2(1.2)
P_cutoff <- 0.05

for (region in region_names) {
  results <- all_results[[region]]
  
  # 先检查是否包含需要的列
  required_cols <- c("log2FC_HHvsCK", "PValue_HHvsCK",
                     "log2FC_HGvsHH", "PValue_HGvsHH",
                     "log2FC_NHGvsHH", "PValue_NHGvsHH")
  if (!all(required_cols %in% colnames(results))) {
    warning(paste("Missing columns in region:", region))
    next
  }
  
  # 初始化变化标记列
  results$change_HHvsCK <- "Non"
  results$change_HGvsHH <- "Non"
  results$change_NHGvsHH <- "Non"
  
  # HH vs CK
  results$change_HHvsCK[
    results$log2FC_HHvsCK > FC_cutoff & results$PValue_HHvsCK < P_cutoff
  ] <- "Up"
  results$change_HHvsCK[
    results$log2FC_HHvsCK < -FC_cutoff & results$PValue_HHvsCK < P_cutoff
  ] <- "Down"
  
  # HG vs HH
  results$change_HGvsHH[
    results$log2FC_HGvsHH > FC_cutoff & results$PValue_HGvsHH < P_cutoff
  ] <- "Up"
  results$change_HGvsHH[
    results$log2FC_HGvsHH < -FC_cutoff & results$PValue_HGvsHH < P_cutoff
  ] <- "Down"
  
  # NHG vs HH
  results$change_NHGvsHH[
    results$log2FC_NHGvsHH > FC_cutoff & results$PValue_NHGvsHH < P_cutoff
  ] <- "Up"
  results$change_NHGvsHH[
    results$log2FC_NHGvsHH < -FC_cutoff & results$PValue_NHGvsHH < P_cutoff
  ] <- "Down"
  
  # results$relieve_effect <- with(results, 
  #                                (PValue_HHvsCK < P_cutoff) &  # HH vs CK 要显著
  #                                  (
  #                                    (log2FC_HHvsCK * log2FC_HGvsHH < 0) |   # HG vs HH 反向，无需显著性限制
  #                                      (log2FC_HHvsCK * log2FC_NHGvsHH < 0)    # NHG vs HH 反向，无需显著性限制
  #                                  )
  #                               
  # )
  results$relieve_effect <- with(results, 
                                 (PValue_HHvsCK < P_cutoff) &  # HH vs CK 要显
                                   (PValue_NHGvsHH < P_cutoff) &
                                   (log2FC_HHvsCK * log2FC_NHGvsHH < 0)    # NHG vs HH 反向，无需显著性限制
  )
  
  # 保存回列表
  all_results[[region]] <- results
}

library(openxlsx)
# 创建一个新的 Excel 文件
wb <- createWorkbook()

# 循环遍历所有区域并将每个区域的结果添加为单独的工作表
for (region in names(all_results)) {
  addWorksheet(wb, region)  # 为每个区域添加一个工作表
  writeData(wb, region, all_results[[region]])  # 将该区域的数据写入工作表
}

# 保存文件到指定路径
# saveWorkbook(wb, "每个区域代谢物变化情况CKHHHGNHG.xlsx", overwrite = TRUE)


#### 3.4 找到所有的差异代谢物,初始化空的差异代谢物列表----
# 初始化空的差异代谢物列表
# 初始化空的差异代谢物列表
library(dplyr)

relieve_all <- bind_rows(
  lapply(names(all_results), function(region) {
    df <- all_results[[region]]
    df_sub <- subset(df, relieve_effect == TRUE)
    if (nrow(df_sub) > 0) {
      df_sub$Region <- region  # 添加一列标记区域名
      return(df_sub)
    } else {
      return(NULL)
    }
  })
)
all_metabolites <- unique(relieve_all$Metabolite)
all_metabolites


#### 3.5 四个组别绘图------
##3.5.1 将数据变成长格式-----
library(ggplot2)
library(dplyr)
library(tidyr)

# 1. 把 CK 组和 HH 组数据转换成长格式
ck_df <- bind_rows(lapply(1:length(ck_list), function(i) {
  df <- ck_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "NC", Sample = paste0("NC", i))  # 添加组别和样本编号
  return(df_long)
}))

hh_df <- bind_rows(lapply(1:length(hh_list), function(i) {
  df <- hh_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "HH", Sample = paste0("HH", i))  # 添加组别和样本编号
  return(df_long)
}))
hg_df <- bind_rows(lapply(1:length(hg_list), function(i) {
  df <- hg_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "HG", Sample = paste0("HG", i))  # 添加组别和样本编号
  return(df_long)
}))
nhg_df <- bind_rows(lapply(1:length(nhg_list), function(i) {
  df <- nhg_list[[i]]
  df_long <- as.data.frame(df) %>%
    tibble::rownames_to_column(var = "Metabolite") %>%
    pivot_longer(cols = -Metabolite, names_to = "Region", values_to = "Intensity") %>%
    mutate(Group = "NHG", Sample = paste0("NHG", i))  # 添加组别和样本编号
  return(df_long)
}))

### 合并 CK 组和 HH 组数据
full_data <- as.data.frame(bind_rows(ck_df, hh_df,hg_df,nhg_df))
####3.5.2 画PCA代码------
library(tidyverse)

# 把数据转换为宽格式（每一行是一个样本，每一列是一个代谢物）
pca_input <- full_data %>%
  pivot_wider(names_from = Metabolite, values_from = Intensity) %>%
  group_by(Sample, Group, Region) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE))) %>%
  ungroup()
colnames(pca_input)[4:255] <- data$Metabolite

# 提取代谢物数据（数值列）
metabo_matrix <- pca_input %>%
  select(-Sample, -Group, -Region) %>%
  replace(is.na(.), 0)  # 将 NA 替换为 0，或者使用 na.omit() 删除缺失行

# 运行 PCA
pca_res <- prcomp(scale(metabo_matrix), center = TRUE, scale. = TRUE)

# 合并 PCA 得分与样本注释
pca_df <- cbind(pca_input[, c("Sample", "Group", "Region")], pca_res$x[, 1:2])

library(ggplot2)
library(ggforce)
unique(pca_df$Region)

# 区域颜色映射
region_colors <- c(
  "BG" = "#4E79A7",
  "BS" = "#F28E2B",
  "CC" = "#E15759",
  "CB" = "#76B7B2",
  "CTX" = "#B0D79D",
  "HC" = "#EDC948",
  "HT" = "#B07AA1",
  "MB" = "#FF9DA7",
  "TL" = "#9C755F"
)

# 形状映射
shape_map <- c("NC" = 16, "HH" = 17 ,
               "HG" = 18,   
               "NHG" = 15   )

# 作图
ggplot(pca_df, aes(x = PC1, y = PC2)) +
  
  # 大椭圆（Group）
  geom_mark_ellipse(
    aes(group = Group, fill = Group),
    alpha = 0.5, color = NA, expand = unit(2, "mm")
  ) +
  
  # 小椭圆（Region × Group），无填充，仅灰边
  # geom_mark_ellipse(
  #   aes(group = interaction(Region, Group)),
  #   fill = NA, color = "black", linetype = "dashed", expand = unit(1, "mm")
  # )+
  # 小椭圆（Region × Group），虚线边框颜色按脑区
  # geom_mark_ellipse(
  #   aes(group = interaction(Region, Group), color = Region),
  #   fill = NA, alpha = 0.1,linetype = "dashed", expand = unit(0.5, "mm")
  # )+
# 散点
geom_point(aes(color = Region, shape = Group), size = 3, alpha = 0.9) +
  
  # 手动颜色与形状映射
  scale_color_manual(values = region_colors) +
  scale_shape_manual(values = shape_map) +
  scale_fill_manual(values = c("NC" = "#BEBDBD", "HH"="#CF2528",
                               "HG"="#74aede","NHG"="#4c68b1")) +
  
  # 美化
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_line(size = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  
  # 标签
  labs(
    title = "",
    x = paste0("PC1 (", round(summary(pca_res)$importance[2, 1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca_res)$importance[2, 2] * 100, 1), "%)")
  )+  coord_fixed(clip = "off", 
                  xlim = c(min(pca_df$PC1) - 0, max(pca_df$PC1) + 1.5),
                  ylim = c(min(pca_df$PC2) - 0, max(pca_df$PC2) + 1.5))
####3.5.3 PLSDA------
# 1. 准备数据
library(ropls)
X <- as.matrix(metabo_matrix)  # 数值型表达矩阵 (样本 × 代谢物)
Y <- factor(pca_input$Group)   # 分组因子 (CK / HH / HG / NHG)

# 2. 运行 OPLS-DA
pls_model <- opls(X, Y, predI = 2, orthoI = 0) 

# 3. 提取得分
scores <- getScoreMN(pls_model)
colnames(scores) <- c("p1", "p2")
plot_df <- cbind(pca_input[, c("Sample", "Group", "Region")], scores)
plot_df

xlab = paste0("Component 1(", round(pls_model@modelDF[1,1] * 100, 2), "%)")
ylab = paste0("Component 2(", round(pls_model@modelDF[2,1] * 100, 2), "%)")


# 区域颜色
region_colors <- c(
  "BG" = "#4E79A7",
  "BS" = "#F28E2B",
  "CC" = "#E15759",
  "CB" = "#76B7B2",
  "CTX" = "#B0D79D",
  "HC" = "#EDC948",
  "HT" = "#B07AA1",
  "MB" = "#FF9DA7",
  "TL" = "#9C755F"
)

# 组别点形状
shape_map <- c(
  "NC" = 16,
  "HH" = 17,
  "HG" = 18,
  "NHG" = 15
)

# 组别填充颜色
fill_colors <- c(
  "NC" = "#BEBDBD",
  "HH" = "#CF2528",
  "HG" = "#74aede",
  "NHG" = "#4c68b1"
)


explained_var <- pls_model@modelDF[, "R2X(cum)"]
ggplot(plot_df, aes(x = p1, y = p2)) +
  
  # 大椭圆（按 Group）
  geom_mark_ellipse(
    aes(group = Group, fill = Group),
    alpha = 0.2, color = NA, expand = unit(2, "mm")
  ) +
  
  # 小椭圆（按 Region × Group）
  # geom_mark_ellipse(
  #   aes(group = interaction(Region, Group), color = Region),
  #   fill = NA, alpha = 0.1, linetype = "dashed", expand = unit(0.5, "mm")
  # ) +
  
  # 散点图
  geom_point(aes(color = Region, shape = Group), size = 2, alpha = 0.9) +
  
  # 手动映射颜色、形状、填充
  scale_color_manual(values = region_colors) +
  scale_shape_manual(values = shape_map) +
  scale_fill_manual(values = fill_colors) +
  
  # 主题美化
  theme_minimal(base_size = 10) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_line(size = 0.7),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  
  # 坐标轴标题
  labs(x = xlab,y = ylab,
       title = ""
  ) +
  coord_fixed(clip = "off",
              xlim = c(min(plot_df$p1) - 1.5, max(plot_df$p1) + 1.5),
              ylim = c(min(plot_df$p2) - 1.5, max(plot_df$p2) + 1.5))



ggsave("./小鼠脑/Brain_四组plsda_plot_2.svg",
       plot = last_plot(),   # 或者替换为你的图对象，例如 p
       width = 4, height = 3, units = "in",
       dpi = 600,            # 设置分辨率
       # device = "tiff",      # 指定设备
       # compression = "lzw"
)  # 避免文件过大，可选


####3.5.4 热图------

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)

# 读取所有 sheet 名字
file_path <- "./小鼠脑/每个区域代谢物变化情况CKHHHGNHG.xlsx"
sheet_names <- excel_sheets(file_path)

# 从每个 sheet 中提取需要的列，并添加 Region 列
all_data <- map_dfr(sheet_names, function(sheet) {
  read_excel(file_path, sheet = sheet) %>%
    select(Metabolite,
           log2FC_HHvsCK,
           log2FC_NHGvsHH,
           log2FC_HGvsHH,
           PValue_HHvsCK,
           PValue_HGvsHH,
           PValue_NHGvsHH) %>%
    mutate(
      Region = sheet
    )
})


# 读取 selected_mets CSV 文件
selected_mets_df <- read.csv("./小鼠脑/NMN给药后有逆转且显著代谢物.csv")  # 替换成你的实际文件路径


final_selected_names <- c(
  "2-hydroxyglutarate", "ADP", "Arginine", "Ascorbic acid", "Asparagine",
  "Asp-Asp(Aspartyl-aspartate)", "Citrate",  "Cyclic AMP",
  "FA(12:1)", "FA(16:1)", "FA(18:2)", "Fructose-1-6-bisphosphate", "Fumarate",
  "GDP", "Glutaconic acid", "Glycerophosphocholine", "Guanosine", "LPE(P-18:0)",
  "Malate", "N-acetyl-L-ornithine", "N-Acetyl-L-proline",
  "N-Acetylneuraminic acid", "Nicotinuric acid", "PG(34:2)",
  "Phosphoenolpyruvic acid", "Pyrophosphate", "Pyruvate",
  "CPA(18:0)",#和下面这行二选一
  "PI(34:0)","PS(42:1)","FA(14:0)","PG(36:1)","PE(P-40:6)",
  "S-adenosyl-L-homoCysteine", "SM(d41:1)"
)


# 构建 long_data，并将 Metabolite 替换为 name，同时加入 pathway_name
long_data <- all_data %>%
  inner_join(selected_mets_df, by = "Metabolite") %>%  # 只保留在 selected_mets_df 中的代谢物
  pivot_longer(
    cols = starts_with("log2FC_"),
    names_to = "Comparison",
    values_to = "log2FC"
  ) %>%
  mutate(
    Comparison = recode(Comparison,
                        "log2FC_HHvsCK" = "HH/NC",
                        "log2FC_HGvsHH" = "HG/HH",
                        "log2FC_NHGvsHH" = "NHG/HH"),
    Region_Comp = paste(Region, Comparison, sep = "_")
  ) %>%
  select(name, everything(), -Metabolite) # 用 name 替代 Metabolite 并调整列顺序
# select(name, pathway_name, everything(), -Metabolite)%>% # 用 name 替代 Metabolite 并调整列顺序
# filter(name %in% final_selected_names) 



library(tidyverse)
library(ComplexHeatmap)

# Step 1: reshape long_data to wide format
wide_mat <- long_data %>%
  unite(Region_Comp, Region, Comparison, sep = "_") %>%
  select(name,  Region_Comp, log2FC) %>%
  select(name,  Region_Comp, log2FC) %>%
  pivot_wider(names_from = Region_Comp, values_from = log2FC)

wide_mat_ordered <- wide_mat %>%
  arrange(name)

# Step 2: 设置 rownames（用代谢物名称 name）
mat <- wide_mat_ordered %>% 
  column_to_rownames("name") %>% 
  # select(-pathway_name) %>% 
  as.matrix()
mat

# Step 3: 设置列顺序
desired_order <- c(
  "BG_HH/NC","BG_HG/HH","BG_NHG/HH",
  "BS_HH/NC","BS_HG/HH","BS_NHG/HH",
  "CC_HH/NC","CC_HG/HH","CC_NHG/HH",
  "CB_HH/NC","CB_HG/HH","CB_NHG/HH",
  "CTX_HH/NC","CTX_HG/HH","CTX_NHG/HH",
  "HC_HH/NC","HC_HG/HH","HC_NHG/HH",
  "HT_HH/NC","HT_HG/HH","HT_NHG/HH",
  "MB_HH/NC","MB_HG/HH","MB_NHG/HH",
  "TL_HH/NC","TL_HG/HH","TL_NHG/HH"
)
mat <- mat[, desired_order]



library(dplyr)
library(tidyr)

# Step 1: 先 reshape p 值为长格式，便于合并
pvalue_long <- all_data %>%
  pivot_longer(
    cols = starts_with("PValue_"),
    names_to = "Comparison",
    values_to = "pvalue"
  ) %>%
  mutate(
    Comparison = recode(Comparison,
                        "PValue_HHvsCK" = "HH/NC",
                        "PValue_HGvsHH" = "HG/HH",
                        "PValue_NHGvsHH" = "NHG/HH"),
    Region_Comp = paste(Region, Comparison, sep = "_")
  ) %>%
  select(Metabolite, Region_Comp, pvalue)

# Step 2: long_data 生成，并且把 p 值关联进来
long_data <- all_data %>%
  inner_join(selected_mets_df, by = "Metabolite") %>%  # 只保留选中的代谢物
  pivot_longer(
    cols = starts_with("log2FC_"),
    names_to = "Comparison",
    values_to = "log2FC"
  ) %>%
  mutate(
    Comparison = recode(Comparison,
                        "log2FC_HHvsCK" = "HH/NC",
                        "log2FC_HGvsHH" = "HG/HH",
                        "log2FC_NHGvsHH" = "NHG/HH"),
    Region_Comp = paste(Region, Comparison, sep = "_")
  ) %>%
  select(name,  Metabolite, Region_Comp, Comparison, log2FC) %>%
  # filter(name %in% final_selected_names) %>%
  left_join(pvalue_long, by = c("Metabolite", "Region_Comp")) %>%  # 关联 p 值
  mutate(
    sig = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01 ~ "**",
      pvalue < 0.05 ~ "*",
      TRUE ~ ""
    )
  )


# Step 4: 添加左侧注释 (pathway_name)
row_anno <- wide_mat_ordered %>%
  select(name) %>%
  column_to_rownames("name")

# Step 5: 添加上方注释（区域 + 比较组）
col_anno <- data.frame(
  Region = rep(c("BG", "BS", "CC", "CB", "CTX", "HC", "HT", "MB", "TL"), each = 3),
  Comparison = rep(c("HH/NC","HG/HH", "NHG/HH"), 9)
)
rownames(col_anno) <- desired_order

# Step 6: 绘图
library(ComplexHeatmap)

# 定义颜色映射
region_colors <- c(
  "BG" = "#4E79A7",
  "BS" = "#F28E2B",
  "CC" = "#E15759",
  "CB" = "#76B7B2",
  "CTX" = "#B0D79D",
  "HC" = "#EDC948",
  "HT" = "#B07AA1",
  "MB" = "#FF9DA7",
  "TL" = "#9C755F"
)

comparison_colors <- c(
  c(  "HH/NC"  = "#000000",  # 纯黑
      "HG/HH"  = "#666666",  # 中灰
      "NHG/HH" = "#CCCCCC"   # 浅灰
  ))

pathway_colors <- structure(
  RColorBrewer::brewer.pal(length(unique(row_anno$pathway_name)), "Set3"),
  names = unique(row_anno$pathway_name)
)


# 上方注释
top_annotation <- HeatmapAnnotation(
  Region = col_anno$Region,
  Comparison = col_anno$Comparison,
  col = list(
    Region = region_colors,
    Comparison = comparison_colors
  ),
  show_annotation_name = FALSE
)

# 左侧注释
left_annotation <- rowAnnotation(
  Pathway = row_anno$pathway_name,
  col = list(
    Pathway = pathway_colors
  ),
  show_annotation_name = FALSE
)

# 假设你有一个 data.frame long_data，含 name、Region_Comp、pvalue 之类
# 先转换成矩阵形式，跟 mat 对应
sig_mat <- long_data %>%
  select(name, Region_Comp, sig) %>%
  tidyr::pivot_wider(names_from = Region_Comp, values_from = sig) %>%
  column_to_rownames("name") %>%
  as.matrix()
sig_mat <- sig_mat[rownames(mat), colnames(mat)]

# 设置显著性注释函数
sig_anno_fun <- function(j, i, x, y, width, height, fill) {
  sig <- sig_mat[rownames(mat)[i], colnames(mat)[j]]
  if (!is.na(sig) && sig != "") {
    grid.text(sig, x, y, gp = gpar(fontsize = 10, col = "black"))
  }
}


library(circlize)

ht <- Heatmap(
  mat,
  # col = colorRampPalette(c("#0c5e0e", "#f4f5f4", "#a50a0a"))(10),
  col = colorRamp2(
    breaks = c(-2, 0, 2),  # 手动设定颜色映射区间
    colors = c("#0c5e0e", "#f4f5f4", "#a50a0a")
  ),
  name = "Log2FC",
  show_column_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_names_rot = 45,
  top_annotation = top_annotation,
  # left_annotation = left_annotation,
  cell_fun = sig_anno_fun,
  row_names_side = "left",
  # column_split = top_group,   # 列分割，一般是样本分组
  # row_split = wide_mat_ordered$pathway_name,     # 行分割，一般是基因功能分类
  rect_gp = gpar(col = "black", lwd = 0.5),
  width = unit(ncol(mat) * 5, "mm"),   # 每列宽度为 5mm
  height = unit(nrow(mat) * 5, "mm")   # 每行高度为 5mm
)
# 保存为svg
svg("./小鼠脑/四组FC_heatmap_1.svg", width = 9, height = 9)
draw(ht)
dev.off()



#####3.5.5 四组折线图-------
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)

# 读取所有 sheet 名字
file_path <- "./小鼠脑/每个区域代谢物变化情况CKHHHGNHG.xlsx"
sheet_names <- excel_sheets(file_path)


all_data <- map_dfr(sheet_names, function(sheet) {
  read_excel(file_path, sheet = sheet) %>%
    select(Metabolite,
           log2FC_HHvsCK,
           log2FC_NHGvsHH,
           log2FC_HGvsHH,
           PValue_HHvsCK,
           PValue_HGvsHH,
           PValue_NHGvsHH) %>%
    mutate(
      Region = sheet,
      log2FC_HHvsHH = 0,                      # HH vs HH 为0
      log2FC_CKvsHH = -log2FC_HHvsCK          # CK vs HH 是 HH vs CK 取负
    )
})

# 读取 selected_mets CSV 文件
selected_mets_df <- read.csv("./小鼠脑/NMN给药后有逆转且显著代谢物.csv")  # 替换成你的实际文件路径
all_data <- all_data %>%
  inner_join(selected_mets_df %>% select(Metabolite, name), by = "Metabolite") %>%  # 先 inner join，带上 name 列
  select(-Metabolite) %>%   # 去掉原来的 Metabolite
  rename(Metabolite = name) # 把 name 改成 Metabolite 列名（方便后续用）

# 转成长格式
library(tidyr)
library(dplyr)

plot_data <- all_data %>%
  pivot_longer(
    cols = starts_with("log2FC_"),
    names_to = "Group",
    values_to = "log2FC"
  ) %>%
  mutate(
    Group = case_when(
      Group == "log2FC_CKvsHH" ~ "NC",
      Group == "log2FC_HHvsHH" ~ "HH",
      Group == "log2FC_HGvsHH" ~ "HG",
      Group == "log2FC_NHGvsHH" ~ "NHG",
      TRUE ~ NA_character_  # 其他情况设为 NA
    ),
    Group = factor(Group, levels = c("NC", "HH",  "HG","NHG"))
  ) %>%
  filter(!is.na(Group))  # 删除没有映射到的行



selected_mets <- c(
  # Citrate cycle (TCA cycle)
  "Citrate",
  "Fumarate",
  "2-hydroxyglutarate",
  
  # Amino acid metabolism
  "Glutamine",
  "Glutamate",
  # "N-Acetyl-L-alanine",
  # "N-Acetyl-L-aspartate",
  "Cysteine S-sulfate",
  # "Tryptophan",
  "Anserine",
  "Aspartyl-aspartate",
  
  # Antioxidant / Redox metabolism
  "Glutathione",
  "Ascorbic acid",
  
  # Ascorbate and aldarate metabolism
  # "Galacturonic acid",
  "Gluconolactone",
  
  # Aromatic compound / Benzoate-related metabolism
  # "2,6-Dihydroxybenzoic acid",
  
  # Purine metabolism
  "Cyclic AMP",
  "IMP",
  "AMP",
  "Inosine",
  "Guanine",
  # "Xanthine",
  # "Uric acid",
  
  
  # Glycerophospholipid metabolism
  # "LPA(20:1)",
  "LPI(18:1)",
  "LPE(18:2)",
  # "LPE(20:1)",
  "LPE(20:4)",
  "PA(33:0)",
  "PA(36:2)",
  "PA(38:2)",
  # "PA(38:5)",
  # "PA(38:6)",
  "PA(45:9)",
  "PI(34:0)",
  "PI(36:1)",
  "PS(38:4)",
  "PS(42:5)"
  
  
)


region_colors <- c("BG" = "#4E79A7",
                   "CB" = "#76B7B2",
                   "CTX" = "#B0D79D",
                   "HC" = "#EDC948",
                   "HT" = "#B07AA1",
                   "BS" = "#F28E2B",
                   "MB" = "#FF9DA7",
                   "CC" = "#E15759",
                   "TL" = "#9C755F")


svg("./四组Other metabolisms.svg", width = 8.5, height =10)  # 打开svg设备，设置宽高width = 7, height =2.5
svg("./四组TCA cycle.svg",  width = 7.8, height =2.5)
svg("./四组Purine metabolism.svg",  width = 7.8, height =2.5)
svg("./四组Fatty acid metabolism.svg",  width = 7.8, height =2.5) 
svg("./四组Glycolysis.svg",  width = 7.8, height =2.5)  
svg("./四组Arginine and proline metabolism.svg", width = 7.8, height =2.5)  
svg("./小鼠脑/四组metabolism2.svg", width = 7, height =9)  


plot_data %>%
  filter(Metabolite %in% selected_mets) %>%
  mutate(Metabolite = factor(Metabolite, levels = selected_mets)) %>%
  ggplot(aes(x = Group, y = log2FC, group = Region, color = Region)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(size = 0.5) +
  geom_point(size = 1) +
  facet_wrap(~ Metabolite, scales = "free_y", ncol = 3) +  # 每行3列
  scale_color_manual(values = region_colors) +
  theme_bw() +
  labs(
    title = "",
    
    # title = "TCA cycle",
    # title = "Purine metabolism",
    # title = "Fatty acid metabolism",
    # title = "Glycolysis",
    # title = "Arginine and proline metabolism",
    y = bquote(atop(log[2]*FC, "Relative to HH")),
    x = "") +
  theme(
    strip.background = element_blank(),# 去除每个 facet 图上方标题的背景色（默认为灰色）
    strip.text = element_text(size = 10), #加粗face = "bold"
    axis.text.x = element_text(angle = 0, hjust = 0.5,color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 10),
    plot.title = element_text(size = 12, hjust = 0.5, face = "plain"),  # 标题不加粗
    legend.position = "right",
    legend.title = element_blank(),  # 去掉图例名字
    panel.grid = element_blank(),      # 去掉背景网格
    panel.border = element_rect(color = "black", size = 0.4),# 给图形面板添加黑色边框，线宽为0.6
    legend.text = element_text(size = 10)
  )

dev.off()



#### 3.5.6 韦恩图绘制----------
threshold_log2FC <- log2(1.2)
threshold_p <- 0.05

get_sig_mets <- function(df, log2fc_col, pval_col) {
  df %>%
    filter(abs(.data[[log2fc_col]]) >= threshold_log2FC,
           .data[[pval_col]] < threshold_p) %>%
    pull(Metabolite) %>%
    unique()
}

#对每个区域做差异代谢物集合提取
library(purrr)
library(VennDiagram)
library(dplyr)
library(purrr)
regions <- unique(all_data$Region)

summary_df <- map_dfr(unique(all_data$Region), function(rgn) {
  
  df_region <- filter(all_data, Region == rgn)
  
  HHvsCK_sig  <- get_sig_mets(df_region, "log2FC_HHvsCK", "PValue_HHvsCK")
  HGvsHH_sig  <- get_sig_mets(df_region, "log2FC_HGvsHH", "PValue_HGvsHH")
  NHGvsHH_sig <- get_sig_mets(df_region, "log2FC_NHGvsHH", "PValue_NHGvsHH")
  
  tibble(
    Region = rgn,
    `HH vs NC` = length(HHvsCK_sig),
    `HG vs HH` = length(HGvsHH_sig),
    `NHG vs HH` = length(NHGvsHH_sig),
    `HH vs NC ∩ HG vs HH` = length(intersect(HHvsCK_sig, HGvsHH_sig)),
    `HH vs NC ∩ NHG vs HH` = length(intersect(HHvsCK_sig, NHGvsHH_sig)),
    `HG vs HH ∩ NHG vs HH` = length(intersect(HGvsHH_sig, NHGvsHH_sig)),
    `All three` = length(Reduce(intersect, list(HHvsCK_sig, HGvsHH_sig, NHGvsHH_sig)))
  )
})

# ===== 2. 转成长表 =====
custom_x_order <- c("HH vs NC", "HG vs HH", "NHG vs HH", "HH vs NC ∩ HG vs HH", "HH vs NC ∩ NHG vs HH", "HG∩NHG", "All three")
custom_y_order <- c("BG" ,"CB" ,"CTX" ,"HC" ,"HT" ,"BS" ,"MB" ,"CC" ,"TL" )

summary_long <- summary_df %>%
  pivot_longer(cols = -Region, names_to = "Comparison", values_to = "Count") %>%
  mutate(
    Comparison = factor(Comparison, levels = custom_x_order),
    Region = factor(Region, levels = custom_y_order)
  )

# ===== 3. 画热图 =====
svg("./交集差异代谢物热图.svg", width = 5, height = 3)
ggplot(summary_long, aes(x = Comparison, y = Region, fill = Count)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Count), color = "black", size = 3) +
  scale_fill_gradient(low = "white", high = "#2c7bb6", limits = c(0, max(summary_long$Count)), oob = scales::squish) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 8),
    axis.text.y = element_text(color = "black", size = 8),
    axis.title = element_blank(),
    legend.title = element_text(color = "black"),
    legend.position = "right",
    plot.title = element_text(color = "black", size = 10, face = "bold", hjust = 0.5)
  ) +
  labs(fill = "Count", title = "Differential metabolites and overlaps")
dev.off()



library(dplyr)
library(eulerr)
library(ggplot2)
library(patchwork)
library(ggvenn)


# 定义一个函数：画某个区域的三集合韦恩图
plot_region_venn <- function(df_region, region_name) {
  HHvsNC_sig  <- get_sig_mets(df_region, "log2FC_HHvsCK", "PValue_HHvsCK")
  HGvsHH_sig  <- get_sig_mets(df_region, "log2FC_HGvsHH", "PValue_HGvsHH")
  NHGvsHH_sig <- get_sig_mets(df_region, "log2FC_NHGvsHH", "PValue_NHGvsHH")
  
  venn_list <- list(
    "HH vs NC"   = HHvsNC_sig,
    "HG vs HH"   = HGvsHH_sig,
    "NHG vs HH"  = NHGvsHH_sig
  )
  
  ggvenn(
    venn_list,
    fill_color = c("#FFB5A7", "#B5EAD7", "#C7CEEA"),
    stroke_size = 0.3,
    set_name_size = 1,
    text_size = 1,
    show_percentage = FALSE  # 关闭百分比显示
  ) +
    ggtitle(region_name) +
    theme(plot.title = element_text(hjust = 0.5, size = 3, face = "bold"))
}

# 对所有 Region 循环生成图
region_list <- unique(all_data$Region)
venn_plots <- lapply(region_list, function(rgn) {
  df_region <- filter(all_data, Region == rgn)
  plot_region_venn(df_region, rgn)
})

# 用 patchwork 拼接
final_plot <- wrap_plots(venn_plots, ncol = 3)  # 2 列布局
final_plot

ggsave("./小鼠脑/Region_venn_plots.svg", final_plot, width = 3, height = 3, dpi = 600)


####导出文件
library(dplyr)
library(purrr)
library(tidyr)
library(openxlsx)

diff_list <- map(unique(all_data$Region), function(rgn) {
  df_region <- filter(all_data, Region == rgn)
  
  HHvsCK_sig <- get_sig_mets(df_region, "log2FC_HHvsCK", "PValue_HHvsCK")
  HGvsHH_sig <- get_sig_mets(df_region, "log2FC_HGvsHH", "PValue_HGvsHH")
  NHGvsHH_sig <- get_sig_mets(df_region, "log2FC_NHGvsHH", "PValue_NHGvsHH")
  
  # 找最长长度
  max_len <- max(length(HHvsCK_sig), length(HGvsHH_sig), length(NHGvsHH_sig))
  
  # 补齐每列长度
  pad_vector <- function(x, len) {
    length(x) <- len
    x
  }
  
  df <- data.frame(
    HHvsNC = pad_vector(HHvsCK_sig, max_len),
    HGvsHH = pad_vector(HGvsHH_sig, max_len),
    NHGvsHH = pad_vector(NHGvsHH_sig, max_len),
    stringsAsFactors = FALSE
  )
  
  return(df)
})

names(diff_list) <- unique(all_data$Region)

# 创建Excel文件
wb <- createWorkbook()

walk2(diff_list, names(diff_list), ~ {
  addWorksheet(wb, .y)
  writeData(wb, .y, .x)
})

saveWorkbook(wb, "./小鼠脑/diff_metabolites_per_region_columns.xlsx", overwrite = TRUE)




