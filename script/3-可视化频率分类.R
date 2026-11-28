library(tidyverse)
library(tidyplots)

parse_args <- function(args) {
   if (length(args) %% 2 != 0) {
      stop("参数必须成对出现，例如 --input file --out-dir dir")
   }
   keys <- gsub("^--", "", args[seq(1, length(args), 2)])
   vals <- args[seq(2, length(args), 2)]
   setNames(vals, keys)
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
input_csv <- opts[["input"]]
out_dir <- opts[["out-dir"]]

if (is.null(input_csv) || is.null(out_dir)) {
   stop("缺少参数：--input 和 --out-dir")
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 读取数据文件
df_variants <- read.csv(input_csv, sep = ",")

# 转为tibble格式
df_variants |> as_tibble() -> df_variants
#* 先绘制总体的柱状图
df_variants|> 
   filter(Category != 'Type') |>
   filter(Class != '') |> # 过滤掉 Class 列中 NA 的行
   mutate(Cat = as.factor(Category)) |>
   tidyplot(x = Class, y = Count, fill = Class) |>
   add_sum_bar() |> # 添加总和柱状图
   add_sum_value(fontsize = 4) |> # 添加数值标签
   adjust_x_axis(rotate_labels = 90) |> # 调整 x 轴标签
   sort_x_axis_labels(by = Cat) |> # 按照 Category 排序
   save_plot(file.path(out_dir, "总体变异统计.pdf"))

#* 再绘制分组的柱状图
df_variants |> 
   filter(Category != 'Type') |> 
   filter(Class != '') |> # 过滤掉 Class 列中 NA 的行
   mutate(Cat = as.factor(Category)) |>
   tidyplot(x = Class, y = Count, fill = Class) |>
   add_sum_bar() |> # 添加总和柱状图
   add_sum_value(fontsize = 4) |> # 添加数值标签
   adjust_x_axis(rotate_labels = 90) |> # 调整 x 轴标签
   sort_x_axis_labels(by = Cat) |> # 按照 Cat 排序
   split_plot(by = Source, ncol = 2,widths =50,heights = 30) |>
   save_plot(file.path(out_dir, "变异统计.pdf"))

#* 绘制SNP和INDEL的柱状图
df_variants |> 
   filter(Category == 'Type') |>
   filter(Class != '') |> # 过滤掉 Class 列中 NA 的行
   mutate(Cat = as.factor(Category)) |>
   tidyplot(x = Class, y = Count, fill = Class) |>
   add_sum_bar() |> # 添加总和柱状图
   add_sum_value(fontsize = 4) |> # 添加数值标签
   sort_x_axis_labels(by = Cat) |> # 按照 Category 排序
   save_plot(file.path(out_dir, "总体变异统计_SNP_INDEL.pdf"))

#* 再绘制分组的柱状图
df_variants |> 
   filter(Category == 'Type') |> 
   filter(Class != '') |> # 过滤掉 Class 列中 NA 的行
   mutate(Cat = as.factor(Category)) |>
   tidyplot(x = Class, y = Count, fill = Class) |>
   add_sum_bar() |> # 添加总和柱状图
   add_sum_value(fontsize = 4) |> # 添加数值标签
   adjust_x_axis(rotate_labels = 90) |> # 调整 x 轴标签
   sort_x_axis_labels(by = Cat) |> # 按照 Cat 排序
   split_plot(by = Source, ncol = 1,widths =50,heights = 30) |>
   save_plot(file.path(out_dir, "变异统计_SNP_INDEL.pdf"))
