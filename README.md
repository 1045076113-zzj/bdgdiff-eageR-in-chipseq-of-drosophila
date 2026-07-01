#############macs2 bdgdiff  需 .sh 文件形式运行linux系统##########
#####################################macs2 bdgdiff 
##########bw转为bedGraph（如果需要）
Wget http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigWigToBedGraph
chmod +x bigWigToBedGraph
#########在~/lianxi/H3K27ME3ChIP目录下运行bigwigtobedgraph
./bigWigToBedGraph --help
###转化
./bigWigToBedGraph H3K27ME3-118R-ip.bw H3K27ME3-118R-ip.bdg
./bigWigToBedGraph H3K27ME3-118R-input.bw H3K27ME3-118R-input.bdg
./bigWigToBedGraph H3K27ME3-20His-ip.bw H3K27ME3-20His-ip.bdg
./bigWigToBedGraph H3K27ME3-20His-input.bw H3K27ME3-20His-input.bdg
#########################
projPath="/home/lianxi/_30_31_cuttag/peakCalling/MACS2"
mkdir -p bdgdiff
macs2 bdgdiff \
--t1 /home//lianxi/_30_31_cuttag/peakCalling/MACS2/31/31_macs2_peak_q_treat_pileup.bdg \
--c1 /home//lianxi/_30_31_cuttag/peakCalling/MACS2/31/31_macs2_peak_q_control_lambda.bdg \
--t2 /home//lianxi/_30_31_cuttag/peakCalling/MACS2/30/30_macs2_peak_q_treat_pileup.bdg \
--c2 /home//lianxi/_30_31_cuttag/peakCalling/MACS2/30/30_macs2_peak_q_control_lambda.bdg \
-l 120 --d1 2337510 --d2 2456889 \
--outdir /home//lianxi/_30_31_cuttag/peakCalling/MACS2/bdgdiff \
--o-prefix 31_vs_30_diff 2>/home//lianxi/_30_31_cuttag/peakCalling/MACS2/bdgdiff/31_vs_30_diff.sµmmary.txt
##############可视化bed数据#############
getwd()
library(ChIPseeker)
library(ggplot2)
library(rtracklayer)
library(GenomicRanges)
setwd("~/lianxi/_30_31_cuttag/peakCalling/MACS2/30")
###########读取narrowPeak文件#############
a <- "~/lianxi/_30_31_cuttag/peakCalling/MACS2/30/30_macs2_peak_q_peaks.narrowPeak"
peak<-readPeakFile(a)
# 删除 V5 之后的所有列
mcols(peak) <- mcols(peak)[, 1:2]  # 只保留 V4 和 V5 列
# 筛选仅包含指定染色体的，去除多余未知染色体
peak_filtered <- peak[seqnames(peak) %in% c("chr2L","chr2R","chr3L","chr3R", "chr4", "chrX", "chrY")]
covplot(peak_filtered)
pdf("30_macs2_peak_q_peaks.pdf", width = 8, height = 6)
###################bdgdiff后的bed文件可视化#########
###########读取bed文件#############
a <- "/home//lianxi/w174-w176/w174_vs_w175_c3.0_cond2.bed"
# 读取 bed 文件
# 只读取前三列（染色体、起始、结束）
# 查看文件的前几行
head(readLines(a))
# 使用合适的列数读取文件
peak_data <- read.table(a, header = TRUE, fill = TRUE)
# 检查是否有 NA
any(is.na(peak_data))
colnames(peak_data) <- c("seqnames", "start", "end", "track", "score")
colnames(peak_data)
peak_data <- peak_data [peak_data$seqnames %in% c("chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY"), ]
#######把前5列存到新granges
peak_data_granges <- GRanges(
  seqnames = peak_data$seqnames,          
  ranges = IRanges(start = peak_data$start, end = peak_data$end), 
  track = peak_data$track, 
  score = peak_data$score
)
seqlengths(peak_data_granges) <- c(chr2L = 23520000, chr2R = 25300000, chr3L = 28110000, chr3R = 32200000, chr4 = 1350000, chrX = 23550000, chrY = 3700000)
########检查数据
covplot(peak_data_granges)
pdf("w164vsw165_diff_c3.0_cond2.pdf", width = 8, height = 6)
############对H3K27ME3的处理
getwd()
library(ChIPseeker)
library(ggplot2)
library(rtracklayer)
###########文件#############
a <- "/home//lianxi/H3K27ME3ChIP/bdgdiff/k27m3118r_vs_20His_diff_c3.0_cond1.bed"
peak_data <- read.table(a, header = FALSE, fill = TRUE)
data <- read.table(a, header = FALSE, fill = TRUE, skip = 1)
colnames(data) <- c("seqnames", "start", "end", "track", "score")
colnames(data)
# 修改第一列（第一列为染色体名）
data$V1 <- gsub("^2L$", "chr2L", data$V1)
data$V1 <- gsub("^2R$", "chr2R", data$V1)
data$V1 <- gsub("^3L$", "chr3L", data$V1)
data$V1 <- gsub("^3R$", "chr3R", data$V1)
data$V1 <- gsub("^4$", "chr4", data$V1)
data$V1 <- gsub("^X$", "chrX", data$V1)
data$V1 <- gsub("^Y$", "chrY", data$V1)
peak_filtered <- data[data$V1 %in% c("chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY"), ]
# 保存修改后的数据
library(GenomicRanges)
# Ensure the start and end positions are nµmeric
peak_filtered$V2 <- as.nµmeric(peak_filtered$V2)
peak_filtered$V3 <- as.nµmeric(peak_filtered$V3)
# Now, convert the data.frame to GRanges
peak_filtered_granges <- GRanges(
  seqnames = peak_filtered$V1,          # Chromosome names (V1 colµmn)
  ranges = IRanges(start = peak_filtered$V2, end = peak_filtered$V3)  # Start and end positions (V2 and V3 colµmns)
)
# Now try using covplot() again
covplot(peak_filtered_granges)
pdf("k27m3118r_vs_20His_diff_c3.0_cond1.pdf", width = 8, height = 6)
write.table(peak_filtered, "k27m3118r_vs_20His_diff_c3.0_cond1.txt", row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
cd ~/lianxi/SG_h3k27ac_cuttag/peakCalling/MACS2
#####在R中处理
########数据前期处理####
#H3K27me3数据处理
#txt的data.farme转化grangs
a <- "/home//lianxi/H3K27ME3ChIP/bdgdiff/comment.csv"
library(GenomicRanges)
peak_data <- read.table(a, header = TRUE, fill = TRUE, ",")
peak_granges <- GRanges(
  seqnames = peak_data$seqnames,          # Chromosome names (V1 colµmn)
  ranges = IRanges(start = peak_data$start, end = peak_data$end,
  V4 = peak_data$width, V5 = peak_data$strand)  # Start and end positions (V2 and V3 colµmns)
)
peak <-peak_granges
######k37m3不用以下处理
####把每个染色体臂的peak顺序排列成单个
a <- "/home//lianxi/w174-w176/peakCalling/MACS2/w175/w175_macs2_peak_q_sµmmits.bed"
peak_data <- read.table(a, header = TRUE, fill = TRUE)
# 检查是否有 NA
any(is.na(peak_data))
colnames(peak_data) <- c("seqnames", "start", "end", "track", "score")
colnames(peak_data)
peak_data <- peak_data [peak_data$seqnames %in% c("chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY"), ]
peak_data$start <- as.nµmeric(peak_data$start)
peak_data$end <- as.nµmeric(peak_data$end)
#######把前5列存到新granges
peak_data_granges <- GRanges(
  seqnames = peak_data$seqnames,          
  ranges = IRanges(start = peak_data$start, end = peak_data$end), 
  track = peak_data$track, 
  score = peak_data$score
)
peak <-peak_data_granges 
######数据处理完
library(GenomicRanges)
# 提取各个染色体的peak数据
peak_chr2L <- peak[seqnames(peak) == "chr2L"]
peak_chr2R <- peak[seqnames(peak) == "chr2R"]
peak_chr3L <- peak[seqnames(peak) == "chr3L"]
peak_chr3R <- peak[seqnames(peak) == "chr3R"]
peak_chr4  <- peak[seqnames(peak) == "chr4"]
peak_chrX  <- peak[seqnames(peak) == "chrX"]
peak_chrY  <- peak[seqnames(peak) == "chrY"]
##事先确认几个染色体的长度 in txt or bed
# 假设已有一个 GRanges 对象 gr，包含 chr2L 的范围和权重
gr2L <- GRanges(seqnames = "chr2L", ranges = IRanges(start = c(1), end = c(23520000)), 
               V4 = c(0), V5 = c(0))
# 设置 chr2L基因组 的长度
seqlengths(gr2L) <- c("chr2L" = 23520000)                
gr2R <- GRanges(seqnames = "chr2R", ranges = IRanges(start = c(1), end = c(25300000)), 
               V4 = c(0), V5 = c(0))
seqlengths(gr2R) <- c("chr2R" = 25300000)
gr3L <- GRanges(seqnames = "chr3L", ranges = IRanges(start = c(1), end = c(28110000)), 
               V4 = c(0), V5 = c(0))
seqlengths(gr3L) <- c("chr3L" = 28110000)
gr3R <- GRanges(seqnames = "chr3R", ranges = IRanges(start = c(1), end = c(32200000)), 
               V4 = c(0), V5 = c(0))
seqlengths(gr3R) <- c("chr3R" = 32200000)
gr4 <- GRanges(seqnames = "chr4", ranges = IRanges(start = c(1), end = c(1350000)), 
               V4 = c(0), V5 = c(0))
seqlengths(gr4) <- c("chr4" = 1350000)
grX <- GRanges(seqnames = "chrX", ranges = IRanges(start = c(1), end = c(23550000)), 
               V4 = c(0), V5 = c(0))
seqlengths(grX) <- c("chrX" = 23550000)
grY <- GRanges(seqnames = "chrY", ranges = IRanges(start = c(1), end = c(3700000)), 
               V4 = c(0), V5 = c(0))
seqlengths(grY) <- c("chrY" = 3700000)
# 定义子区间大小
bin_size <- 1000
# 获取 chr2L 的最大结束位置
max_end <- max(end(peak_chr2R))
# 创建一个 1000 bp 为单位的子区间划分 (bins)
#在 Drosophila melanogaster 的参考基因组版本 dm6（即 BDGP Release 6）中，整个基因组的总长度约为 143百万个碱基对（143 Mb）。以下是主要染色体的长度：
#2L（2号染色体左臂）: 约 23.5 Mb
#2R（2号染色体右臂）: 约 25.3 Mb
#3L（3号染色体左臂）: 约 28.1 Mb
#3R（3号染色体右臂）: 约 32.2 Mb
#4号染色体: 约 1.35 Mb
#X 染色体: 约 23.5 Mb
#Y 染色体: 3.7mbp虽包含在基因组版本中，但通常只有部分区域被测序，约 40 kb 的主要区域
#另外，mitochondrion (线粒体) 基因组长度为约 19.5 kb。
#####实际大小根据所用的文件中的片段长度
# 运行 tileGenome 创建子区间
bins <- tileGenome(seqlengths(gr2L), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
# 从 bins 中提取 chr 的区间
chr2L_bins <- bins[seqnames(bins) == "chr2L"]
# 计算 chr 中每个1000 bp区间的总权重
# 使用 countOverlaps 来确定每个 bin 中有多少 gr 片段
overlap_counts <- countOverlaps(chr2L_bins, peak_chr2L)
# 使用 sµm 计算每个 bin 的加权总和（V5 列）,先确定第五列的名称V5或者score或者weight
weights_per_bin <- sapply(seq_along(chr2L_bins), function(i) {
  overlaps <- findOverlaps(chr2L_bins[i], peak_chr2L)
  sµm(mcols(peak_chr2L)$score[subjectHits(overlaps)])                #用peak——chr的第5列名称
})
# 为每个1000 bp的子区间添加权重列
mcols(chr2L_bins)$weight <- weights_per_bin
# 输出每个子区间的权重
chr2L_bins
chr2L_bin2 <-data.frame(chr2L_bins)
##将权重区间叠加
H2Asce_cond <-c(chr2L_bins,chr2R_bins,chr3L_bins,chr3R_bins,chr4_bins,chrX_bins,chrY_bins)
#####导出csv和bed格式
# 将 GRanges 转换为数据框
H2Asce_cond_bins <- as.data.frame(H2Asce_cond)
# 导出为CSV文件
write.csv(H2Asce_cond_bins, file = "sce_cond_bins.csv", row.names = FALSE)
# 加载 rtracklayer
library(rtracklayer) 
# 导出 GRanges 对象为 BED 文件
export(H2Asce_cond_bins, "sce_cond_bins.bed")
 
write.csv(all_bins, file = "all_bins.csv", row.names = FALSE)
 
#######新建空白chr2-Y的数列
# 循环生成每个染色体的 bins
library(GenomicRanges)
# 假设你的染色体序列长度信息如下
chrom_lengths <- c("chr2L" = 23520000, "chr2R" = 25300000, "chr3L" = 28110000, "chr3R" = 32200000, "chr4" = 1350000, "chrX" = 23550000, "chrY"= 3700000)
# 设置 bin 的宽度
bin_size <- 1000  # 根据需要调整 bin size
bins_list <- lapply(names(chrom_lengths), function(chr) {
  # 获取当前染色体的长度
  seqlengths_chr <- chrom_lengths[chr]
  # 使用 tileGenome 生成 bins
  tileGenome(seqlengths = seqlengths_chr, tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
})
# 将所有染色体的 bins 合并成一个
all_bins <- do.call(c, bins_list)
all_bins$score <- 0.8
# 查看结果
all_bins
all_bins <- data.frame(all_bins)
all_bins$strand <- paste(all_bins$seqnames, seq_len(nrow(all_bins)), sep = "_")
#导入加权后的up和down
library(data.table)
up <- "/home//lianxi/H3K27ME3ChIP/bdgdiff/H3K27ME3_20His_cond1.csv"
down <- "/home//lianxi/H3K27ME3ChIP/bdgdiff/k27m3118r_vs_20His_cond2_bins.csv"
up_data <- fread(up, header = FALSE, fill = TRUE)  ####用fread读取csv文件
down_data <- fread(down, header = FALSE, fill = TRUE)
# 处理数据，拆分 V2 列
down_data_split <- down_data[-1, ]  # 去掉第一行的标题行
str(down_data_split)  # 查看 down_data_split 的结构
####如果已经是data.table 和 data.frame 类型的对象，并且包含了 6 个字符类型的列
up_data_final <- data.frame(
    seqnames = up_data_split$V1,                # 保持字符类型
    start = as.nµmeric(up_data_split$V2),      # 转换为数值
    end = as.nµmeric(up_data_split$V3),        # 转换为数值
    width = as.nµmeric(up_data_split$V4),      # 转换为数值
    strand = up_data_split$V5,                 # 保持字符类型
    weight = as.nµmeric(up_data_split$V6)      # 转换为数值
)
#######如果不是data.frame
split_cols <- do.call(rbind, strsplit(as.character(down_data_split$V2), ","))  # 拆分 V2 列
# 将数据合并为一个 data.frame 并命名列
down_data_final <- data.frame(
  seqnames = as.character(split_cols [, 1]),
  start = as.nµmeric(split_cols [, 2]),
  end = as.nµmeric(split_cols [, 3]),
  width = as.nµmeric(split_cols [, 4]),
  strand = gsub("\"", "", split_cols [, 5]),
  weight = as.nµmeric(split_cols [, 6])
)
# 为 strand 列赋值，内容为 seqnames 和行号的组合
down_data_final$strand <- paste(down_data_final$seqnames, seq_len(nrow(down_data_final)), sep = "_")
######updata
# 处理数据，拆分 V2 列
up_data_split <- up_data[-1, ]  # 去掉第一行的标题行
split_cols <- do.call(rbind, strsplit(as.character(up_data_split$V2), ","))  # 拆分 V2 列
# 将数据合并为一个 data.frame 并命名列
up_data_final <- data.frame(
  seqnames = up_data_split$V1,
  start = as.nµmeric(split_cols[, 2]),
  end = as.nµmeric(split_cols[, 3]),
  width = as.nµmeric(split_cols[, 4]),
  strand = gsub("\"", "", split_cols[, 5]),
  weight = as.nµmeric(split_cols[, 6])
)
# 为 strand 列赋值，内容为 seqnames 和行号的组合
up_data_final$strand <- paste(up_data_final$seqnames, seq_len(nrow(up_data_final)), sep = "_")
######结合up和down
data_final <- all_bins
data_final$weight <- up_data_final$weight - down_data_final$weight
min(data_final[[7]], na.rm = TRUE)
max(data_final[[7]], na.rm = TRUE)
####去掉负数
data_final$weight <- data_final$weight + 800   ######all_bins值都设为min(data_final[[7]], na.rm = TRUE)返回的值
#######开始差异分析
library(edgeR)
# 检查数据是否匹配
if (!all(all_bins$strand == data_final$strand)) {
  stop("The strand colµmns in all_bins and data_final do not match.")
}
# 创建数据矩阵，包含all_bins和data_final的score列
count_matrix <- data.frame(
  all_bins_score = all_bins$score,
  data_final_score = newp_data$V2
  # 假设差值储存在data_final的weight列
)
# 为edgeR构建DGEList对象
group <- factor(c("all_bins", "data_final")) # 定义组信息
dge <- DGEList(counts = count_matrix, group = group)
# 数据标准化
dge <- calcNormFactors(dge)
###检测设计矩阵,简单差异分析
dge$common.dispersion <- 0.01
design <- model.matrix(~ 0 + group)
result <- exactTest(dge, pair = c("all_bins", "data_final"))
# 提取原始表格
result_table <- result$table
# 按原顺序计算 FDR
result_table$FDR <- p.adjust(result_table$PValue, method = "BH")
# 将结果保存到 result_df 中
result_df <- result_table
# 检查结果
print(head(result_df))
colname <- as.character(unlist(down_data_final$strand))
# 确保 colname 的长度和 result_df 的行数一致
if (length(colname) == nrow(result_df)) {
    # 将第一列替换为 colname 中的字符
    result_df[, 5] <-result_df[, 4]
    result_df[, 4] <-result_df[, 3]
    result_df[, 3] <-result_df[, 2]
    result_df[, 2] <-result_df[, 1]
    result_df[, 1] <-colname
} else {
    cat("colname 的长度与 result_df 的行数不匹配。\n")
}
result_df <- cbind(result_df, weight = data_final$weight)
colnames(result_df) <- c("chr", "logFC", "logCPM", "PValue","score")
write.csv(result_df, 'H3K27ME3_118r_20His_newpresult.csv', row.names = FALSE)
####作图
# 加载所需的库
library(ggplot2)
# 读取数据
data <- read.csv("31_vs_30_result.csv")
# 将 logFC 列转换为数值型（防止数据类型问题）
data$logFC <- as.nµmeric(as.character(data$logFC))
data$score <- as.nµmeric(as.character(data$score))
# 设置显著性阈值
threshold <- 0.05
data$FDR <- p.adjust(data$PValue, method = "fdr")
# 创建一个显著性列用于标记点的颜色
data$Significant <- data$FDR < threshold
# 绘制 M-versus-A plot
ggplot(data, aes(x = score, y = logFC, color = Significant)) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = c("gray", "brown")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    labs(
        x = "Score (A)",
        y = "log2 Fold Change (M)",
        title = "M-versus-A Plot"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(hjust = 0.5),
        legend.position = "none"
    ) +
    annotate("text", x = min(data$logCPM) + 2, y = min(data$logFC) - 1, 
             label = paste(sµm(data$Significant), "FDR < 0.05"), 
             color = "brown", hjust = 0) +
    scale_x_continuous(trans = scales::trans_new("custom_x", 
                                                 transform = function(x) sqrt(abs(x - 250)), 
                                                 inverse = function(x) (x^2) + 250))
#####用于重新分析
newp<-"/home//lianxi/H3K27ME3ChIP/bdgdiff/H3K27ME3-newp.csv"
setwd("/home//lianxi/H3K27ME3ChIP/bdgdiff/")
newp<-read.csv(newp)
library(edgeR)
newp
class(newp)
counts <- newp[, c("T1","C1")]
# 为edgeR构建DGEList对象
group <- factor(c("Experiment", "Control")) # 定义组信息
dge <- DGEList(counts = counts, group = group)
# 数据标准化
dge <- calcNormFactors(dge)
###检测设计矩阵,简单差异分析
dge$common.dispersion <- 0.01
design <- model.matrix(~ 0 + group)
result <- exactTest(dge, pair = c("Experiment", "Control"))
# 提取原始表格
result_table <- result$table

write.csv(result_table, 'H3K27ME3_118r_20His_newpresultdown.csv', row.names = FALSE)



###fluff3.0，创建一个新环境并安装biofluff
###lunix.sh\
conda create -n biofluff-env -c bioconda -c conda-forge biofluff\
###激活环境并使用
conda activate biofluff-env\
fluff -h\
fluff heatmap -f Drosophila_genes.bed -d w174_bowtie2.dup.bw w175_bowtie2.dup.bw\ w176_bowtie2.dup.bw  \
-C k -k 5 -g -M Pearson -o ub9

