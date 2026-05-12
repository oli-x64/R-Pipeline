library(tximport)
library(readr)
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(clusterProfiler)
library(ggplot2)

wd <- getwd()
samples <- read_table(file.path(wd, "data", "samples.txt"))
files <- file.path(wd, "data", samples$sample)

samples$type <- as.factor(samples$type)
samples$type <- relevel(samples$type, ref = "Parent")

# Import Ensembl gencode.
tx2gene <- read_csv(file.path(wd, "data", "tx2gene.gencode.v49.csv"))

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

ddsTxi <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ type)

ddsTxi <- DESeq(ddsTxi)
results <- results(ddsTxi)

resLFC <- lfcShrink(ddsTxi, coef = "type_Derived_J4_vs_Parent", type = "apeglm")

print(resLFC)
print(summary(resLFC))

#plotMA(resLFC, ylim=c(-4,4))

# GO enrichment
#--------------------------

# remove trailing info from gene names for GO analysis
rownames(resLFC) <- sub("\\..*", "", rownames(resLFC))

all_genes <- rownames(resLFC)

# select significant genes as adj-p < 0.05
sig_genes <- rownames(resLFC)[which(resLFC$padj < 0.05)]

enriched <- enrichGO(gene     = sig_genes,
                universe      = all_genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = "ENSEMBL",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.05,
                readable      = TRUE)

#enrichplot::dotplot(enriched, showCategory=20) + ggtitle("GO Enrichment: Biological Process")

resLFC_df <- as.data.frame(resLFC)
resLFC_df$ensembl_id <- rownames(resLFC_df)

resLFC_df <- resLFC_df[!is.na(resLFC_df$log2FoldChange), ]

resLFC_df_sorted <- resLFC_df[order(-abs(resLFC_df$log2FoldChange)), ]

top20_genes <- head(resLFC_df_sorted, 20)

ensembl_ids <- sub("\\..*", "", top20_genes$ensembl_id)

gene_symbols <- mapIds(x = org.Hs.eg.db,
                       keys = ensembl_ids,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

top20_genes$symbol <- gene_symbols

top20_genes$readable_name <- ifelse(is.na(top20_genes$symbol), 
                                    top20_genes$ensembl_id, 
                                    top20_genes$symbol)

top20_genes$readable_name <- factor(top20_genes$readable_name, 
                                    levels = top20_genes$readable_name[order(top20_genes$log2FoldChange)])

dotplot <- ggplot(top20_genes, aes(x = log2FoldChange, y = readable_name)) +
  geom_point(aes(color = padj, size = -log10(padj))) + # Color by p-adjusted value, size by significance
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") + # Add a vertical line at LFC=0
  scale_color_gradient(low = "red", high = "blue", 
                       limits = c(0, max(top20_genes$padj, na.rm = TRUE)),
                       na.value = "black") + # Adjust color scale
  labs(title = "Top 20 Differentially Expressed Genes by Log2Fold Change",
       x = expression(paste("Shrunken Log"[2]*"Fold Change")),
       y = "Gene Name",
       color = expression(p[adj]),
       size = expression(-log[10](p[adj]))) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.y = element_text(face = "italic"))

print(dotplot)
