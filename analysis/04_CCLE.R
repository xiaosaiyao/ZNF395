library(depmap)
library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
metadata <- depmap::depmap_metadata()
TPM <- depmap_TPM()
proteomics <- depmap_proteomic()

TPM.select <- TPM[which(TPM$gene_name == "ZNF395"),]
TPM.select.split <- strsplit(TPM.select$cell_line, split = "_")
remove.first <- function(x){
    x <- x[-1]
    x <- paste(x, collapse = "_")
}
TPM.select$tissue <- metadata$lineage [match(TPM.select$cell_line, metadata$cell_line)]

TPM.select.summary <- TPM.select%>%
    group_by(tissue, gene_name) %>%
    summarize(median(rna_expression, na.rm=TRUE)) %>% data.frame()


TPM.select$tissue <- factor(TPM.select$tissue,
                            levels = TPM.select.summary$tissue[order(TPM.select.summary[,3])])


plot1 <- ggplot(TPM.select, aes(x=tissue,y=rna_expression)) +
    geom_quasirandom( size=0.5, width=0.2) +
    geom_boxplot(outlier.shape = NA, alpha=.5) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    ylab("log2 TPM") + ggtitle("RNAseq expression")


## proteomics
proteomics.select <- proteomics[which(proteomics$gene_name == "ZNF395"),]
proteomics.select$tissue <- metadata$lineage[match(proteomics.select$cell_line, metadata$cell_line)]

proteomics.select.summary <- proteomics.select%>%
    group_by(tissue, gene_name) %>%
    summarize(median(protein_expression, na.rm=TRUE)) %>% data.frame()


proteomics.select$tissue <- factor(proteomics.select$tissue,
                            levels = proteomics.select.summary$tissue[order(proteomics.select.summary[,3])])


plot2 <- ggplot(proteomics.select, aes(x=tissue,y=protein_expression)) +
    geom_quasirandom( size=0.5, width=0.2) +
    geom_boxplot(outlier.shape = NA, alpha=.5) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    ylab("log2 proteomics") + ggtitle("protein expression")


pdf("OUTPUT/CCLE.ZNF395.pdf", width=7, height=3)
print(plot1)
print(plot2)
dev.off()

