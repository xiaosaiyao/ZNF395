library(SummarizedExperiment)
library(MultiAssayExperiment)

rownames(se) <- rowData(se)$symbol

df <- colData(se)
df$ZNF395 <- assay(se, "RPKM")["ZNF395",]

df$genotype <- factor(as.character(df$genotype),
                       levels = c("SETD2-proficient", "SETD2-deficient") )

library(ggplot2)
library(ggpubr)

pdf("OUTPUT/SETD2_JHRCC12.pdf", width = 4, height=4)
ggplot(df, aes(genotype, ZNF395, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey","blue", "orange","purple"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    stat_compare_means(comparisons = list( c("SETD2-proficient", "SETD2-deficient")),
                       method = "t.test")

dev.off()
