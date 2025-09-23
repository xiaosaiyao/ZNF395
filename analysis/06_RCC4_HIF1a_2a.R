library(SummarizedExperiment)
library(MultiAssayExperiment)

# perform DEG
assay(se,1) <- as.matrix(assay(se,1))

deg_results <- runDESeq2(
    se,
    groups="treatment",
    comparisons=list(c("control (non-targeting) siRNA", "HIF1A siRNA + control siRNA"),
                     c("control (non-targeting) siRNA", "HIF2A siRNA + control siRNA"),
                     c("control (non-targeting) siRNA","HIF1A siRNA + HIF2A siRNA"),
                     c("HIF1A siRNA + control siRNA","HIF1A siRNA + HIF2A siRNA")),
    annotation = "symbol", fname = "OUTPUT/RCC4.Rmd"
)
deg_results[[1]]["ENSG00000186918",]
deg_results[[2]]["ENSG00000186918",]
deg_results[[3]]["ENSG00000186918",]
deg_results[[4]]["ENSG00000186918",]

library(bulbasaur)
assay(se, "RPKM") <- normalizedRPKM(assay(se), sizes = rowData(se)$size, log=FALSE)

rownames(se) <- rowData(se)$symbol

df <- colData(se)
df$ZNF395 <- assay(se, "RPKM")["ZNF395",]
df$GLS <- assay(se, "RPKM")["GLS",]

df$treatment <- factor(as.character(df$treatment),
                       levels = c("control (non-targeting) siRNA", "HIF1A siRNA + control siRNA",
                                  "HIF2A siRNA + control siRNA", "HIF1A siRNA + HIF2A siRNA") )

library(ggplot2)
library(ggpubr)

pdf("OUTPUT/RCC4.HIF1A.HIF2a.pdf", width = 4, height=4)
ggplot(df, aes(treatment, ZNF395, fill=treatment)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey","blue", "orange","purple"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    stat_compare_means(comparisons = list( c("control (non-targeting) siRNA", "HIF1A siRNA + control siRNA"),
                                           c("control (non-targeting) siRNA", "HIF2A siRNA + control siRNA"),
                                           c("control (non-targeting) siRNA", "HIF1A siRNA + HIF2A siRNA"),
                                           c("HIF1A siRNA + control siRNA", "HIF1A siRNA + HIF2A siRNA")),
                       method = "t.test")

ggplot(df, aes(treatment, GLS, fill=treatment)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey","blue", "orange","purple"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    stat_compare_means(comparisons = list( c("control (non-targeting) siRNA", "HIF1A siRNA + control siRNA"),
                                           c("control (non-targeting) siRNA", "HIF2A siRNA + control siRNA"),
                                           c("control (non-targeting) siRNA", "HIF1A siRNA + HIF2A siRNA"),
                                           c("HIF1A siRNA + control siRNA", "HIF1A siRNA + HIF2A siRNA")),
                       method = "t.test")
dev.off()
