library(ggplot2)
library(ggpubr)
# perform DEG

# exclude first sample because HIF1a is not overexpressed
se <- se[,-1]

# exclude HIF2a
se <- se[, c(-3,-4,-5)]

assay(se,1) <- as.matrix(assay(se,1))
deg_results <- runDESeq2(
    se,
    groups="transfection",
    comparisons=list(c("HIF-1a (pRRL-HIF-1a)", "control (pRRL)")),
    annotation = "symbol", fname = "OUTPUT/786O_HIF1a.Rmd"
)

results <- deg_results[[1]]
results[results$symbol %in% c("ZNF395", "GLS","HIF1A"),]

rownames(se) <- rowData(se)$symbol
df <- colData(se)
df$ZNF395 <- assay(se, "RPKM")["ZNF395",]
df$HIF1A <- assay(se, "RPKM")["HIF1A",]
df$EPAS1 <- assay(se, "RPKM")["EPAS1",]

df$GLS <- assay(se, "RPKM")["GLS",]
df$IDH2 <- assay(se, "RPKM")["IDH2",]

df$transfection <- factor(as.character(df$transfection), levels = c("control (pRRL)", "HIF-1a (pRRL-HIF-1a)"))
library(ggplot2)
library(ggpubr)

pdf("OUTPUT/O786.HIF1a.pdf", width = 3, height=3)
ggplot(df, aes(transfection, ZNF395, fill=transfection)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange","blue"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(#comparisons = list(  c("NTC", "sgHIF2a")),
                       method = "t.test")
ggplot(df, aes(transfection, HIF1A, fill=transfection)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange","blue"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(#comparisons = list(  c("NTC", "sgHIF2a")),
        method = "t.test")
ggplot(df, aes(transfection, EPAS1, fill=transfection)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange","blue"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(#comparisons = list(  c("NTC", "sgHIF2a")),
        method = "t.test")
ggplot(df, aes(transfection, GLS, fill=transfection)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange","blue"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(#comparisons = list(  c("NTC", "sgHIF2a")),
        method = "t.test")
ggplot(df, aes(transfection, IDH2, fill=transfection)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange","blue"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(#comparisons = list(  c("NTC", "sgHIF2a")),
        method = "t.test")

dev.off()
