library(SummarizedExperiment)
library(MultiAssayExperiment)


# perform DEG
assay(se,1) <- as.matrix(assay(se,1))

DEG_results <- runDESeq2(
    se,
    groups="treatment",
    comparisons=list(c("Infected with a HIF2a giude RNA (sgHIF2a)", "Infected with a ctrl giude RNA (sgCtrl)")),
    annotation = "symbol", fname = "OUTPUT/A498_sgHIF2a.Rmd"
)

HIF2a <- DEG_results$`Difference between \`Infected with a HIF2a giude RNA (sgHIF2a)\` vs \`Infected with a ctrl giude RNA (sgCtrl)\``
HIF2a[which(HIF2a$FDR < 0.001),]
HIF2a[HIF2a$symbol %in% c("ZNF395", "GLS","VEGFA","ANGPTL4","ADM"),]

se_HIF2a <- se[, colData(se)$treatment %in% c("Infected with a HIF2a giude RNA (sgHIF2a)", "Infected with a ctrl giude RNA (sgCtrl)")]
rownames(se_HIF2a) <- rowData(se_HIF2a)$symbol

df <- colData(se_HIF2a)
df$ZNF395 <- assay(se_HIF2a, "RPKM")["ZNF395",]
df$VEGFA <- assay(se_HIF2a, "RPKM")["VEGFA",]
df$ADM <- assay(se_HIF2a, "RPKM")["ADM",]
df$ANGPTL4 <- assay(se_HIF2a, "RPKM")["ANGPTL4",]

df$genotype <- factor(c("NTC", "NTC","NTC","sgHIF2a","sgHIF2a","sgHIF2a" ),
                      levels = c("NTC", "sgHIF2a") )

se_VHL <- se[, colData(se)$treatment %in% c("Infected with empty vector (EV)\\, treated with vehicle (Veh) for 72 hours","Infected with pVHL protein (VHL)\\, treatd with vehicle (Veh) for 72 hours")]
rownames(se_VHL) <- rowData(se_VHL)$symbol

df_VHL <- colData(se_VHL)
df_VHL$ZNF395 <- assay(se_VHL, "RPKM")["ZNF395",]


df_VHL$genotype <- factor(c("VHL-deficient","VHL-deficient","VHL-deficient", "VHL-proficient", "VHL-proficient","VHL-proficient" ),
                      levels = c("VHL-deficient", "VHL-proficient") )


library(ggplot2)
library(ggpubr)

pdf("OUTPUT/A498.pdf", width = 3, height=3)
ggplot(df, aes(genotype, ZNF395, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("NTC", "sgHIF2a")),
                       method = "t.test")
ggplot(df_VHL, aes(genotype, ZNF395, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "red"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
    stat_compare_means(comparisons = list(  c("VHL-deficient", "VHL-proficient") ),
                       method = "t.test")
ggplot(df, aes(genotype, VEGFA, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +  expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("NTC", "sgHIF2a")),
                       method = "t.test")
ggplot(df, aes(genotype, ADM, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +  expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("NTC", "sgHIF2a")),
                       method = "t.test")
ggplot(df, aes(genotype, ANGPTL4, fill=genotype)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +  expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("NTC", "sgHIF2a")),
                       method = "t.test")
dev.off()
