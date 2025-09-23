library(SummarizedExperiment)
library(MultiAssayExperiment)


se <- se[, se$treatment %in% c("Infected with empty vector (EV)\\, treated with PT2399 (2 mM) for 72 hours",
                               "Infected with empty vector (EV)\\, treated with vehicle (Veh) for 72 hours")]

se$drug <- "Veh"
se$drug[grep("PT2399", se$treatment)] <- "PT2399"
se$drug <- factor(as.character(se$drug), levels = c("Veh","PT2399"))

# perform DEG
assay(se,1) <- as.matrix(assay(se,1))

deg_results <- runDESeq2(
    se,
    groups="treatment",
    comparisons=list(c("Infected with empty vector (EV)\\, treated with PT2399 (2 mM) for 72 hours",
                       "Infected with empty vector (EV)\\, treated with vehicle (Veh) for 72 hours")),
    annotation = "symbol", fname = "OUTPUT/786O_PT2399.Rmd"
)

HIF2a <- deg_results[[1]]
HIF2a[which(HIF2a$FDR < 0.001),]
HIF2a[HIF2a$symbol %in% c("ZNF395", "GLS","VEGFA","ANGPTL4","ADM"),]


se_HIF2a <- se
rownames(se_HIF2a) <- rowData(se_HIF2a)$symbol

df <- colData(se_HIF2a)
df$ZNF395 <- assay(se_HIF2a, "RPKM")["ZNF395",]
df$VEGFA <- assay(se_HIF2a, "RPKM")["VEGFA",]
df$ADM <- assay(se_HIF2a, "RPKM")["ADM",]
df$ANGPTL4 <- assay(se_HIF2a, "RPKM")["ANGPTL4",]
df$GLS <- assay(se_HIF2a, "RPKM")["GLS",]


library(ggplot2)
library(ggpubr)

pdf("OUTPUT/A498.HIF2ai.pdf", width = 3, height=3)
ggplot(df, aes(drug, ZNF395, fill=drug)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("Veh", "PT2399")),
                       method = "t.test")
ggplot(df, aes(drug, GLS, fill=drug)) + geom_boxplot() + geom_jitter(width = 0.1)+
    theme_classic() + scale_fill_manual(values=c("grey", "orange"))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + expand_limits(y=0) +
    stat_compare_means(comparisons = list(  c("Veh", "PT2399")),
                       method = "t.test")
dev.off()
