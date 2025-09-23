library(DataSetDB)
library(ggplot2)
library(ggpubr)
library(ggbeeswarm)
library(GSVA)

library(TCGAbiolinks)

projects <- getGDCprojects()
tcga_projects <- projects[grepl("TCGA", projects$project_id), ]


query <- GDCquery(
    project = tcga_projects$project_id,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
)

GDCdownload(query,directory="/scratch/TCGA")
TCGA <- GDCprepare(query)


log.expr <- as.matrix(assay(TCGA,"logRPKM"))
rownames(log.expr) <- rowData(TCGA)$symbol


table <- data.frame(colData(TCGA))
table$ZNF395 <- assay(TCGA, "rpkm")["ENSG00000186918",]
table$MYC <- assay(TCGA, "rpkm")["ENSG00000136997",]

# plot ZNF395 vs MYC

table.RCC <- table[table$indication == "KIRC",]

library(ggpubr)
pdf("OUTPUT/ZNF395_vs_MYC.TCGA.pdf", height=4, width=4)

ggscatter(table.RCC, x = "MYC", y = "ZNF395",
          color = "black", shape = 20, size = 1, # Points color, shape and size
          add = "reg.line",  # Add regressin line
          add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
          conf.int = TRUE, # Add confidence interval
          cor.coef = TRUE, # Add correlation coefficient. see ?stat_cor
          cor.coeff.args = list(method = "pearson", label.x = 3, label.sep = "\n")
)
dev.off()


# plot ZNF395
pdf("OUTPUT/ZNF395.TCGA.pdf")
ggplot(data.frame(table),aes(x= reorder(indication, ZNF395, FUN = median), y=ZNF395, color=sample_type)) +
    geom_boxplot(aes(colour = sample_type)) + geom_quasirandom(dodge.width=0.75, size=0.1) +
    ggtitle("ZNF395") + theme_classic() +
    scale_color_manual(values=c("black","red")) +
    xlab("indication") +
    theme(plot.title = element_text(hjust = 0.5),axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

dev.off()

#load hypoxia signature
hypoxia <- list(Lombardi= as.vector(t(read.table("data/Lombardi.hypoxia.txt"))))

#compute yap score using gsva
zscore <- t(gsva(log.expr, hypoxia, parallel.sz=1, min.sz=3, mx.diff=T, abs.ranking=F, method = "zscore"))
table$hypoxia <- zscore[rownames(table),"Lombardi"]
table$indication2 <- table$indication
table$indication2[which(!table$indication2 %in% c("GBM","KIRC"))] <- NA

# compute correlations for all indications
hypoxia.cor <- c()
for (indication in unique(table$indication)) {
    table.select <- table[table$indication == indication,]
    hypoxia.cor[indication] <- cor(log2(table.select$ZNF395), table.select$hypoxia)

}
hypoxia.cor <- hypoxia.cor[order(hypoxia.cor, decreasing = TRUE)]
write.table(data.frame(hypoxia.cor),
            "OUTPUT/znf395.hypoxia.TCGA.txt", quote=FALSE, sep="\t")


pdf("OUTPUT/hypoxia.ZNF395.correlation.pdf")
ggplot(table, aes(log2(ZNF395), hypoxia, color=indication)) + geom_point() + theme_classic() +
    xlim(0,8) + #ylim(2.1,3)  +
    stat_cor(method = "pearson")
ggplot(table, aes(log2(ZNF395), hypoxia, color=indication2)) +
    geom_point(size=0.8, alpha=0.8) + theme_classic() +
    xlim(0,8) + #ylim(2.1,3)  +
    stat_cor(method = "pearson")
dev.off()

