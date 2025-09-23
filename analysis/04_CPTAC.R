library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(gridExtra)


rownames(se) <- sapply(strsplit(rownames(se), split = "\\."), "[",1)



library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Your Ensembl IDs
ensembl_ids <- rownames(se)

# Convert Ensembl IDs to gene symbols
gene_names <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                    filters = "ensembl_gene_id",
                    values = ensembl_ids,
                    mart = ensembl)

rowData(se)$symbol2 <- gene_names$hgnc_symbol[match(rownames(se), gene_names$ensembl_gene_id)]

#only ccRCC

se <- se[,se$Indication == "CCRCC"]

genes <- c("ZNF395", "HIF1A","EPAS1","VEGFA","GLS", "IDH2")



# plot CPTAC expression
index <- na.omit(match(genes,rowData(se)$symbol2))
mat <- data.matrix(assay(se[index,],"tumor_abundance"))
rownames(mat) <- rowData(se)$symbol2[index]
exprplot <- reshape2::melt(mat)
colnames(exprplot) <- c("gene","sample","abundance")

exprplot$Indication  <- se$Indication[match(as.character(exprplot$sample), se$case_id)]
exprplot$sample_type <- "tumor"

mat2 <- data.matrix(assay(se[index,],"nat_abundance"))
rownames(mat2) <- rowData(se)$symbol2[index]
exprplot2 <- reshape2::melt(mat2)
colnames(exprplot2) <- c("gene","sample","abundance")

exprplot2$Indication  <- se$Indication[match(as.character(exprplot$sample), se$case_id)]
exprplot2$sample_type <- "normal"

exprplot <- rbind(exprplot, exprplot2)

plot1 <- list()
for (gene in genes){
    plot1[[gene]] <- ggplot(exprplot[exprplot$gene == gene,], aes(x=sample_type, y=abundance, col=sample_type)) +
        geom_quasirandom(dodge.width=0.75, size=0.5) + scale_color_manual(values=c("black","red")) +
        geom_boxplot(outlier.shape = NA, alpha=.5)  + ylab("abundance") +
        ggtitle(gene)+
        theme_pubr() + #ylim(0,60) +
        theme(plot.title = element_text(hjust = 0.5), axis.title.x = element_blank(),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        stat_compare_means(comparisons = list(  c("normal", "tumor")), method = "t.test")
}



pdf("OUTPUT/CPTAC.expression.pdf")
marrangeGrob(grobs = plot1, ncol = 3, nrow=2)
dev.off()


