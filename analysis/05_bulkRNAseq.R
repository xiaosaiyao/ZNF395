library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(msigdbr)
library(plyr)
library(edgeR)
library(grid)
library(gridExtra)
library(ggpubr)



se$Treatment <- NA
se$Treatment[se$Sample %in% paste("ZNF", c(1:4,13:16), sep="")] <- "shNTC"
se$Treatment[se$Sample %in% paste("ZNF", c(5:8,17:20), sep="")] <- "shZNF395-sh1"
se$Treatment[se$Sample %in% paste("ZNF", c(9:12,21:24), sep="")] <- "shZNF395-sh7"

se$Treatment2 <- se$Treatment
se$Treatment2[se$Treatment != "shNTC"] <- "shZNF395"

se$cell_line <- NA
se$cell_line[se$Sample %in% paste("ZNF", 1:12, sep="")] <- "A498"
se$cell_line[se$Sample %in% paste("ZNF", 13:24, sep="")] <- "786O"


# run deseq2 to perform differential analysis
deseq2.output <- list()

#set up comparisons
contrast.list <- list(c("shZNF395-sh1","shNTC"),
                      c("shZNF395-sh7","shNTC")
)


deseq2.output <- list()

assay(se,"counts") <- as.matrix(assay(se,"counts"))
outdir <- "OUTPUT/"

# individual shRNA
for (cells in c("A498", "786O")) {
    #for (cells in c("all")) {
    #set up comparisons

    message(cells)
    deseq2.output[[cells]] <- runVoom(
        se,
        subset.factor="cell_line",
        subset.levels=cells,
        group="Treatment",
        comparisons=contrast.list
    )

    # write table
    filename <- make.names(names(deseq2.output[[cells]]))
    filename <- gsub("Difference.between.","", filename)

    for (n in 1:length(deseq2.output[[cells]])){
        df <- deseq2.output[[cells]][[n]]
        df$symbol <- rowData(se)$symbol
        write.table(df, col.names = NA, sep="\t",file = paste0(outdir, make.names(cells), filename[n],".txt"))
    }
}

saveRDS(deseq2.output, paste0(outdir,"deseq2.output.rds"))

#############
#perform GSEA and generate plots

msigdb_results <-  list()
msigplot <- list()
for (cells in unique(se$cell_line)){
    #for (cells in c("all")) {
    msigdbr_show_species()


    # perform GSEA

    for (i in 1:length(deseq2.output[[cells]])) {

        # Hallmarks and C2 genesets
        category <- c("C5","C5","C5")
        subcategory <- c("GO:CC","GO:MF","GO:BP")


        condition_name <- names(deseq2.output[[cells]])[i]
        for (j in 1:length(category)) {

            if (is.na(subcategory[j])){
                m_t2g <- msigdbr(species = "Homo sapiens", category = category[j]) %>%
                    dplyr::select(gs_name, gene_symbol)
            } else {
                m_t2g <- msigdbr(species = "Homo sapiens", category = category[j], subcategory = subcategory[j]) %>%
                    dplyr::select(gs_name, gene_symbol)
            }


            gsea_name <- paste(category[j],subcategory[j], sep="_")

            data1 <- deseq2.output[[cells]][[condition_name]]$LogFC
            names(data1) <- rowData(se)$symbol
            data1 <- sort(data1, decreasing = TRUE)
            data1_clean <- data1[which(!is.na(names(data1)))]
            message(paste("analyzing",cells, condition_name, gsea_name))
            msigdb <- GSEA(data1_clean, TERM2GENE = m_t2g)
            msigdb_results[[cells]][[condition_name]][[gsea_name]] <- msigdb@result[order(msigdb@result$NES), ]

            # take top 10 categories and generate bubble plots
            topmost <- 10

            msigdb_results[[cells]][[condition_name]][[gsea_name]]  <- rbind(head(msigdb_results[[cells]][[condition_name]][[gsea_name]], topmost),
                                                                             tail(msigdb_results[[cells]][[condition_name]][[gsea_name]], topmost))
            msigdb_results[[cells]][[condition_name]][[gsea_name]]$ID <- factor(as.character(msigdb_results[[cells]][[condition_name]][[gsea_name]]$ID),
                                                                                levels = unique(as.character(msigdb_results[[cells]][[condition_name]][[gsea_name]]$ID)))
            msigdb_results[[cells]][[condition_name]][[gsea_name]]$direction <- ifelse(msigdb_results[[cells]][[condition_name]][[gsea_name]]$NES > 0, "UP", "DOWN")
            msigdb_results[[cells]][[condition_name]][[gsea_name]]$direction <- factor(as.character(msigdb_results[[cells]][[condition_name]][[gsea_name]] $direction),
                                                                                       levels = c("UP", "DOWN"))

            #plot results

            msigplot_name <- paste(cells, names(deseq2.output[[cells]][i]), gsea_name, sep="_")
            msigplot[[msigplot_name]] <- plotMsigplot(msigdb_results[[cells]][[condition_name]][[gsea_name]],
                                                      msigplot_name,manual_color = c("red", "blue"))

        }


    }

}


heatmaplist.m <- marrangeGrob(grobs=msigplot, nrow=2, ncol=1)
ggsave(paste0(outdir,"GSEA.pdf"), heatmaplist.m, width=12, height=9)
saveRDS(msigdb_results, paste0(outdir, "msigdb_results.rds"))

# plot genes
assays(se)$RPKM <- normalizedRPKM(assays(se)$count, rowData(se)$size, log=FALSE)

expr <- assay(se,"RPKM")
rownames(expr) <- rowData(se)$symbol
genes_to_plot <- c("ZNF395","GLS","LCAT")
#genes_to_plot <- as.vector(strsplit(msigdb_results$A498$`Difference between \`shZNF395-sh1\` vs \`shNTC\``$`C5_GO:BP`$core_enrichment[1],"/")[[1]])

expr.short <- expr[rownames(expr) %in% genes_to_plot, ]

expr.long <- reshape2::melt(data.matrix(expr.short))
colnames(expr.long) <- c("gene","sample","rpkm")

expr.add <- cbind(expr.long, data.frame(colData(se))[expr.long$sample,])

my_comparisons <- list( c("shNTC", "shZNF395-sh1"), c("shNTC", "shZNF395-sh7"))

pdf("OUTPUT/rpkm.pdf",height=2.5)
ggplot(expr.add, aes(cell_line, rpkm, fill=Treatment)) +
    geom_boxplot(width = 0.5, position=position_dodge(0.5)) +
    geom_dotplot(binaxis = "y", stackdir = "center", dotsize=0.5, position=position_dodge(0.5)) +

    facet_wrap(~gene, scales = "free_y") +
    #facet_grid(~gene, scales = "free_y") +
    scale_fill_manual(values = c("darkgrey","red","darkorchid4")) +
    theme_classic()
dev.off()

compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="ZNF395" & expr.add$cell_line =="A498"), ], ref.group = "shNTC",
              method = "t.test")
compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="ZNF395" & expr.add$cell_line =="786O"), ], ref.group = "shNTC",
              method = "t.test")
compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="GLS" & expr.add$cell_line =="A498"), ], ref.group = "shNTC",
              method = "t.test")
compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="GLS" & expr.add$cell_line =="786O"), ], ref.group = "shNTC",
              method = "t.test")
compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="LCAT" & expr.add$cell_line =="A498"), ], ref.group = "shNTC",
              method = "t.test")
compare_means(rpkm ~ Treatment,  data = expr.add[which(expr.add$gene=="LCAT" & expr.add$cell_line =="786O"), ], ref.group = "shNTC",
              method = "t.test")

# plot hypoxia signature

GO_CC <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:CC") %>%
    dplyr::select(gs_name, gene_symbol)
GO_BP <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>%
    dplyr::select(gs_name, gene_symbol)
genesets <- list(Lombardi= data.frame(gene_id=as.vector(t(read.table("data/Lombardi.hypoxia.txt"))),
                                      weights=1),
                 GOCC_TRIGLYCERIDE_RICH_PLASMA_LIPOPROTEIN_PARTICLE = data.frame(
                     gene_id=GO_CC$gene_symbol[GO_CC$gs_name=="GOCC_TRIGLYCERIDE_RICH_PLASMA_LIPOPROTEIN_PARTICLE"],
                                                                                 weights=1),
                 GOBP_TRIGLYCERIDE_RICH_LIPOPROTEIN_PARTICLE_REMODELING = data.frame(
                     gene_id=GO_BP$gene_symbol[GO_BP$gs_name=="GOBP_TRIGLYCERIDE_RICH_LIPOPROTEIN_PARTICLE_REMODELING"],
                     weights=1),
                 GOBP_REGULATION_OF_PLASMA_LIPOPROTEIN_PARTICLE_LEVELS = data.frame(
                     gene_id=GO_BP$gene_symbol[GO_BP$gs_name=="GOBP_REGULATION_OF_PLASMA_LIPOPROTEIN_PARTICLE_LEVELS"],
                     weights=1),
                 GOBP_HIGH_DENSITY_LIPOPROTEIN_PARTICLE_ASSEMBLY = data.frame(
                     gene_id=GO_BP$gene_symbol[GO_BP$gs_name=="GOBP_HIGH_DENSITY_LIPOPROTEIN_PARTICLE_ASSEMBLY"],
                     weights=1)
                 )



plotlist <- list()

for (cell in unique(se$cell_line)){
    for (i in seq_len(length(genesets))) {

        score_name <- names(genesets)[i]
        gene_index <- na.omit(match(genesets[[i]]$gene_id, rownames(expr)))
        cell_index <- which(se$cell_line == cell)
        selected <- t(expr[gene_index,cell_index])

        Vehicle_index <- colnames(se)[which(se$Treatment == "shNTC" & se$cell_line == cell)]
        Vehicle <- colMeans(selected[Vehicle_index,])
        Vehicle_matrix <- matrix(Vehicle, nrow = nrow(selected), ncol=ncol(selected), byrow=T)
        logFC <- selected-Vehicle_matrix
        score <- pathwayscore_coeff_norm(t(logFC), colnames(logFC), genesets[[i]])

        table <- data.frame(cbind(colData(se[,cell_index]),score))
        dotplot <- ggplot(table, aes_string(x="Treatment", y = "score", fill="Treatment") ) +
            geom_boxplot(width = 0.5) +
            geom_dotplot(binaxis = "y", stackdir = "center") +
            scale_fill_manual(values=c("grey","red","darkorchid4")) + theme_classic() +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),plot.title = element_text(hjust = 0.5)) +
            ggtitle(paste(cell, score_name, "score")) + ylab ("average weighted logFC") +
            stat_compare_means(method = "t.test", comparisons = my_comparisons, method.args = list(alternative = "greater"))
        #+ facet_wrap(~ MEDIA)
        print(dotplot)
        plotlist[[i]]<- dotplot
    }
    ml <- marrangeGrob(plotlist, nrow=2, ncol=3)
    ggsave(paste0(outdir,cell,".logFC.pdf"), ml, width = 12, height = 8)

}

