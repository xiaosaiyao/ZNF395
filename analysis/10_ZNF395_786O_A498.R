library(SummarizedExperiment)
library(MultiAssayExperiment)

se$treatment2 <- "shNTC"
se$treatment2[se$treatment != "non targeting control"] <- "shZNF395"

assay(se,1) <- as.matrix(assay(se,1))

# 786O and A498
diff_results_ZNF395 <- runDESeq2(
    se,
    groups="treatment2",
    comparisons=list(c("shZNF395", "shNTC")),
    annotation = "symbol", fname = "OUTPUT/ZNF395_deseq.Rmd",
    block = "cell_line"
)

library(msigdbr)
library(clusterProfiler)
library(ggplot2)
library(grid)
library(gridExtra)
msigdb_results <- list()
ml <- list()
msigdbr_show_species()
msigdbr_collections()
#Hallmark
categories <- c("C2_CP", "C2_CGP","H")

C2_CP <- list()
C2_CP[[1]] <- msigdbr(species = "Homo sapiens", category = ("C2"), subcategory = "CP")
C2_CP[[2]] <- msigdbr(species = "Homo sapiens", category = ("C2"), subcategory = "CP:BIOCARTA")
C2_CP[[3]] <- msigdbr(species = "Homo sapiens", category = ("C2"), subcategory = "CP:KEGG")
C2_CP[[4]]<- msigdbr(species = "Homo sapiens", category = ("C2"), subcategory = "CP:PID")
C2_CP[[5]] <- msigdbr(species = "Homo sapiens", category = ("C2"), subcategory = "CP:REACTOME")
C2_CP <- do.call(rbind, C2_CP)

outdir <- "OUTPUT/"
for (category in "C2_CP") {

    if (category == "C2_CP"){
        m_t2g <- C2_CP}
    else if (category == "C2_CGP") {
        m_t2g <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")
    }
    else if (category == "H") {
        m_t2g <- msigdbr(species = "Homo sapiens", category = "H")
    }

    m_t2g <- m_t2g[,c("gs_name", "ensembl_gene")]
    msigdb_results <- list()
    msigplot <- list()

    for (i in 1:length(diff_results_ZNF395)) {
        data1 <- diff_results_ZNF395[[i]]$LogFC
        names(data1) <- rownames(diff_results_ZNF395[[i]])
        data1 <- sort(data1, decreasing = TRUE)
        data1_clean <- data1[which(!is.na(names(data1)))]
        data1_clean <- data1_clean[which(!duplicated(names(data1)))]
        message(paste("analyzing", category))
        msigdb <- GSEA(data1_clean, TERM2GENE = m_t2g, pvalueCutoff = 0.05, pAdjustMethod = "none")
        msigdb_results[[category]][[i]] <- msigdb@result[order(msigdb@result$NES), ]
        msigdb_results[[category]][[i]] <-
            rbind(head(msigdb_results[[category]][[i]], 30), tail(msigdb_results[[category]][[i]], 30))
        msigdb_results[[category]][[i]]$ID = factor(as.character(msigdb_results[[category]][[i]]$ID),
                                                       levels = unique(as.character(msigdb_results[[category]][[i]]$ID)))
        msigdb_results[[category]][[i]]$direction = ifelse(msigdb_results[[category]][[i]]$NES > 0, "UP", "DOWN")
        msigdb_results[[category]][[i]]$direction = factor(as.character(msigdb_results[[category]][[i]]$direction),
                                                              levels = c("UP", "DOWN"))

        #plot results

        msigplot[[i]] <- plotMsigplot(msigdb_results[[category]][[i]], "shZNF395.vs.shNC", manual_color = c("red", "blue"))

    }
    saveRDS(msigdb_results, paste0(outdir, category, ".msigdb_results.rds"))

    ml[[category]] <- marrangeGrob(grobs = msigplot,
                                      nrow = 1,
                                      ncol = 1,
                                      top = textGrob(paste(category)))

    ggsave(paste0(outdir,"GSEA.", category,".pdf"),
           ml[[category]], width = 7, height = 6)
}



saveRDS(msigdb_results, paste0(outdir, "msigdb_results.rds"))


# integrate with HIF1a data


# exclude first sample because HIF1a is not overexpressed
HIF1a  <- HIF1a [,-1]

# exclude HIF2a
HIF1a  <- HIF1a [, c(-3,-4,-5)]

HIF1a_v2 <- HIF1a
assay(HIF1a_v2,1) <- as.matrix(assay(HIF1a_v2,1))
diff_results_HIF1a <- runDESeq2(
    HIF1a_v2,
    groups="transfection",
    comparisons=list(c("HIF-1a (pRRL-HIF-1a)", "control (pRRL)")),
    annotation = "symbol", fname = "OUTPUT/786O_HIF1a.Rmd"
)

results_HIF1a <- diff_results_HIF1a$`Difference between \`HIF-1a (pRRL-HIF-1a)\` vs \`control (pRRL)\``
results_HIF1a_sig <- results_HIF1a[which(results_HIF1a$PValue <0.05),]
results_HIF1a_up <- results_HIF1a_sig[which(results_HIF1a_sig$LogFC > 0.5),]
View(data.frame(results_HIF1a))

results_ZNF395 <- diff_results_ZNF395$`Difference between \`shZNF395\` vs \`shNTC\``
View(data.frame(results_ZNF395))
results_ZNF395_sig <- results_ZNF395[which(results_ZNF395$PValue <0.05),]
results_ZNF395_down <- results_ZNF395_sig[which(results_ZNF395_sig$LogFC < -0.5),]

venn <- eulerr::euler(list(ZNF395 = results_ZNF395_down$symbol, HIF1a=results_HIF1a_up$symbol))
plot(venn, quantities = TRUE)

