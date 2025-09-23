library(ggplot2)
library(ggpubr)
library(ggbeeswarm)
library(ggpubr)


TCGA <- TCGA[,which(TCGA$indication == "KIRC")]


#add VHL status
library(cBioPortalData)
cbio <- cBioPortal(
    hostname = "www.cbioportal.org",
    protocol = "https",
    api. = "/api/v2/api-docs"
)

studies <- getStudies(cbio)
id <- molecularProfiles(api = cbio, studyId = "kirc_tcga_pub")
status <- getDataByGenes(
    api = cbio,
    studyId = "kirc_tcga",
    genes = c("VHL"),
    by = "hugoGeneSymbol",
    molecularProfileIds = "kirc_tcga_gistic"
)


colData(TCGA)$VHL_status_numeric <- status$kirc_tcga_gistic$value[match(colData(TCGA)$sample_id,status$kirc_tcga_gistic$sampleId )]

colData(TCGA)$VHL_status <- NA
colData(TCGA)$VHL_status[colData(TCGA)$VHL_status_numeric==-2] <- "Deep Deletion"
colData(TCGA)$VHL_status[colData(TCGA)$VHL_status_numeric==-1] <- "Shallow Deletion"
colData(TCGA)$VHL_status[colData(TCGA)$VHL_status_numeric==0] <- "Diploid"
colData(TCGA)$VHL_status[colData(TCGA)$VHL_status_numeric==1] <- "Gain"


assay(TCGA, "RPKM") <- normalizedRPKM(assay(TCGA, "count"), sizes=rowData(TCGA)$size,log=FALSE)

log.expr <- as.matrix(assay(TCGA,"RPKM"))
rownames(log.expr) <- rowData(TCGA)$symbol


table <- data.frame(colData(TCGA))
table$ZNF395 <- assay(TCGA, "rpkm")["ENSG00000186918",]
table$MYC <- assay(TCGA, "rpkm")["ENSG00000136997",]


# remove samples without VHL status
table <- table[ !is.na(table$VHL_status),]

pdf("OUTPUT/ZNF395_vs_VHL_status.pdf", height=4, width=4)

ggplot(data.frame(table),aes(x= reorder(VHL_status, ZNF395, FUN = median), y=ZNF395)) +
    geom_boxplot(outliers = FALSE) + geom_quasirandom(dodge.width=0.75, size=0.2) +
    ggtitle("ZNF395") + theme_classic() +
    xlab("VHL status") +
    theme(plot.title = element_text(hjust = 0.5),axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

dev.off()

assay(TCGA) <- as.matrix(assay(TCGA))

TCGA <- TCGA[, !is.na(TCGA$VHL_status)]
results <- runDESeq2(TCGA,
                     groups = "VHL_status",
                     comparisons = list(c("Shallow Deletion","Diploid"),
                                        c("Deep Deletion","Diploid"),
                                        c("Shallow Deletion","Gain"),
                                        c("Deep Deletion","Gain")),
                     annotation = "symbol", save.all = FALSE,
                     fname = "OUTPUT/TCGA_VHL.Rmd")
