library(GEOquery)
library(limma)
library(affy)


gset <- getGEO("GSE11904", GSEMatrix =TRUE )# , getGPL=FALSE)
eset <- gset[[1]]

exprs(eset) <- log2(exprs(eset) + 1)
exprs(eset) <- normalizeBetweenArrays(exprs(eset), method="quantile")

group <- pData(eset)$HIF
group <- make.names(group)
group <- factor(group)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
design





fit <- lmFit(eset, design)

# HIF1 and 2a vs neg
contrast.matrix <- makeContrasts(`HIF.1...HIF..2` - Negative, levels=design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

results <- topTable(fit2, adjust="fdr", number=Inf)
ZNF395_id <- fData(eset)$ID[which(fData(eset)$`Gene Symbol` == "ZNF395")]
results[ZNF395_id,]

# HIF2a vs neg
contrast.matrix <- makeContrasts(`HIF.2` - Negative, levels=design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

results <- topTable(fit2, adjust="fdr", number=Inf)
ZNF395_id <- fData(eset)$ID[which(fData(eset)$`Gene Symbol` == "ZNF395")]
results[ZNF395_id,]



colData <- data.frame(pData(eset))
colData$ZNF395 <- exprs(eset)[ZNF395_id,rownames(colData)]

library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
plot1 <- ggplot(colData, aes(x=HIF.ch1, y=ZNF395, col=HIF.ch1)) +
        geom_quasirandom(dodge.width=0.75, size=1)  +
        geom_boxplot(outlier.shape = NA, alpha=.5)  + ylab("relative expression") +
        ggtitle("ZNF395")+
        theme_pubr() + #ylim(0,60) +
        theme(plot.title = element_text(hjust = 0.5), axis.title.x = element_blank(),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        stat_compare_means(comparisons = list(  c("HIF-1 + HIF-2", "Negative"),
                                                c("HIF-2", "Negative")
                                                ), method = "t.test")



ggsave( "OUTPUT/HIF1a.expression.pdf", plot1, height = 4, width = 2.5)
