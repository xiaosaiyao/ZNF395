library(rtracklayer)
library(Vennerable)
library(ChIPpeakAnno)

venn_cnt2venn <- function(venn_cnt){
    n <- which(colnames(venn_cnt)=="Counts") - 1
    SetNames=colnames(venn_cnt)[1:n]
    Weight=venn_cnt[,"Counts"]
    names(Weight) <- apply(venn_cnt[,1:n], 1, paste, collapse="")
    Venn(SetNames=SetNames, Weight=Weight)
}
# import bed
RCC394 <- import("data/RCC394.merged.bam.sort.bam.mapQ.bam.bed_vs_RCC395.merged.bam.sort.bam.mapQ.bam.bed_peaks.bed")
RCC412 <- import("data/RCC412.merged.bam.sort.bam.mapQ.bam.bed_vs_RCC400.merged.bam.sort.bam.mapQ.bam.bed_peaks.bed")

RCC398 <- import("data/RCC398.merged.bam.sort.bam.mapQ.bam.bed_vs_RCC399.merged.bam.sort.bam.mapQ.bam.bed_peaks.bed")
RCC413 <- import("data/RCC413.merged.bam.sort.bam.mapQ.bam.bed_vs_RCC414.merged.bam.sort.bam.mapQ.bam.bed_peaks.bed")

RCC394_minus_RCC412 <- RCC394[!RCC394 %over% RCC412]
RCC398_minus_RCC413 <- RCC398[!RCC398 %over% RCC413]
export(RCC398_minus_RCC413, "data/RCC398_minus_RCC413_peaks.bed")
export(RCC394_minus_RCC412, "data/RCC394_minus_RCC412_peaks.2.bed")


ZNF395_O786 <- RCC394_minus_RCC412
MYC_O786 <- import("data/RCC404.merged.bam.sort.bam.mapQ.bam.bed_vs_RCC400.merged.bam.sort.bam.mapQ.bam.bed_peaks.bed")
HIF2A_O786 <- import("data/HIF2a_786O.bed")

all_venn <- makeVennDiagram(list(ZNF395_O786, MYC_O786, HIF2A_O786),
                NameOfPeaks=c("ZNF395", "MYC", "HIF2a"))

all_venn  <- venn_cnt2venn(all_venn$vennCounts)

# download from CHK session of my UCSC browser
HIF1A_over_O786 <- import("data/HIF1A_over_786O.bed")

all_venn2 <- makeVennDiagram(list(ZNF395_O786, HIF1A_over_O786),
                            NameOfPeaks=c("ZNF395", "HIF1a"))

all_venn2  <- venn_cnt2venn(all_venn2$vennCounts)


pdf("OUTPUT/venn.pdf")
plot(all_venn)
plot(all_venn2)
dev.off()

