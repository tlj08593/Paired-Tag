library(tidyverse)
library(Pando)
library(ChIPseeker)
library(rGREAT)
library(cisTopic)
library(ggplot2)
library(ggpubr)
library(ggsignif)
library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(GenomicRanges)
library(EnsDb.Mmusculus.v79)
library(ggplot2)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Mmusculus.UCSC.mm10)
library(patchwork)
library(tidyr)
library(tidydr)
library(stringr)
library(monocle)
library(plyr)
setwd("D:/Project/Paired-tag/18.Mito2Meiosis/2.Peak.Cluster/")
rna_meta <- read.csv("D:/Project/Paired-tag/RNA_meta.csv",row.names = 1)
####H3K27ac####
counts <- Read10X("2.result/2.8CellType/2.Result/1.Dimreduce/2.FilterPeaks/version2/0.Merge/1.Mtx/1.H3K27ac/Merge.Q10_rmdup_sorted_sorted_mtx3")
counts <- counts[which(rowSums(counts)!=0),]
counts <- counts[!grepl('^(JH|GL|MT)', rownames(counts)), ]
min(colSums(counts));median(colSums(counts));max(colSums(counts));nrow(counts);ncol(counts) 
H3K27ac <- CreateSeuratObject(
  counts = counts,
  assay = 'peaks',
  project = 'H3K27ac',
  min.cells = 1
)
meta <- H3K27ac@meta.data
common_cells <- intersect(colnames(H3K27ac), rownames(rna_meta))
H3K27ac$celltype <- NA
H3K27ac$celltype.L2 <- NA
H3K27ac$celltype[match(common_cells, colnames(H3K27ac))] <- rna_meta[common_cells, "celltype"]
H3K27ac$celltype.L2[match(common_cells, colnames(H3K27ac))] <- rna_meta[common_cells, "sub_celltype"]
table(H3K27ac$celltype)
table(H3K27ac$celltype.L2)

H3K27ac <- RunTFIDF(H3K27ac)
######################################### h3k4me1############################
counts <- Read10X("2.result/2.8CellType/2.Result/1.Dimreduce/2.FilterPeaks/version2/0.Merge/1.Mtx/5.H3K4me1/Merge.Q10_rmdup_sorted_sorted_mtx3")
counts <- counts[which(rowSums(counts)!=0),]
counts <- counts[!grepl('^(JH|GL|MT)', rownames(counts)), ]
cbind(colnames(counts),rownames(rna_meta)[which(rna_meta$histone=='H3K4me1')])
min(colSums(counts));median(colSums(counts));max(colSums(counts));nrow(counts);ncol(counts)
H3K4me1 <- CreateSeuratObject(
  counts = counts,
  assay = 'peaks',
  project = 'H3K4me1',
  min.cells = 1
)
meta <- H3K4me1@meta.data
common_cells <- intersect(colnames(H3K4me1), rownames(rna_meta))
H3K4me1$celltype <- NA
H3K4me1$celltype.L2 <- NA
H3K4me1$celltype[match(common_cells, colnames(H3K4me1))] <- rna_meta[common_cells, "celltype"]
H3K4me1$celltype.L2[match(common_cells, colnames(H3K4me1))] <- rna_meta[common_cells, "sub_celltype"]
table(H3K4me1$celltype);table(H3K4me1$celltype.L2)

H3K4me1 <- RunTFIDF(H3K4me1)
######################################### h3k4me3#####################
counts <- Read10X("2.result/2.8CellType/2.Result/1.Dimreduce/2.FilterPeaks/version2/0.Merge/1.Mtx/4.H3K4me3/Merge.Q10_rmdup_sorted_sorted_mtx3")
counts <- counts[which(rowSums(counts)!=0),]
counts <- counts[!grepl('^(JH|GL|MT)', rownames(counts)), ]
cbind(colnames(counts),rownames(rna_meta)[which(rna_meta$histone=='H3K4me3')])
min(colSums(counts));median(colSums(counts));max(colSums(counts));nrow(counts);ncol(counts)
H3K4me3 <- CreateSeuratObject(
  counts = counts,
  assay = 'peaks',
  project = 'H3K4me3',
  min.cells = 1
)
meta <- H3K4me3@meta.data
common_cells <- intersect(colnames(H3K4me3), rownames(rna_meta))
H3K4me3$celltype <- NA
H3K4me3$celltype.L2 <- NA
H3K4me3$celltype[match(common_cells, colnames(H3K4me3))] <- rna_meta[common_cells, "celltype"]
H3K4me3$celltype.L2[match(common_cells, colnames(H3K4me3))] <- rna_meta[common_cells, "sub_celltype"]
table(H3K4me3$celltype);table(H3K4me3$celltype.L2)

H3K4me3 <- RunTFIDF(H3K4me3)
#####h3k27me3####
counts <- Read10X("2.result/2.8CellType/2.Result/1.Dimreduce/2.FilterPeaks/version2/0.Merge/1.Mtx/2.H3K27me3/Merge.Q10_rmdup_sorted_sorted_mtx3")
counts <- counts[which(rowSums(counts)!=0),]
counts <- counts[!grepl('^(JH|GL|MT)', rownames(counts)), ]
cbind(colnames(counts),rownames(rna_meta)[which(rna_meta$histone=='H3K27me3')])
min(colSums(counts));median(colSums(counts));max(colSums(counts));nrow(counts);ncol(counts)

H3K27me3 <- CreateSeuratObject(
  counts = counts,
  assay = 'peaks',
  project = 'H3K27me3',
  min.cells = 1
)
meta <- H3K27me3@meta.data
common_cells <- intersect(colnames(H3K27me3), rownames(rna_meta))
H3K27me3$celltype <- NA
H3K27me3$celltype.L2 <- NA
H3K27me3$celltype[match(common_cells, colnames(H3K27me3))] <- rna_meta[common_cells, "celltype"]
H3K27me3$celltype.L2[match(common_cells, colnames(H3K27me3))] <- rna_meta[common_cells, "sub_celltype"]
table(H3K27me3$celltype);table(H3K27me3$celltype.L2)

H3K27me3 <- RunTFIDF(H3K27me3)

marks <- list(
  H3K27ac = H3K27ac,
  H3K4me1 = H3K4me1,
  H3K4me3 = H3K4me3,
  H3K27me3 = H3K27me3
)

marks$H3K27ac[['peaks_bin']] <- CreateAssayObject((marks$H3K27ac[['peaks']]$data > 0)*1)
marks$H3K27me3[['peaks_bin']] <- CreateAssayObject((marks$H3K27me3[['peaks']]$data > 0)*1)
marks$H3K4me3[['peaks_bin']] <- CreateAssayObject((marks$H3K4me3[['peaks']]$data > 0)*1)
marks$H3K4me1[['peaks_bin']] <- CreateAssayObject((marks$H3K4me1[['peaks']]$data > 0)*1)

H3K27ac_cluster_agg <- t(marks$H3K27ac@assays$peaks_bin$counts)
H3K27ac_cluster_agg <- as.matrix(H3K27ac_cluster_agg)
H3K27ac_cluster_max <- colMaxs(H3K27ac_cluster_agg)
H3K27ac_cluster_num <- colSums2((H3K27ac_cluster_agg>0)*1)

H3K27me3_cluster_agg <- t(marks$H3K27me3@assays$peaks_bin$counts)
H3K27me3_cluster_agg <- as.matrix(H3K27me3_cluster_agg)
H3K27me3_cluster_max <- colMaxs(H3K27me3_cluster_agg)
H3K27me3_cluster_num <- colSums2((H3K27me3_cluster_agg>0)*1)

H3K4me3_cluster_agg <- t(marks$H3K4me3@assays$peaks_bin$counts)
H3K4me3_cluster_agg <- as.matrix(H3K4me3_cluster_agg)
H3K4me3_cluster_max <- colMaxs(H3K4me3_cluster_agg)
H3K4me3_cluster_num <- colSums2((H3K4me3_cluster_agg>0)*1)

H3K4me1_cluster_agg <- t(marks$H3K4me1@assays$peaks_bin$counts)
H3K4me1_cluster_agg <- as.matrix(H3K4me1_cluster_agg)
H3K4me1_cluster_max <- colMaxs(H3K4me1_cluster_agg)
H3K4me1_cluster_num <- colSums2((H3K4me1_cluster_agg>0)*1)

H3K27ac_cluster_peaks <- H3K27ac_cluster_agg[, H3K27ac_cluster_num>5]
H3K27me3_cluster_peaks <- H3K27me3_cluster_agg[,H3K27me3_cluster_num>5]
H3K4me3_cluster_peaks <- H3K4me3_cluster_agg[, H3K4me3_cluster_num>5]
H3K4me1_cluster_peaks <- H3K4me1_cluster_agg[, H3K4me1_cluster_num>5]

#### Match all 4 marks ####
convert_colnames_to_granges <- function(mat) {
  StringToGRanges(data.frame(ranges = colnames(mat)), sep = c(":", "-"))
}

colnames(H3K27ac_cluster_peaks) <- paste0("chr",colnames(H3K27ac_cluster_peaks))
colnames(H3K27me3_cluster_peaks) <- paste0("chr",colnames(H3K27me3_cluster_peaks))
colnames(H3K4me3_cluster_peaks) <- paste0("chr",colnames(H3K4me3_cluster_peaks))
colnames(H3K4me1_cluster_peaks) <- paste0("chr",colnames(H3K4me1_cluster_peaks))

H3K27ac_peak_ranges <- convert_colnames_to_granges(H3K27ac_cluster_peaks)
H3K27me3_peak_ranges <- convert_colnames_to_granges(H3K27me3_cluster_peaks)
H3K4me3_peak_ranges <- convert_colnames_to_granges(H3K4me3_cluster_peaks)
H3K4me1_peak_ranges <- convert_colnames_to_granges(H3K4me1_cluster_peaks)

K27_olaps <- findOverlaps(H3K27ac_peak_ranges, H3K27me3_peak_ranges)
Kme_olaps <- findOverlaps(H3K4me3_peak_ranges, H3K27me3_peak_ranges)
prom_olaps <- findOverlaps(H3K27ac_peak_ranges, H3K4me3_peak_ranges)
active_enh_olaps <- findOverlaps(H3K27ac_peak_ranges, H3K4me1_peak_ranges)
poised_enh_olaps <- findOverlaps(H3K27me3_peak_ranges, H3K4me1_peak_ranges)
active_prom_olaps <- findOverlaps(H3K4me3_peak_ranges, H3K4me1_peak_ranges)

convert_colnames_to_granges <- function(mat) {
  StringToGRanges(data.frame(ranges = mat), sep = c(":", "-"))
}

K27_olaps_tbl <- tibble(
  H3K27ac = colnames(H3K27ac_cluster_peaks)[queryHits(K27_olaps)],
  H3K27me3 = colnames(H3K27me3_cluster_peaks)[subjectHits(K27_olaps)]
)
K27_olaps_tbl$K27_isect <- GRangesToString(pintersect(convert_colnames_to_granges(K27_olaps_tbl$H3K27ac), convert_colnames_to_granges(K27_olaps_tbl$H3K27me3)))
K27_olaps_tbl$K27_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", K27_olaps_tbl$K27_isect)

Kme_olaps_tbl <- tibble(
  H3K4me3 = colnames(H3K4me3_cluster_peaks)[queryHits(Kme_olaps)],
  H3K27me3 = colnames(H3K27me3_cluster_peaks)[subjectHits(Kme_olaps)]
)
Kme_olaps_tbl$Kme_isect <- GRangesToString(pintersect(convert_colnames_to_granges(Kme_olaps_tbl$H3K4me3), convert_colnames_to_granges(Kme_olaps_tbl$H3K27me3)))
Kme_olaps_tbl$Kme_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", Kme_olaps_tbl$Kme_isect)

prom_olaps_tbl <- tibble(
  H3K27ac = colnames(H3K27ac_cluster_peaks)[queryHits(prom_olaps)],
  H3K4me3 = colnames(H3K4me3_cluster_peaks)[subjectHits(prom_olaps)]
)
prom_olaps_tbl$prom_isect <- GRangesToString(pintersect(convert_colnames_to_granges(prom_olaps_tbl$H3K27ac), convert_colnames_to_granges(prom_olaps_tbl$H3K4me3)))
prom_olaps_tbl$prom_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", prom_olaps_tbl$prom_isect)

active_enh_olaps_tbl <- tibble(
  H3K27ac = colnames(H3K27ac_cluster_peaks)[queryHits(active_enh_olaps)],
  H3K4me1 = colnames(H3K4me1_cluster_peaks)[subjectHits(active_enh_olaps)]
)
active_enh_olaps_tbl$active_enh_isect <- GRangesToString(pintersect(convert_colnames_to_granges(active_enh_olaps_tbl$H3K27ac), convert_colnames_to_granges(active_enh_olaps_tbl$H3K4me1)))
active_enh_olaps_tbl$active_enh_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", active_enh_olaps_tbl$active_enh_isect)

poised_enh_olaps_tbl <- tibble(
  H3K27me3 = colnames(H3K27me3_cluster_peaks)[queryHits(poised_enh_olaps)],
  H3K4me1 = colnames(H3K4me1_cluster_peaks)[subjectHits(poised_enh_olaps)]
)
poised_enh_olaps_tbl$poised_enh_isect <- GRangesToString(pintersect(convert_colnames_to_granges(poised_enh_olaps_tbl$H3K27me3), convert_colnames_to_granges(poised_enh_olaps_tbl$H3K4me1)))
poised_enh_olaps_tbl$poised_enh_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", poised_enh_olaps_tbl$poised_enh_isect)

active_prom_olaps_tbl <- tibble(
  H3K4me3 = colnames(H3K4me3_cluster_peaks)[queryHits(active_prom_olaps)],
  H3K4me1 = colnames(H3K4me1_cluster_peaks)[subjectHits(active_prom_olaps)]
)
active_prom_olaps_tbl$active_prom_isect <- GRangesToString(pintersect(convert_colnames_to_granges(active_prom_olaps_tbl$H3K4me3), convert_colnames_to_granges(active_prom_olaps_tbl$H3K4me1)))
active_prom_olaps_tbl$active_prom_isect <- gsub("^(chr[^:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", active_prom_olaps_tbl$active_prom_isect)

all_olap_tbl <- K27_olaps_tbl %>% 
  full_join(Kme_olaps_tbl, multiple='all') %>% 
  full_join(prom_olaps_tbl, multiple='all') %>% 
  full_join(active_enh_olaps_tbl, multiple='all') %>%
  full_join(poised_enh_olaps_tbl, multiple='all') %>%
  full_join(active_prom_olaps_tbl, multiple='all') %>%
  full_join(tibble(H3K27ac=colnames(H3K27ac_cluster_peaks))) %>% 
  full_join(tibble(H3K27me3=colnames(H3K27me3_cluster_peaks))) %>% 
  full_join(tibble(H3K4me3=colnames(H3K4me3_cluster_peaks))) %>%
  full_join(tibble(H3K4me1=colnames(H3K4me1_cluster_peaks))) 


all_olap_tbl <- all_olap_tbl %>%
  mutate(region_status=case_when(
    !is.na(K27_isect) & !is.na(Kme_isect) & is.na(H3K4me1)   ~ 'H3K4me3/H3K27ac/H3K27me3',
    !is.na(active_enh_isect) & !is.na(K27_isect)  & is.na(H3K4me3)~ 'H3K4me1/H3K27ac/H3K27me3',
    !is.na(active_prom_isect) & !is.na(Kme_isect)  & is.na(H3K27ac) ~ 'H3K4me1/H3K4me3/H3K27me3',
    !is.na(active_prom_isect) & !is.na(active_enh_isect) & is.na(H3K27me3) ~ 'H3K4me1/H3K27ac/H3K4me3',
    !is.na(K27_isect) ~ 'K27ac_K27me3',
    !is.na(Kme_isect) ~ 'K4me3_K27me3',
    !is.na(prom_isect) ~ 'K27ac_K4me3',
    !is.na(active_enh_isect) ~ 'K4me1_K27ac',
    !is.na(poised_enh_isect) ~ 'K4me1_K27me3',
    !is.na(active_prom_isect) ~ 'K4me1_K4me3',
    !is.na(H3K27ac) ~ 'H3K27ac',
    !is.na(H3K27me3) ~ 'H3K27me3',
    !is.na(H3K4me3) ~ 'H3K4me3',
    !is.na(H3K4me1) ~ 'H3K4me1'
  )) %>% 
  mutate(repr_region=case_when(
    !is.na(K27_isect) ~ K27_isect,
    !is.na(Kme_isect) ~ Kme_isect,
    !is.na(prom_isect) ~ prom_isect,
    !is.na(active_enh_isect) ~ active_enh_isect,
    !is.na(poised_enh_isect) ~ poised_enh_isect,
    !is.na(active_prom_isect) ~ active_prom_isect,
    !is.na(H3K27ac) ~ H3K27ac,
    !is.na(H3K27me3) ~ H3K27me3,
    !is.na(H3K4me3) ~ H3K4me3,
    !is.na(H3K4me1) ~ H3K4me1
  ))

all_olap_tbl$region_name <- paste0(all_olap_tbl$region_status, '_', 1:nrow(all_olap_tbl))


H3K27ac_common_peaks <- H3K27ac_cluster_peaks
colnames(H3K27ac_common_peaks) <- all_olap_tbl$region_name[match(colnames(H3K27ac_cluster_peaks), all_olap_tbl$H3K27ac)]

H3K4me1_common_peaks <- H3K4me1_cluster_peaks
colnames(H3K4me1_common_peaks) <- all_olap_tbl$region_name[match(colnames(H3K4me1_cluster_peaks), all_olap_tbl$H3K4me1)]

H3K27me3_common_peaks <- H3K27me3_cluster_peaks
colnames(H3K27me3_common_peaks) <- all_olap_tbl$region_name[match(colnames(H3K27me3_cluster_peaks), all_olap_tbl$H3K27me3)]

H3K4me3_common_peaks <- H3K4me3_cluster_peaks
colnames(H3K4me3_common_peaks) <- all_olap_tbl$region_name[match(colnames(H3K4me3_cluster_peaks), all_olap_tbl$H3K4me3)]


all_cluster_peaks <- rbind.fill.matrix(H3K27ac_common_peaks,H3K4me1_common_peaks,H3K27me3_common_peaks,H3K4me3_common_peaks)
all_cluster_peaks[is.na(all_cluster_peaks)] <- 0

rownames(all_cluster_peaks) <- c(
  paste0('H3K27ac_', rownames(H3K27ac_common_peaks)), 
  paste0('H3K4me1_', rownames(H3K4me1_common_peaks)),
  paste0('H3K27me3_', rownames(H3K27me3_common_peaks)), 
  paste0('H3K4me3_', rownames(H3K4me3_common_peaks))
)
nrow(all_cluster_peaks);ncol(all_cluster_peaks)

all_cluster_peaks <- Matrix::Matrix(all_cluster_peaks, sparse=T)
nrow(all_cluster_peaks);ncol(all_cluster_peaks)
saveRDS(all_cluster_peaks, "combined_peaks.matrix.rds")

all_peaks_srt <- CreateSeuratObject(scale(all_cluster_peaks))

all_peaks_srt <- all_peaks_srt %>% 
  FindVariableFeatures() %>% 
  ScaleData(vars.to.regress='nFeature_RNA') %>% 
  RunPCA()

ElbowPlot(all_peaks_srt)
all_peaks_srt <- all_peaks_srt %>% 
  RunUMAP(dims=1:5)

all_peaks_srt <- all_peaks_srt %>% FindNeighbors(dims=1:5)
all_peaks_srt <- all_peaks_srt %>% FindClusters(resolution = 0.3)

DimPlot(all_peaks_srt, raster=F, label=T,group.by = 'seurat_clusters')