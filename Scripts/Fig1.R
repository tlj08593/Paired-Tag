library(Seurat)
library(stringr)
library(scRNAtoolVis)
library(ggplot2)
library(ggpubr)
library(DoubletFinder)
library(dplyr)
library(patchwork)

rna_path_1<-"D:/Project/Paired-tag/00.Data/respectively/cutoff300/FirstThree/RNA_merge"
rna_path_2<-"D:/Project/Paired-tag/00.Data/respectively/cutoff300/SecondThree/RNA_merge"

sce1 = CreateSeuratObject(counts = Read10X(rna_path_1),
                           min.cells = 0,
                           min.features = 0,
                           assay = "RNA")
cellid <- colnames(sce1)
sce1$time <- str_extract(cellid, "(\\d{2})$") 
sce1$time <- ifelse(sce1$time %in% c("01", "02", "03"), "p12",
                     ifelse(sce1$time %in% c("04", "05", "06"), "p18",
                            ifelse(sce1$time %in% c("07", "08", "09"), "p25", "adult")))

sce1$histone<- str_extract(cellid, "(\\d{2})$")
sce1$histone <- ifelse(sce1$histone %in% c("01", "04", "07","10"), "H3K27me3",
                      ifelse(sce1$histone %in% c("02", "05", "08","11"), "H3K27ac", "H3K4me3"))


sce2 = CreateSeuratObject(counts = Read10X(rna_path_2),
                         min.cells = 0,
                         min.features = 0,
                         assay = "RNA")
cellid<-colnames(sce2)
sce2$time <- str_extract(cellid, "(\\d{2})$") 
sce2$time <- ifelse(sce2$time %in% c("01", "05", "09"), "p12",
                   ifelse(sce2$time %in% c("02", "06", "10"), "p18",
                          ifelse(sce2$time %in% c("03", "07", "11"), "p25", "adult")))

sce2$histone<- str_extract(cellid, "(\\d{2})$")
sce2$histone <- ifelse(sce2$histone %in% c("01", "02", "03","04"), "H3K9me3",
                       ifelse(sce2$histone %in% c("05", "06", "07","08"), "H3K9ac", "H3K4me1"))


####merge####
combine = merge(sce1,y = sce2)
meta <- combine@meta.data
combine$library <- strsplit(colnames(combine),split = ':') %>% sapply(function(x) x[1])
combine$library[which(combine$library %in% c('01','02','03','04','05','06','07','08','09','10','11'))] <- 'First'
combine$library[which(combine$library %in% c('12','13','14','15','16','17','18','19','20','21'))] <- 'Second'
combine[["percent.mt"]] <- PercentageFeatureSet(
  combine,
  pattern = "^Mt-"
)
ncol(combine)
combine <- subset(
  combine,
  percent.mt <= 5
)
pt.s <- combine
pt.s <- NormalizeData(pt.s, normalization.method="LogNormalize",scale.factor = 10000)
pt.s <- FindVariableFeatures(pt.s, selection.method="vst", nfeatures=2000)
pt.s <- ScaleData(pt.s,features = VariableFeatures(pt.s))
pt.s <- RunPCA(pt.s, features = VariableFeatures(object = pt.s))
ElbowPlot(pt.s, ndims = 20)
pc.use<-c(1:10)
k=50
pt.s <- FindNeighbors(pt.s,k.param = k,dims = pc.use)
pt.s <- FindClusters(pt.s,resolution = 0.3,algorithm = 2)
pt.s <- RunUMAP(pt.s, dims = pc.use, metric = "correlation", 
                min.dist = 0.2, local.connectivity=2, spread=2, seed.use=131, n.neighbors = 50, 
                uwot.sgd=TRUE, verbose=TRUE)
DimPlot(pt.s,group.by = 'time')
DimPlot(pt.s,group.by = 'seurat_clusters')

####Doublet####
scRNA_harmony <- pt.s
scRNA_harmony[['RNA']] <- JoinLayers(scRNA_harmony[['RNA']])
sweep.res.list <- paramSweep(scRNA_harmony, PCs = 1:10, sct = F)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE) 
bcmvn <- find.pK(sweep.stats) 
mpK <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric()
annotations <- scRNA_harmony@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)  
DoubletRate = 0.075
nExp_poi <- round(DoubletRate*length(scRNA_harmony$seurat_clusters))  
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
colnames(scRNA_harmony@meta.data)
scRNA_harmony <- doubletFinder(scRNA_harmony, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi, reuse.pANN = FALSE, sct = F)
scRNA_harmony <- doubletFinder(scRNA_harmony, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = F)
colnames(scRNA_harmony@meta.data)
scRNA_harmony@meta.data[,"DF_hi.lo"] <- scRNA_harmony@meta.data$DF.classifications_0.25_0.3_921
scRNA_harmony@meta.data$DF_hi.lo[which(scRNA_harmony@meta.data$DF_hi.lo == "Doublet" & scRNA_harmony@meta.data$DF.classifications_0.25_0.3_714 == "Singlet")] <- "Doublet-Low Confidience"
scRNA_harmony@meta.data$DF_hi.lo[which(scRNA_harmony@meta.data$DF_hi.lo == "Doublet")] <- "Doublet-High Confidience"
table(scRNA_harmony@meta.data$DF_hi.lo)
DimPlot(scRNA_harmony, reduction = "umap", group.by ="DF_hi.lo",cols =c("red","gold","black"))
saveRDS(scRNA_harmony$DF_hi.lo, file = "DoubleInfo.rds")
DoubleInfo <- readRDS("DoubleInfo.rds")
DoubleInfo <- as.data.frame(DoubleInfo)
table(DoubleInfo)
cbind(colnames(pt.s),rownames(DoubleInfo))
identical(colnames(pt.s),rownames(DoubleInfo))
pt.s$Doublet <- DoubleInfo$DoubleInfo
pt.s <- subset(pt.s,subset=Doublet!='Doublet-High Confidience')
table(pt.s$Doublet)

####Somatic####
sce <- pt.s
sce[['RNA']] <- JoinLayers(sce[['RNA']])
counts <- sce@assays$RNA$counts
FilterSample <- function(Counts){
  scRNA <- CreateSeuratObject(counts = counts)
  scRNA <- NormalizeData(scRNA, normalization.method = "LogNormalize", scale.factor = 10000, verbose = F)
  scRNA <- ScaleData(scRNA, features = rownames(scRNA),verbose = F)
  Somatic.Genes <- c(somatic.markers)
  scRNA <- AddModuleScore(object = scRNA,features = list(Somatic.Genes),name = "Somatic.Genes")
  meta.control <- FetchData(scRNA,vars = c("Somatic.Genes1"))
  colnames(meta.control) <- c("Somatic.Genes")
  filter.names <- rownames(meta.control)[which(meta.control$Somatic.Genes > (mean(meta.control$Somatic.Genes) + 1.5*sd(meta.control$Somatic.Genes)))]
  print(filter.names)
  Counts <- Counts[,colnames(Counts) %in% setdiff(rownames(meta.control),filter.names)]
  return(Counts)
}
Counts.Filter <- FilterSample(counts)
Counts.Filter.names <- setdiff(colnames(counts),colnames(Counts.Filter))
somatic_indices <- rownames(sce@meta.data) %in% Counts.Filter.names
sce$type<-NA
sce$type[somatic_indices] <- 'Somatic'
sce$type[!somatic_indices] <- 'Germ'
table(sce$type,sce$time)
DimPlot(sce,group.by = 'type')
pt.s$type <- sce$type
saveRDS(pt.s,"germ_somatic.rds")
pt.s <- subset(pt.s,subset=type=='Germ')

####Integrate####
sce1 <- subset(pt.s,subset = library=='First')
sce1 <- GetAssayData(sce1,layer = "counts")
sce2 <- subset(pt.s,subset = library=='Second')
sce2 <- GetAssayData(sce2,layer = "counts")

sce1 = CreateSeuratObject(counts = sce1,
                          min.cells = 0,
                          min.features = 0,
                          assay = "RNA")
cellid <- colnames(sce1)
sce1$time <- str_extract(cellid, "(\\d{2})$") 
sce1$time <- ifelse(sce1$time %in% c("01", "02", "03"), "p12",
                    ifelse(sce1$time %in% c("04", "05", "06"), "p18",
                           ifelse(sce1$time %in% c("07", "08", "09"), "p25", "adult")))

sce1$histone<- str_extract(cellid, "(\\d{2})$")
sce1$histone <- ifelse(sce1$histone %in% c("01", "04", "07","10"), "H3K27me3",
                       ifelse(sce1$histone %in% c("02", "05", "08","11"), "H3K27ac", "H3K4me3"))
sce2 = CreateSeuratObject(counts = sce2,
                          min.cells = 0,
                          min.features = 0,
                          assay = "RNA")
cellid<-colnames(sce2)
sce2$time <- str_extract(cellid, "(\\d{2})$") 
sce2$time <- ifelse(sce2$time %in% c("01", "05", "09"), "p12",
                    ifelse(sce2$time %in% c("02", "06", "10"), "p18",
                           ifelse(sce2$time %in% c("03", "07", "11"), "p25", "adult")))

sce2$histone<- str_extract(cellid, "(\\d{2})$")
sce2$histone <- ifelse(sce2$histone %in% c("01", "02", "03","04"), "H3K9me3",
                       ifelse(sce2$histone %in% c("05", "06", "07","08"), "H3K9ac", "H3K4me1"))
                                                                      
combine = merge(sce1,y = sce2)
combine$library <- strsplit(colnames(combine),split = ':') %>% sapply(function(x) x[1])
combine$library[which(combine$library %in% c('01','02','03','04','05','06','07','08','09','10','11'))] <- 'First'
combine$library[which(combine$library %in% c('12','13','14','15','16','17','18','19','20','21'))] <- 'Second'
                                                                      
meta <- combine@meta.data
pt.s <- combine
pt.s <- NormalizeData(pt.s, normalization.method="LogNormalize",scale.factor = 10000)
pt.s <- FindVariableFeatures(pt.s, selection.method="vst", nfeatures=2000)
pt.s <- ScaleData(pt.s,features = VariableFeatures(pt.s))
pt.s <- RunPCA(pt.s, features = VariableFeatures(object = pt.s))
ElbowPlot(pt.s, ndims = 20)
pc.use<-c(1:6)
k=50
pt.s <- FindNeighbors(pt.s,k.param = k,dims = pc.use)
pt.s <- FindClusters(pt.s,resolution = 0.8,algorithm = 2)
pt.s <- RunUMAP(pt.s, dims = pc.use, metric = "correlation", min.dist = 0.2, local.connectivity=2, spread=2, seed.use=131, n.neighbors = 50, uwot.sgd=TRUE, verbose=TRUE)
DimPlot(pt.s,group.by = 'library')
                                                                      
combined <- IntegrateLayers(
  object = pt.s, 
  method = CCAIntegration,
  orig.reduction = "pca", 
  new.reduction = "CCA",
  verbose = FALSE)
ElbowPlot(combined)
combined<-JoinLayers(combined)
pc.use<-c(1:9)
k=50
combined <- FindNeighbors(combined, reduction = "CCA", dims = pc.use)
combined <- FindClusters(combined, resolution = 0.8,algorithm = 2,cluster.name = "CCA.Cluster")
combined <- RunUMAP(combined, 
                    reduction = "CCA", 
                    dims = pc.use, 
                    reduction.name = "umap.CCA",metric = "correlation",local.connectivity = 20,
                    min.dist = 0.01,  spread=2, seed.use=131, uwot.sgd=F,n.neighbors = k, verbose=TRUE)
DimPlot(combined,
        reduction = "umap.CCA",
        group.by ="time",pt.size = 0.1)

DimPlot(combined,
        reduction = "umap.CCA",
        group.by ="CCA.Cluster",pt.size = 0.1,label = T)

DimPlot(combined,
        reduction = "umap.CCA",
        group.by ="library",pt.size = 0.1,cols = c('#6778AE' ,'#E95C59',"#8C549C","#BD956A"))

