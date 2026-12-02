# ==============================================================================
# 15_splicing.R
# Alternative splicing of FLC-family genes in the RILs and its link to KH17
# and KH29 alleles; chimeric MAF2/MAF3 transcripts; KH allele groups vs
# flowering-time mean and SE.
# Inputs:
#   data/BAMs/mapping_output/mapping_output/<line>/SJ.out.tab (STAR output)
#   data/BAMs/all_Control_combined.vcf
#   outputs/tpm_tables/phenos_to_predict.csv
# Outputs:
#   outputs/splicing/*.csv
#   plots/KH17/KH17_KH29_FT_mean_vs_se.{pdf,png}
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# The aim of this section is to explore alternative splicing in FLC family members
# Specifically, we will look to see if splice variants are linked to KH alleles

# For the important lines, look at the splice variants over gene expression

# Splice junctions in FLC-family genes -----------------------------------------

flcfamily <- c("AT5G10140", "AT1G77080", "AT5G65050", "AT5G65060", "AT5G65070", "AT5G65080")
chr <- c(5, 1, 5, 5, 5, 5)
starts <- c(3173382, 28955522, 25982254, 25987309, 25992243, 25997594)
stops <- c(3179448, 28960111, 25986435, 25991412, 25996174, 26002330)

getSplicesInRange <- function(chr, start, stop, sj) {
  temp <- sj[which(sj[, 1] == paste("Chr", chr, sep = "")), ]
  temp <- temp[which(temp[, 2] >= start), ]
  temp[which(temp[, 3] <= stop), ]
}

flcGene <- 1
line <- 1
importantLines_T <- unique(gsub("_C", "_T", list.dirs(path = "data/BAMs/mapping_output/mapping_output", full.names = F, recursive = F)))
importantLines_C <- unique(gsub("_T", "_C", list.dirs(path = "data/BAMs/mapping_output/mapping_output", full.names = F, recursive = F)))

splicesInKeyLines <- lapply(1:length(importantLines_C), function(line) {
  
  # T
  fileT <- read.table(file.path("data/BAMs/mapping_output/mapping_output", importantLines_T[line], "SJ.out.tab"))
  
  # C
  fileC <- read.table(file.path("data/BAMs/mapping_output/mapping_output", importantLines_C[line], "SJ.out.tab"))
  
  lapply(1:length(flcfamily), function(flcGene) {
    
    fileT_sj <- getSplicesInRange(chr[flcGene], starts[flcGene], stops[flcGene], fileT)
    fileC_sj <- getSplicesInRange(chr[flcGene], starts[flcGene], stops[flcGene], fileC)
    
    list(T_sj = fileT_sj, C_sj = fileC_sj)
    
  })
})

# find unique splice junctions
uniqueSJ <- lapply(1:length(flcfamily), function(flcGene) {
  unique(unlist(lapply(1:length(importantLines_C), function(line) {
    flc <- splicesInKeyLines[[line]][[flcGene]]
    a <- paste(flc[[1]][, 1], flc[[1]][, 2], flc[[1]][, 3])
    b <- paste(flc[[2]][, 1], flc[[2]][, 2], flc[[2]][, 3])
    unique(c(a, b))
  })))
})

uniqueTablesMergedPerGene <- lapply(1:length(uniqueSJ), function(flcGene) {
  line_sj <- lapply(1:length(importantLines_C), function(line) {
    print("start")
    print(paste(line, flcGene))
    
    flc_t <- splicesInKeyLines[[line]][[flcGene]][[1]]
    flc_c <- splicesInKeyLines[[line]][[flcGene]][[2]]
    
    sj_id_t <- paste(flc_t[, 1], flc_t[, 2], flc_t[, 3])
    sj_id_c <- paste(flc_c[, 1], flc_c[, 2], flc_c[, 3])
    
    tC <- sapply(uniqueSJ[[flcGene]], function(sj) {
      if (sj %in% sj_id_t) {
        flc_t[which(sj_id_t == sj), 7][1]
        
      } else { 0 }
    })
    
    cC <- sapply(uniqueSJ[[flcGene]], function(sj) {
      if (sj %in% sj_id_c) {
        flc_c[which(sj_id_c == sj), 7][1]
        
      } else { 0 }
    })
    
    cbind(tC, cC)
  })
  
  print(dim(line_sj[[1]]))
  do.call(cbind, line_sj)
  
})

# Heatmap of splice junctions by KH allele -------------------------------------

# Now, make a nice heatmap of splice junctions, split by variants in KH genes

# normalise separately for each gene
uniqueTablesMergedPerGeneNorm <- lapply(uniqueTablesMergedPerGene, function(tab) {
  apply(tab, MARGIN = 2, function(j) { j / sum(j) })
})

# make a nice splice map
map <- do.call(rbind, uniqueTablesMergedPerGeneNorm)
map_count <- do.call(rbind, uniqueTablesMergedPerGene)
# column names
colnames(map) <- c(rbind(importantLines_C, importantLines_T))
colnames(map_count) <- colnames(map)
annotCol <- data.frame(row.names = colnames(map),
                       tc = rep(c("C", "T"), length(importantLines_C)))

write.csv(map_count, "outputs/splicing/spliceJunctionsWithinGene.csv")

annotCol$kh17 <- "W"
annotCol$kh29 <- 'W'

# KH17 variants ----------------------------------------------------------------

# let us look at the actual variants present

vcf <- read.table(file = "data/BAMs/all_Control_combined.vcf", header = F)

colVCF <- read.table(file = "data/BAMs/all_Control_combined.vcf", header = F, comment.char = "", skip = 44, nrows = 1)

colnames(vcf) <- colVCF

# only include kh17 variants
chr <- 3
start <- 13490828
stop <- 13493834

vcf <- vcf[which(vcf[, 1] == paste("Chr", chr, sep = '')), ]

vcf <- vcf[which(as.numeric(vcf[, 2]) >= start), ]

vcf <- vcf[which(as.numeric(vcf[, 2]) <= stop), ]

cleaned <- apply(vcf, MARGIN = 1, function(i) {
  idsW <- grep("0/0", i)
  idsH <- c(grep("0/1", i), grep("1/0", i))
  idsT <- grep("1/1", i)
  idsM <- grep("./.", i)
  temp <- i
  temp[idsM] <- "M"
  temp[idsW] <- "W"
  temp[idsH] <- "H"
  temp[idsT] <- "T"
  temp
})

cleaned <- t(cleaned)

# merge variants for split lanes
l3 <- grep("L3", colnames(cleaned))
l4 <- grep("L4", colnames(cleaned))

replace <- sapply(1:length(l3), function(i) {
  a <- cleaned[, l3[i]]
  b <- cleaned[, l4[i]]
  
  temp <- a
  temp[which(a == "M")] <- b[which(a == "M")]
  temp[which(a == "H" | b == "H")] <- "H"
  temp
})

cleaned[, l3] <- replace
cleaned <- cleaned[, -l4]

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

# remove variants where either T or W are zero
cleaned <- cleaned[which(variantDist[1, ] != 0 & variantDist[2, ] != 0), ]

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

# replace T and W so that W is the most common variant

cleaned <- t(apply(cleaned, MARGIN = 1, function(i) {
  if (length(which(i == "T")) > length(which(i == "W"))) {
    
    temp <- i
    temp[which(i == 'W')] <- 'T'
    temp[which(i == 'T')] <- 'W'
    temp
  } else { i }
}))

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

annotCols <- data.frame(t(cleaned[, -c(1:9)]))
rownames(annotCols) <- gsub("_L3_results", "", rownames(annotCols))

countType <- apply(annotCols, MARGIN = 1, function(i) {
  table(factor(i, levels = c('W', 'T', 'H', 'M')))
})

classification_kh17 <- apply(countType, MARGIN = 2, function(i) {
  if (i['H'] > (1 / 3) * sum(i[1:3])) { 'H' } else {
    
    c('W', 'T', 'H')[which.max(i[1:3])]
  }
})

# KH29 variants ----------------------------------------------------------------

vcf <- read.table(file = "data/BAMs/all_Control_combined.vcf", header = F)

colVCF <- read.table(file = "data/BAMs/all_Control_combined.vcf", header = F, comment.char = "", skip = 44, nrows = 1)

colnames(vcf) <- colVCF

# only include kh29 variants
chr <- 5
# 22725238 - 22728473
start <- 22725238
stop <- 22728473

vcf <- vcf[which(vcf[, 1] == paste("Chr", chr, sep = '')), ]

vcf <- vcf[which(as.numeric(vcf[, 2]) >= start), ]

vcf <- vcf[which(as.numeric(vcf[, 2]) <= stop), ]

cleaned <- apply(vcf, MARGIN = 1, function(i) {
  idsW <- grep("0/0", i)
  idsH <- c(grep("0/1", i), grep("1/0", i))
  idsT <- grep("1/1", i)
  idsM <- grep("./.", i)
  temp <- i
  temp[idsM] <- "M"
  temp[idsW] <- "W"
  temp[idsH] <- "H"
  temp[idsT] <- "T"
  temp
})

cleaned <- t(cleaned)

# merge variants for split lanes
l3 <- grep("L3", colnames(cleaned))
l4 <- grep("L4", colnames(cleaned))

replace <- sapply(1:length(l3), function(i) {
  a <- cleaned[, l3[i]]
  b <- cleaned[, l4[i]]
  
  temp <- a
  temp[which(a == "M")] <- b[which(a == "M")]
  temp[which(a == "H" | b == "H")] <- "H"
  temp
})

cleaned[, l3] <- replace
cleaned <- cleaned[, -l4]

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

# remove variants where either T or W are zero
cleaned <- cleaned[which(variantDist[1, ] != 0 & variantDist[2, ] != 0), ]

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

# replace T and W so that W is the most common variant

cleaned <- t(apply(cleaned, MARGIN = 1, function(i) {
  if (length(which(i == "T")) > length(which(i == "W"))) {
    
    temp <- i
    temp[which(i == 'W')] <- 'T'
    temp[which(i == 'T')] <- 'W'
    temp
  } else { i }
}))

variantDist <- apply(cleaned[, -c(1:9)], MARGIN = 1, function(i) { table(factor(i, levels = c("W", "T", "H", "M"))) })

annotCols <- data.frame(t(cleaned[, -c(1:9)]))
rownames(annotCols) <- gsub("_L3_results", "", rownames(annotCols))

countType <- apply(annotCols, MARGIN = 1, function(i) {
  table(factor(i, levels = c('W', 'T', 'H', 'M')))
})

classification_kh29 <- apply(countType, MARGIN = 2, function(i) {
  if (i['H'] > (1 / 3) * sum(i[1:3])) { 'H' } else {
    
    c('W', 'T', 'H')[which.max(i[1:3])]
  }
})

# Annotate samples with KH17/KH29 calls ----------------------------------------

# let us add the _T to the two classification variables
class_kh17 <- c(classification_kh17, classification_kh17[-c(1:4)])
names(class_kh17) <- c(names(classification_kh17),
                       gsub('_C', '_T', names(classification_kh17[-c(1:4)])))

class_kh29 <- c(classification_kh29, classification_kh29[-c(1:4)])
names(class_kh29) <- c(names(classification_kh29),
                       gsub('_C', '_T', names(classification_kh29[-c(1:4)])))

annotCol[names(class_kh17)[which(class_kh17 == 'T')], 'kh17'] <- "T"
annotCol[names(class_kh17)[which(class_kh17 == 'H')], 'kh17'] <- "H"

annotCol[names(class_kh29)[which(class_kh29 == 'T')], 'kh29'] <- "T"
annotCol[names(class_kh29)[which(class_kh29 == 'H')], 'kh29'] <- "H"

# merge rare rows into a rareRowCol
# NOTE: map holds each junction's share of its gene's junctions in each sample, so
#   rowSums(map) / ncol(map) is the mean share. This threshold scales with the number
#   of junctions (rows), not samples (columns), so it is not exactly "> 0.1% of total"
#   as the Fig. 4a legend says. Check which was intended.
thresh <- 0.001 * length(rowSums(map))
idsCommon <- which(rowSums(map) > thresh)
sumUncommon <- colSums(map[-idsCommon, ]) / length(which(rowSums(map) <= thresh))
map <- rbind(map[idsCommon, ], sumUncommon)

# Splice-junction heatmaps by allele -------------------------------------------

# how much do the sequences correlate with each other?
crosscor <- apply(annotCols, MARGIN = 1, function(i) {
  apply(annotCols, MARGIN = 1, function(j) {
    length(which(i == j))
  })
})

a <- pheatmap(crosscor)
kh17Clusts <- cutree(a$tree_col, k = 3)
kh17Clusts2 <- kh17Clusts
names(kh17Clusts2) <- gsub("_C", "_T", names(kh17Clusts))
kh17Clusts <- c(kh17Clusts, kh17Clusts2)
annotCol$variants <- 'W'
annotCol[unique(names(kh17Clusts)[which(kh17Clusts == 1)]), "variants"] <- 'T'
annotCol[unique(names(kh17Clusts)[which(kh17Clusts == 3)]), "variants"] <- 'H'
annotCol$variants <- factor(annotCol$variants)
print('about to do pheatmap')
# if(g==5 | g==6){
# print(dim(map))
# rm=which(apply(map, 2, function(i){sd(i)})==0)
# print(rm)
# map=map[,-rm]
# }

annot_row <- data.frame(row.names = rownames(map))
annot_row$gene <- as.factor(sapply(rownames(map), function(i) {
  if (i == 'sumUncommon') {
    'sum'
  } else {
    flcfamily[which(sapply(uniqueTablesMergedPerGene, function(j) {
      i %in% rownames(j)
    }))]
  }
}))

annot_row$gene <- as.factor(annot_row$gene)

annot_colours <- list(
  kh29 = c("H" = 'violet', "T" = 'blue', "W" = "lightgrey"),
  kh17 = c("H" = 'violet', "T" = 'blue', "W" = "lightgrey"),
  tc = c("C" = "black", "T" = "lightyellow"),
  gene = c("AT1G77080" = "lightgreen", "AT5G10140" = "darkgreen", "AT5G65050" = "lightblue", "AT5G65060" = "cornflowerblue", "sum" = "white")
)

variantSet <- pheatmap(map, scale = 'none', annotation_colors = annot_colours, annotation_row = data.frame(annot_row), annotation_col = annotCol, main = "combined", cutree_cols = 2)
cl <- cutree(variantSet$tree_col, k = 2)
# grab most different ones and make condensed plot
id_variants <- which(sapply(1:dim(map)[1], function(i) {
  a <- map[i, names(cl)[which(cl == 1)]]
  b <- map[i, names(cl)[which(cl == 2)]]
  t.test(a, b)$p.value < 0.05
}))
variantSet <- pheatmap(map[id_variants, ], scale = 'row', labels_col = NA, color = colorRampPalette(rev(brewer.pal(n = 11, name =
                                                                                                                     "RdBu")))(100), annotation_colors = annot_colours, annotation_row = data.frame(annot_row), annotation_col = annotCol, main = "combined", cutree_cols = 2)

annotCol$KH <- paste(annotCol$kh17, annotCol$kh29)

annot_colours <- list(
  KH = c("T T" = "black", "T H" = "mediumblue", "T W" = "lightblue", 'H T' = 'mediumblue', 'W T' = 'lightblue', 'H W' = 'pink', 'W H' = 'pink', 'W W' = 'white'),
  
  # KH=c("T T"="black", "T H"="darkblue", "T W"="cornflowerblue", 'H T'='darkmagenta', 'W T'='violet', 'H W'='lightblue', 'W H'='pink', 'W W'='white'),
  kh29 = c("H" = 'violet', "T" = 'blue', "W" = "lightgrey"),
  kh17 = c("H" = 'violet', "T" = 'blue', "W" = "lightgrey"),
  tc = c("C" = "black", "T" = "lightyellow"),
  gene = c("AT1G77080" = "yellow", "AT5G65050" = "darkgreen", "AT5G65060" = "lightgreen", "sum" = "white")
)

variantSet <- pheatmap(map[id_variants, ], scale = 'row', labels_col = 'line', color = colorRampPalette(rev(brewer.pal(n = 11, name =
                                                                                                                         "RdBu")))(100), annotation_colors = annot_colours, annotation_row = data.frame(annot_row), annotation_col = annotCol[, c('tc', 'KH')], main = "combined", cutree_cols = 2, file = 'plots/Splice/Fig_KH_spliceHeatmap.pdf')

dev.off()

# save the heatmap data for the source-data workbook (18_source_data_workbook.R)
write.csv(data.frame(junction = rownames(map)[id_variants], gene_id = as.character(annot_row$gene[id_variants]), map[id_variants, ], check.names = FALSE),
          "outputs/splicing/splice_heatmap_proportions.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(annotCol), annotCol[, c("tc", "kh17", "kh29")]),
          "outputs/splicing/splice_sample_annotation.csv", row.names = FALSE)

# Chimeric MAF2/MAF3 transcripts -----------------------------------------------

# Now analyse chimeric transcripts
# Explore super weird idea.  Are there MAF2/MAF3 merged transcripts?

flcfamilyImp <- c("AT5G65050", "AT5G65060")
chrImp <- c(5, 5)
startsImp <- c(25982254, 25987309)
stopsImp <- c(25986435, 25991412)

getSplicesInRangeMergedGenes <- function(chr, start1, start2, stop1, stop2, sj) {
  temp <- sj[which(sj[, 1] == paste("Chr", chr, sep = "")), ]
  temp[which(temp[, 2] >= start1 & temp[, 2] <= stop1 & temp[, 3] >= start2 & temp[, 3] <= stop2), ]
}

flcGene <- 1
line <- 1
# importantLines_T=unique(gsub("_C", "_T", list.dirs(path='.', full.names = F, recursive=F)))
# importantLines_C=unique(gsub("_T", "_C", list.dirs(path='.', full.names = F, recursive=F)))

splicesInKeyLinesMerged <- lapply(1:length(importantLines_C), function(line) {
  
  # T
  fileT <- read.table(file.path("data/BAMs/mapping_output/mapping_output", importantLines_T[line], "SJ.out.tab"))
  
  # C
  fileC <- read.table(file.path("data/BAMs/mapping_output/mapping_output", importantLines_C[line], "SJ.out.tab"))
  # key change
  
  fileT_sj <- getSplicesInRangeMergedGenes(chrImp[1], startsImp[1], startsImp[2], stopsImp[1], stopsImp[2], fileT)
  fileC_sj <- getSplicesInRangeMergedGenes(chrImp[1], startsImp[1], startsImp[2], stopsImp[1], stopsImp[2], fileC)
  
  list(T_sj = fileT_sj, C_sj = fileC_sj)
  
})

weirdSplices <- lapply(splicesInKeyLinesMerged, function(i) {
  temp1 <- data.frame(names = paste(i$C_sj[, 1], i$C_sj[, 2], i$C_sj[, 3]), count = i$C_sj[, 7])
  if (dim(i$C_sj)[1] > 0) {
    temp1$condition <- 'C'
  }
  
  temp2 <- data.frame(names = paste(i$T_sj[, 1], i$T_sj[, 2], i$T_sj[, 3]), count = i$T_sj[, 7])
  if (dim(i$T_sj)[1] > 0) {
    temp2$condition <- 'T'
  }
  
  print(dim(temp1))
  print(dim(temp2))
  temp <- rbind(temp1, temp2)
  temp[which(temp$count > 0), ]
})

names(weirdSplices) <- importantLines_C

uniqueWeirdSplices <- unique(unlist(sapply(weirdSplices, function(i) { i$names })))

annotCol[names(class_kh17)[which(class_kh17 == 'T')], 'kh17'] <- "T"
annotCol[names(class_kh17)[which(class_kh17 == 'H')], 'kh17'] <- "H"

annotCol[names(class_kh29)[which(class_kh29 == 'T')], 'kh29'] <- "T"
annotCol[names(class_kh29)[which(class_kh29 == 'H')], 'kh29'] <- "H"

weirdSplicesC <- sapply(uniqueWeirdSplices, function(i) {
  sapply(weirdSplices, function(j) {
    if (length(which(j$names == i & j$condition == 'C')) > 0) {
      j[which(j$names == i & j$condition == 'C'), 'count']
    } else { 0 }
  })
})

weirdSplicesT <- sapply(uniqueWeirdSplices, function(i) {
  sapply(weirdSplices, function(j) {
    if (length(which(j$names == i & j$condition == 'T')) > 0) {
      j[which(j$names == i & j$condition == 'T'), 'count']
    } else { 0 }
  })
})

weirdSplicesT_rowNameRight <- weirdSplicesT
rownames(weirdSplicesT_rowNameRight) <- gsub("_C", "_T", rownames(weirdSplicesT_rowNameRight))

weirdSplicesCombined <- rbind(weirdSplicesC, weirdSplicesT_rowNameRight)

write.csv(weirdSplicesCombined, "outputs/splicing/weirdSplices.csv")
plot(rowSums(weirdSplicesC), rowSums(weirdSplicesT), xlab = 'cross-transcript splice')
kh11Names <- rownames(annotCol)[which(annotCol$kh11 == 'T')]
points(rowSums(weirdSplicesC)[which(rownames(weirdSplicesC) %in% kh11Names)], rowSums(weirdSplicesT)[which(rownames(weirdSplicesC) %in% kh11Names)], pch = 19, col = 'blue')

plot(rowSums(weirdSplicesC), rowSums(weirdSplicesT), xlab = 'cross-transcript splice')
kh29Names <- rownames(annotCol)[which(annotCol$kh29 == 'T')]
points(rowSums(weirdSplicesC)[which(rownames(weirdSplicesC) %in% kh29Names)], rowSums(weirdSplicesT)[which(rownames(weirdSplicesC) %in% kh29Names)], pch = 19, col = 'blue')

png(file = 'plots/Splice/Fig_barplotChimeras.png', width = 16, height = 5, res = 400, units = 'in')

barplot(sort(rowSums(weirdSplicesC) + rowSums(weirdSplicesT)), ylim = c(0, 1300), ylab = '# MAF2/MAF3 chimeric splice junctions', xlab = 'RILs', axisnames = F)
width <- 1.2
sapply(1:length(weirdSplicesC[, 1]), function(i) {
  nm <- names(sort(rowSums(weirdSplicesC) + rowSums(weirdSplicesT)))[i]
  col <- annot_colours$KH[annotCol[nm, 'KH']]
  rect(xleft = (i - 1) * width, ybottom = 1050, xright = i * width, ytop = 1300, col = col)
})
dev.off()

png(file = 'plots/Splice/Fig_barplotChimeras_K29.png', width = 16, height = 5, res = 400, units = 'in')

cols_k29 <- sapply(1:length(weirdSplicesC[, 1]), function(i) {
  nm <- names(sort(rowSums(weirdSplicesC) + rowSums(weirdSplicesT)))[i]
  annot_colours$kh29[annotCol[nm, 'kh29']]
})
barplot(sort(rowSums(weirdSplicesC) + rowSums(weirdSplicesT)), ylim = c(0, 1300), ylab = '# MAF2/3 chimeric SJs', xlab = 'RILs', axisnames = F, col = cols_k29, cex.lab = 1.6)
width <- 1.2
sapply(1:length(weirdSplicesC[, 1]), function(i) {
  nm <- names(sort(rowSums(weirdSplicesC) + rowSums(weirdSplicesT)))[i]
  # col1=annot_colours$kh11[annotCol[nm,'kh11']]
  col2 <- annot_colours$kh29[annotCol[nm, 'kh29']]
  rect(xleft = (i - 1) * width, ybottom = 1100, xright = i * width, ytop = 1200, col = col2)
  # rect((i-1)*width, 1200, i*width, 1300, col=col1)
})
legend(x = 0, y = 1000, c('Tnz', 'Hetero', 'Ws-2'), title = 'KH29 genotype', fill = c('blue', 'violet', 'grey'))

dev.off()

# Supplementary table: junction differences between clusters -------------------

# Table: how different is each splice junction between the two column clusters?
# Uses 'map' (per-gene normalised junction fractions, rare junctions pooled)
# and 'cl' (cutree(variantSet$tree_col, 2) from the first, unscaled heatmap).

gene_sym <- c(AT5G10140 = "FLC", AT1G77080 = "FLM", AT5G65050 = "MAF2",
              AT5G65060 = "MAF3", AT5G65070 = "MAF4", AT5G65080 = "MAF5",
              sum = "Rare splice junctions pooled")

s1 <- names(cl)[cl == 1]
s2 <- names(cl)[cl == 2]

safe_p <- function(f, a, b) {
  tryCatch(f(a, b)$p.value, error = function(e) NA_real_) # NA if both groups constant
}

sj_tests <- do.call(rbind, lapply(rownames(map), function(sj) {
  a <- map[sj, s1]
  b <- map[sj, s2]
  tt <- tryCatch(t.test(a, b), error = function(e) NULL)
  coords <- strsplit(sj, " ")[[1]]
  data.frame(
    junction = sj,
    chr = if (sj == "sumUncommon") NA else coords[1],
    start = if (sj == "sumUncommon") NA else as.numeric(coords[2]),
    end = if (sj == "sumUncommon") NA else as.numeric(coords[3]),
    gene_id = as.character(annot_row[sj, "gene"]),
    gene = gene_sym[as.character(annot_row[sj, "gene"])],
    mean_cluster1 = mean(a, na.rm = TRUE),
    mean_cluster2 = mean(b, na.rm = TRUE),
    diff_2_minus_1 = mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE),
    t_statistic = if (is.null(tt)) NA else unname(tt$statistic),
    p_welch_t = if (is.null(tt)) NA else tt$p.value,
    p_wilcoxon = safe_p(function(x, y) wilcox.test(x, y, exact = FALSE), a, b),
    stringsAsFactors = FALSE
  )
}))

# Multiple-testing correction across all junctions (Benjamini-Hochberg FDR)
sj_tests$padj_welch_t <- p.adjust(sj_tests$p_welch_t, method = "BH")
sj_tests$padj_wilcoxon <- p.adjust(sj_tests$p_wilcoxon, method = "BH")

# Flag the rows that made the condensed heatmap (id_variants: unadjusted t-test p < 0.05)
sj_tests$in_condensed_heatmap <- sj_tests$junction %in% rownames(map)[id_variants]

sj_tests <- sj_tests[order(sj_tests$p_welch_t), ]
rownames(sj_tests) <- NULL

# Describe the clusters so they can be named in the table legend
cluster_summary <- data.frame(
  cluster = c(1, 2),
  n_samples = c(length(s1), length(s2)),
  KH29_T = c(sum(annotCol[s1, "kh29"] == "T"), sum(annotCol[s2, "kh29"] == "T")),
  KH29_H = c(sum(annotCol[s1, "kh29"] == "H"), sum(annotCol[s2, "kh29"] == "H")),
  KH29_W = c(sum(annotCol[s1, "kh29"] == "W"), sum(annotCol[s2, "kh29"] == "W")),
  control = c(sum(annotCol[s1, "tc"] == "C"), sum(annotCol[s2, "tc"] == "C")),
  treatment = c(sum(annotCol[s1, "tc"] == "T"), sum(annotCol[s2, "tc"] == "T"))
)
print(cluster_summary)

write.csv(sj_tests, "outputs/splicing/spliceJunction_cluster_tests.csv", row.names = FALSE)
write.csv(cluster_summary, "outputs/splicing/spliceJunction_cluster_summary.csv", row.names = FALSE)

# KH17/KH29 allele groups vs flowering-time mean and SE ------------------------

# Partition RILs by their KH17 and KH29 alleles and compare the relationship
# between mean and standard error of flowering time in each allelic group.
# Run after 15_splicing.R: uses annotCol$kh17 and annotCol$kh29
# (W = Ws-2, T = Tnz-1, H = heterozygous), as shown in the splice heatmap.
# H and T are pooled as "Tnz-1" (at least one Tnz-1 allele); H lines are
# drawn as crosses.

library(ggplot2)
library(patchwork)

pheno_file <- "outputs/tpm_tables/phenos_to_predict.csv"

# 1. Allele labels per RIL from the heatmap annotation -------------------------
# annotCol has one row per sample (control and treatment); calls are per line,
# so keep one row per line (the control sample).
ann <- annotCol[grepl("_C$", rownames(annotCol)) &
                  grepl("^W[xX]?T_\\d+_", rownames(annotCol)), c("kh17", "kh29")]
if (nrow(ann) == 0)
  stop("No RIL rows found in annotCol; check rownames(annotCol): ",
       paste(head(rownames(annotCol)), collapse = ", "))
ann$line <- sub("^W[xX]?T_(\\d+)_.*$", "\\1", rownames(ann))
print(table(KH17 = ann$kh17, KH29 = ann$kh29, useNA = "ifany"))

# 2. Flowering-time phenotypes -------------------------------------------------
pheno <- read.csv(pheno_file)
pheno <- pheno[grepl("^WxT_", pheno$Genotype), ] # drop parental P2xx rows
pheno$line <- sub("^WxT_(\\d+)\\.$", "\\1", pheno$Genotype)
pheno$FT_mean <- as.numeric(pheno$FT_mean)
pheno$FT_se <- as.numeric(pheno$FT_se)

d_all <- merge(pheno[, c("line", "FT_mean", "FT_se")], ann, by = "line")
message(nrow(d_all), " RILs with both phenotype and KH labels")

# 3. One panel + stats per locus -----------------------------------------------
allele_cols <- c("Ws-2" = "grey50", "Tnz-1" = "blue") # Tnz = blue, as in the splice figures

locus_panel <- function(locus_col, locus_name) {
  d <- d_all
  d$allele <- factor(c(W = "Ws-2", T = "Tnz-1", H = "Tnz-1")[d[[locus_col]]],
                     levels = c("Ws-2", "Tnz-1"))
  d$zygosity <- factor(ifelse(d[[locus_col]] == "H", "Heterozygous", "Homozygous"),
                       levels = c("Homozygous", "Heterozygous"))
  d <- d[!is.na(d$allele), ]
  
  # Does the mean-SE relationship differ between alleles? (interaction term)
  fit <- lm(FT_se ~ FT_mean * allele, data = d)
  p_int <- coef(summary(fit))[grep(":", rownames(coef(summary(fit)))), "Pr(>|t|)"]
  
  per_group <- do.call(rbind, lapply(split(d, d$allele), function(g) {
    ct <- cor.test(g$FT_mean, g$FT_se)
    sl <- coef(summary(lm(FT_se ~ FT_mean, data = g)))["FT_mean", ]
    data.frame(locus = locus_name, allele = g$allele[1], n = nrow(g),
               n_heterozygous = sum(g$zygosity == "Heterozygous"),
               r = unname(ct$estimate), p_cor = ct$p.value,
               slope = sl[["Estimate"]], slope_se = sl[["Std. Error"]],
               p_slope_difference = p_int)
  }))
  
  lab <- with(per_group, sprintf("%s: r = %.2f, p = %.2g (n = %d)", allele, r, p_cor, n))
  
  p <- ggplot(d, aes(FT_mean, FT_se)) +
    geom_smooth(aes(colour = allele, fill = allele), method = "lm", se = TRUE,
                alpha = 0.15, linewidth = 0.8) +
    geom_point(aes(colour = allele, shape = zygosity), size = 2.3, stroke = 1, alpha = 0.85) +
    scale_colour_manual(values = allele_cols, name = paste(locus_name, "allele"), drop = FALSE) +
    scale_fill_manual(values = allele_cols, name = paste(locus_name, "allele"), drop = FALSE) +
    scale_shape_manual(values = c(Homozygous = 16, Heterozygous = 4), name = NULL, drop = FALSE) +
    labs(title = locus_name,
         x = "Mean flowering time (days)",
         y = "Standard error of flowering time (days)",
         subtitle = paste0(paste(lab, collapse = "\n"),
                           sprintf("\nSlope difference (interaction) p = %.2g", p_int))) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
          legend.background = element_blank())
  
  list(plot = p, stats = per_group)
}

kh17_res <- locus_panel("kh17", "KH17")
kh29_res <- locus_panel("kh29", "KH29")

stats <- rbind(kh17_res$stats, kh29_res$stats)
print(stats)
write.csv(stats, "outputs/splicing/KH17_KH29_FT_mean_vs_se_stats.csv", row.names = FALSE)

# 4. Combine panels and save ---------------------------------------------------
p <- (kh17_res$plot | kh29_res$plot) +
  plot_layout(axes = "collect") + # patchwork >= 1.2; drop if older
  plot_annotation(tag_levels = "a")

dir.create("plots/KH17", showWarnings = FALSE, recursive = TRUE)
ggsave("plots/KH17/KH17_KH29_FT_mean_vs_se.pdf", p, width = 11, height = 5.5)
ggsave("plots/KH17/KH17_KH29_FT_mean_vs_se.png", p, width = 11, height = 5.5, dpi = 900)
p
