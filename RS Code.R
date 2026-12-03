install.packages(c("msa", "ape", "phangorn"))
install.packages("BiocManager")
install.packages("pheatmap")
BiocManager::install(c("Biostrings", "msa"))

library(msa)
library(ape)
library(phangorn)
library(Biostrings)
library(pheatmap)

#Label Cleaning 
clean_species_labels <- function(labels) {
  out <- labels
  out[grepl("Homo sapiens|_HUMAN", out, ignore.case = TRUE)]                = "Human"
  out[grepl("Mus musculus|_MOUSE", out, ignore.case = TRUE)]                = "Mouse"
  out[grepl("Heterocephalus glaber|_HETGA", out, ignore.case = TRUE)]         = "Naked mole-rat"
  out[grepl("Gallus gallus|_CHICK", out, ignore.case = TRUE)]               = "Chicken"
  out[grepl("Caenorhabditis elegans|_CAEEL", out, ignore.case = TRUE)]      = "C. elegans"
  out
}

#Reading FASTA files/Renaming
brca1_seqs = readAAStringSet("BRCA1.fasta.txt")
tp53_seqs  = readAAStringSet("TP53.fasta.txt")

names(brca1_seqs) = clean_species_labels(names(brca1_seqs))
names(tp53_seqs)  = clean_species_labels(names(tp53_seqs))


#ClustalW msa
brca1_aln = msa(brca1_seqs, method = "ClustalW")
tp53_aln  = msa(tp53_seqs, method = "ClustalW")

#Alignment conversion/dist comp
brca1_phy = phyDat(as.matrix(unmasked(brca1_aln)), type = "AA")
tp53_phy  = phyDat(as.matrix(unmasked(tp53_aln)), type = "AA")

brca1_dist = dist.ml(brca1_phy, model = "LG")
tp53_dist  = dist.ml(tp53_phy, model = "LG")

#NJ Tree Builder
brca1_tree = nj(brca1_dist)
tp53_tree  = nj(tp53_dist)


plot(brca1_tree, main = "BRCA1 NJ Tree", cex = 0.9)
edgelabels(round(brca1_tree$edge.length, 2),
           frame = "none",
           cex = 0.75,
           adj = c(0.5, -0.4))

plot(tp53_tree, main = "TP53 NJ Tree", cex = 1)
edgelabels(round(tp53_tree$edge.length, 2),
           frame = "none",
           cex = 0.75,
           adj = c(0.5, -0.4))


# Distance matrix/heat maps
brca1_mat = as.matrix(brca1_dist)
tp53_mat  = as.matrix(tp53_dist)

rownames(brca1_mat) = colnames(brca1_mat) = rename_labels(rownames(brca1_mat))
rownames(tp53_mat)  = colnames(tp53_mat)  = rename_labels(rownames(tp53_mat))

pheatmap(brca1_mat, main = "BRCA1 Pairwise Evolutionary Distances")
pheatmap(tp53_mat,  main = "TP53 Pairwise Evolutionary Distances")

#Species Comparison [mantel/spearman]
shared_spp = intersect(rownames(brca1_mat), rownames(tp53_mat))
v1 = brca1_mat[shared_spp, shared_spp][upper.tri(brca1_mat[shared_spp, shared_spp])]
v2 = tp53_mat[shared_spp, shared_spp][upper.tri(tp53_mat[shared_spp, shared_spp])]

cor(v1, v2, method = "spearman", use = "complete.obs")
mantel.test(brca1_mat[shared_spp, shared_spp],
            tp53_mat[shared_spp, shared_spp],
            nperm = 999)
