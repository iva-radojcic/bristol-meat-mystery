# load packages
library(treesurgeon)
library(RColorBrewer)

# load trimmed protein alignment
alignment <- read.FASTA("results/alignment/alignment_clean.aln", type = "AA")

# convert the alignment to phyDat format
alignment_phydat <- phyDat(alignment, type = "AA")

# check: expect 26 sequences, 1316 characters
alignment_phydat
names(alignment_phydat)

# calculate BLOSUM62 distances
blosum_dist <- dist.ml(alignment_phydat, model = "Blosum62")

# estimate a neighbour-joining tree
nj_tree <- nj(blosum_dist)

# plot the tree
plot(nj_tree, cex = 0.6, no.margin = TRUE, type = "unrooted", lab4ut = "axial")

# outgroup
OG <- which(nj_tree$tip.label == "Escherichia_coli_Q0TA78.1")

# root the tree using the outgroup
rooted_NJtree <- root_node(nj_tree, OG)

# plot the rooted tree
plot(rooted_NJtree, cex = 0.6, no.margin = TRUE)

# compare protein evolutionary models - calculate likelihood of NJ tree, then optimise tree by maximum likelihood

# BLOSUM62
fit <- pml(nj_tree, data = alignment_phydat, model = "Blosum62")
fitBLOSUM <- optim.pml(fit, rearrangement = "NNI")

# WAG
fit <- pml(nj_tree, data = alignment_phydat, model = "WAG")
fitWAG <- optim.pml(fit, rearrangement = "NNI")

# LG
fit <- pml(nj_tree, data = alignment_phydat, model = "LG")
fitLG <- optim.pml(fit, rearrangement = "NNI")

# calculate AICs
AIC_scores <- AIC(fitBLOSUM, fitWAG, fitLG)
AIC_scores

# outgroup (recalculated because tip order differs in the ML tree)
OG <- which(fitWAG$tree$tip.label == "Escherichia_coli_Q0TA78.1")

# root the maximum-likelihood tree using the outgroup
rooted_WAGtree <- root_node(fitWAG$tree, OG)

# set seed for bootstrap 
set.seed(2311)

# get bootstrap replicates
bs <- bootstrap.pml(fitWAG, bs=100, multicore = T, optNni=TRUE, control = pml.control(trace = 0))

# get bootstrap support
rooted_WAGtree <- clade_support(trees = bs, con = rooted_WAGtree, digits = 2)

# keep support values ≥ 0.70 only
support <- rooted_WAGtree$node.label
support[as.numeric(support) < 0.7] <- ""

# colour each representative sequence to match PCoA by group colours
group_colours <- brewer.pal(5, "Dark2")
custom_colours <- c(
  "outlet_02_seq077_group1" = group_colours[1],
  "outlet_08_seq092_group2" = group_colours[2],
  "outlet_05_seq074_group3" = group_colours[3],
  "outlet_05_seq033_group4" = group_colours[4],
  "outlet_07_seq025_group5" = group_colours[5]
)

# match colours to tip labels and all other tips black
tip_colours <- custom_colours[rooted_WAGtree$tip.label]
tip_colours[is.na(tip_colours)] <- "black"

# plot tree and support values and save (fig 3)
png("results/figures/tree_WAG_rooted.png", width = 8, height = 7, units = "in", res = 300)
plot(rooted_WAGtree, cex = 0.6, no.margin = TRUE, tip.color = tip_colours)
nodelabels(text = support, col = "darkred", cex = 0.6, frame = "none", adj = c(1.1, -0.6))

# add scale bar
add.scale.bar()
dev.off()



