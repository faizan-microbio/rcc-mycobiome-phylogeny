# 04_build_tree.R
# Neighbour-joining tree from the trimmed ITS alignment, with bootstraps

library(phangorn)
library(ape)

aln <- read.phyDat("alignment/its_aligned_trimmed.fasta",
                   format = "fasta", type = "DNA")
cat("taxa:", length(aln), "\n")

set.seed(42)

# Root every tree on the Mucoromycota outgroup so the bootstrap
# values line up with the nodes of the final rooted topology.
nj_rooted <- function(x) {
  t  <- NJ(dist.ml(x, model = "JC69"))
  og <- grep("Rhizopus", t$tip.label, value = TRUE)
  root(t, outgroup = og, resolve.root = TRUE)
}

tre <- nj_rooted(aln)
cat("outgroup:", grep("Rhizopus", tre$tip.label, value = TRUE), "\n")

bs <- bootstrap.phyDat(aln, FUN = nj_rooted, bs = 1000)

tre_bs <- plotBS(tre, bs, type = "none")

write.tree(tre_bs, "tree/rcc_fungi_its_NJ.nwk")

# phangorn returns support as proportions (0-1), not percentages
bsv <- as.numeric(tre_bs$node.label)
cat("tips:", length(tre_bs$tip.label), "\n")
cat("bootstrap min/median/max: ",
    round(min(bsv, na.rm = TRUE) * 100), " / ",
    round(median(bsv, na.rm = TRUE) * 100), " / ",
    round(max(bsv, na.rm = TRUE) * 100), " %\n", sep = "")
cat("nodes >= 70%:", sum(bsv >= 0.70, na.rm = TRUE),
    "of", sum(!is.na(bsv)), "\n")
cat("nodes >= 95%:", sum(bsv >= 0.95, na.rm = TRUE),
    "of", sum(!is.na(bsv)), "\n")