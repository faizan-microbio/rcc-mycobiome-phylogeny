# 05_visualize_tree.R
# Figure 2: ITS phylogeny of fungal taxa reported in renal cell carcinoma

library(ggtree)
library(treeio)
library(ggplot2)
library(ape)

tre <- read.tree("tree/rcc_fungi_its_NJ.nwk")
acc <- read.csv("data/species_accessions.csv", stringsAsFactors = FALSE)

acc$label   <- paste0(gsub(" ", "_", acc$species), "_", acc$accession)
acc$display <- paste0(acc$species, "  (", acc$accession, ")")
acc$face    <- ifelse(acc$species == "Aspergillus tanneri",
                      "bold.italic", "italic")
stopifnot(all(tre$tip.label %in% acc$label))

acc_plot <- acc[, c("label", "species", "phylum", "display", "face")]

bsnum <- suppressWarnings(as.numeric(tre$node.label))

# Collapse nodes below 70% support into polytomies: show only what the
# data support, rather than a confidently resolved but unreliable backbone.
tre$node.label <- ifelse(is.na(bsnum), "", as.character(bsnum))
tre <- as.polytomy(tre, feature = "node.label",
                   fun = function(x) {
                     v <- suppressWarnings(as.numeric(x))
                     is.na(v) | v < 0.70
                   })

bsnum2 <- suppressWarnings(as.numeric(tre$node.label))
tre$node.label <- ifelse(!is.na(bsnum2) & bsnum2 >= 0.70,
                         as.character(round(bsnum2 * 100)), "")

p <- ggtree(tre, size = 0.6) %<+% acc_plot +
  geom_tippoint(aes(colour = phylum), size = 2.8) +
  geom_tiplab(aes(label = display, fontface = face),
              offset = 0.012, size = 3.1) +
  geom_nodelab(hjust = 1.2, vjust = -0.55, size = 2.5, colour = "grey25") +
  scale_colour_manual(values = pal, name = "Phylum") +
  geom_treescale(x = 0, y = 18.4, width = 0.1, fontsize = 2.8, offset = 0.35) +
  hexpand(0.42) +
  theme_tree() +
  theme(legend.position = c(0.12, 0.82),
        legend.background = element_rect(fill = "white", colour = "grey80"),
        legend.key.size = unit(0.9, "lines"),
        legend.text = element_text(size = 8.5),
        legend.title = element_text(size = 9, face = "bold"))

ggsave("figures/Figure2_ITS_phylogeny.png", p,
       width = 9, height = 7, dpi = 300, bg = "white")
ggsave("figures/Figure2_ITS_phylogeny.pdf", p,
       width = 9, height = 7, bg = "white")

cat("saved to figures/\n")
print(p)