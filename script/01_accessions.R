# 01_accessions.R
# ITS reference sequences for fungal taxa reported in renal cell carcinoma.
# NR_ accessions are RefSeq Targeted Loci records derived from TYPE material.
# Fusarium oxysporum and Alternaria alternata have no type-material ITS record
# (both are species complexes with unsettled type circumscription), so curated
# GenBank records are used for those two.

acc <- data.frame(
  species = c(
    "Aspergillus tanneri","Aspergillus sydowii","Aspergillus fumigatus",
    "Aspergillus flavus","Penicillium chrysogenum","Candida albicans",
    "Candida tropicalis","Nakaseomyces glabratus","Fusarium oxysporum",
    "Alternaria alternata","Cladosporium cladosporioides",
    "Malassezia restricta","Malassezia globosa","Malassezia furfur",
    "Cryptococcus neoformans","Rhodotorula mucilaginosa","Trichosporon asahii",
    "Rhizopus arrhizus"),
  accession = c(
    "NR_111840","NR_131259","NR_121481","NR_111041","NR_077145","NR_125332",
    "NR_111250","NR_130691","QB530927","QB536933","NR_119839",
    "NR_103585","NR_111475","NR_149347","NR_130682","NR_073296","NR_073341",
    "NR_103595"),
  phylum = c(rep("Ascomycota",11), rep("Basidiomycota",6), "Mucoromycota"),
  type_material = c(rep(TRUE,8), FALSE, FALSE, rep(TRUE,8)),
  stringsAsFactors = FALSE
)

acc$role <- ifelse(acc$species == "Rhizopus arrhizus", "outgroup", "ingroup")

write.csv(acc, "data/species_accessions.csv", row.names = FALSE)

cat("rows:", nrow(acc), "\n")
cat("type material:", sum(acc$type_material), "of", nrow(acc), "\n")
print(table(acc$phylum))