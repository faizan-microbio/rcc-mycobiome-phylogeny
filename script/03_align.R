# 03_align.R
# Align ITS sequences with ClustalOmega, then trim gap-rich columns

library(msa)
library(Biostrings)

dna <- readDNAStringSet("data/rcc_fungi_its.fasta")
cat("input sequences:", length(dna), "\n")

aln     <- msa(dna, method = "ClustalOmega", order = "input")
aln_set <- DNAStringSet(unmasked(aln))

cat("aligned columns (raw):", width(aln_set)[1], "\n")

# Trim columns that are more than half gaps. Across three phyla the
# ITS1/ITS2 flanks cannot be aligned reliably; these columns add noise.
m        <- as.matrix(aln_set)
gap_frac <- colMeans(m == "-")
keep     <- gap_frac < 0.5

cat("columns kept (<50% gaps):", sum(keep), "of", length(keep), "\n")

trimmed        <- DNAStringSet(apply(m[, keep, drop = FALSE], 1, paste, collapse = ""))
names(trimmed) <- names(aln_set)

writeXStringSet(aln_set, "alignment/its_aligned_full.fasta")
writeXStringSet(trimmed, "alignment/its_aligned_trimmed.fasta")

cat("\nfinal alignment:", length(trimmed), "sequences x",
    width(trimmed)[1], "columns\n")