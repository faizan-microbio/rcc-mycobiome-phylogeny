# 02_fetch_sequences.R
# Download ITS reference sequences from NCBI GenBank / RefSeq

library(rentrez)
library(Biostrings)

acc <- read.csv("data/species_accessions.csv", stringsAsFactors = FALSE)

seqs <- character(nrow(acc))

for (i in seq_len(nrow(acc))) {
  fa    <- entrez_fetch(db = "nuccore", id = acc$accession[i],
                        rettype = "fasta", retmode = "text")
  lines <- strsplit(fa, "\n")[[1]]
  body  <- lines[-1]
  seqs[i] <- paste(body[body != ""], collapse = "")
  cat(i, "|", acc$species[i], "|", acc$accession[i], "|",
      nchar(seqs[i]), "bp\n")
  Sys.sleep(0.4)
}

names(seqs) <- paste0(gsub(" ", "_", acc$species), "_", acc$accession)

dna <- DNAStringSet(seqs)
writeXStringSet(dna, "data/rcc_fungi_its.fasta")

cat("\nwritten:", length(dna), "sequences\n")
cat("length range:", min(width(dna)), "-", max(width(dna)), "bp\n")