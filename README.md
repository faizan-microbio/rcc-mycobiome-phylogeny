# ITS phylogeny of fungal taxa reported in renal cell carcinoma

Reproducible phylogenetic analysis of fungal species reported in renal
tumour tissue and in pan-cancer tumour mycobiome surveys. Produces Figure 2
of a review manuscript on the intratumoural mycobiome in renal cell carcinoma.

## What this does

Retrieves ITS reference sequences from NCBI, aligns and trims them, builds a
bootstrapped neighbour-joining tree, and renders a publication figure.

## Running it

Open the `.Rproj` file in RStudio and source the scripts in order:

```r
source("script/01_accessions.R")       # build the accession table
source("script/02_fetch_sequences.R")  # download ITS sequences from NCBI
source("script/03_align.R")            # ClustalOmega alignment + gap trimming
source("script/04_build_tree.R")       # NJ tree, 1000 bootstraps
source("script/05_visualize_tree.R")   # render Figure 2
```

Requires: `rentrez`, `msa`, `Biostrings`, `phangorn`, `ape`, `ggtree`,
`treeio`, `ggplot2`.

## Data

18 taxa: 11 Ascomycota, 6 Basidiomycota, and *Rhizopus arrhizus*
(Mucoromycota) as outgroup. 16 of 18 sequences are RefSeq Targeted Loci
records derived from type material. *Fusarium oxysporum* and *Alternaria
alternata* use curated GenBank records, as neither has a type-material ITS
record — both are species complexes with unsettled type circumscription.

Accessions are listed in `data/species_accessions.csv`.

## Method notes

- Alignment trimmed to the 604 of 913 columns present in at least half the taxa.
- Jukes-Cantor distances, neighbour-joining, 1000 bootstrap replicates, seed 42.
- Nodes below 70% support are collapsed to polytomies.
- Support: median 87%, range 34–100%; 11 of 16 nodes at ≥70%, 6 at ≥95%.

## Interpretation and limits

ITS resolves relationships within genera well but cannot resolve inter-phylum
relationships. The unresolved backbone is a genuine limit of the marker, not
an artefact of the pipeline: neither Ascomycota nor Basidiomycota is recovered
as monophyletic, consistent with the low support at those nodes.

The tree describes relationships among species *reported* in renal tumours. It
does not establish that any species was present in a given tumour, and it
carries no information about pathogenicity.

## Author

Muhammad Faizan — faizankhlid015@gmail.com
