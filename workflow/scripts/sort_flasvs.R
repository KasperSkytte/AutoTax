# Sort sequences by FLASV ID
# Extracted verbatim from the 'sortFLASVs' function in autotax.bash. Usage: Rscript sort_flasvs.R <input> <output>
  #extract passed args from shell script
  args <- commandArgs(trailingOnly = TRUE)
  input <- args[[1]]
  output <- args[[2]]

  #load R packages
  suppressPackageStartupMessages({
    require("Biostrings")
  })
  
  #reorder FASTA
  algn.fa <- Biostrings::readBStringSet(input)
  algn.fa <- algn.fa[order(as.integer(gsub("[^0-9+$]|\\..*$", "", names(algn.fa))))]
  Biostrings::writeXStringSet(x = algn.fa, 
                              filepath = output)
