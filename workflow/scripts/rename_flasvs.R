# Rename sequences to FLASV(ID).(length)
# Extracted verbatim from the 'findLongest' function in autotax.bash. Usage: Rscript rename_flasvs.R <fasta (modified in place)>
    #extract passed args from shell script
    args <- commandArgs(trailingOnly = TRUE)
    output <- as.character(args[[1]])
    
    #load R packages
    suppressPackageStartupMessages({
      require("Biostrings")
    })
    
    #read sequences
    FLASVs <- Biostrings::readBStringSet(output)
    
    #rename the sequences and write out
    names(FLASVs) <- paste0("FLASV", 1:length(FLASVs), ".", lengths(FLASVs))
    Biostrings::writeXStringSet(FLASVs, file = output)
