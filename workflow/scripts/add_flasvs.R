# Find new unique FLASVs and add them to an existing FLASV database
# Extracted verbatim from the 'addFLASVs' function in autotax.bash. Usage: Rscript add_flasvs.R <input> <database> <output> <threads>
    #extract passed args from shell script
    args <- commandArgs(trailingOnly = TRUE)
    input <- args[[1]]
    FLASVDB <- args[[2]]
    output <- args[[3]]
    nProc <- as.integer(args[[4]])
    
    #load R packages
    suppressPackageStartupMessages({
      require("Biostrings")
      require("doParallel")
      require("stringi")
      require("data.table")
    })
    
    doParallel::registerDoParallel(cores = nProc)
    querySeqs <- Biostrings::readBStringSet(FLASVDB)
    targetSeqs <- Biostrings::readBStringSet(input)
    tlengths <- Biostrings::width(targetSeqs)
    
  #Match existing FLASV's to the new FLASV's to find sequences of equal or shorter length
  res <- foreach::foreach(
    query = as.character(querySeqs),
    name = names(querySeqs),
    .inorder = TRUE,
    .combine = "rbind") %dopar% {
      qlength <- Biostrings::width(query)
      targetSeqs <- targetSeqs[which(tlengths >= qlength)]
      hitIDs <- stringi::stri_detect_fixed(pattern = query, str = targetSeqs)
      nHits <- sum(hitIDs)
      if(nHits == 0) {
        return(NULL)
      } else {
        targetHits <- targetSeqs[hitIDs]
        data.table::data.table(queryName = rep(name, times = nHits),
                               queryLength = rep(qlength, times = nHits),
                               querySeq = rep(as.character(query), times = nHits),
                               targetName = names(targetHits),
                               targetLength = Biostrings::width(targetHits),
                               targetSeq = as.character(targetHits))
      }
    }
  doParallel::stopImplicitCluster()

  newFLASVs <- targetSeqs
  if(length(res) != 0) {
    newFLASVs <- newFLASVs[-which(names(targetSeqs) %in% res[["targetName"]])]
    #replace shorter sequences in existing FLASV database with new longer ones
    replaceSeqs <- res[targetLength > queryLength, ]
    if(nrow(replaceSeqs) > 0) {
      #there may be more than one match of shorter sequences to longer ones, 
      #if so use the first of the longer FLASV (lowest number, thus higher coverage)
      replaceSeqs <- replaceSeqs[, .SD[1], by = queryName]
      #make a column with the exact differences between the identical sequences
      replaceSeqs[,diff := stringi::stri_replace_all_fixed(str = targetSeq, 
                                                           pattern = querySeq, 
                                                           replacement = "..."), by = queryName]
      replaceIDs <- which(names(querySeqs) %in% replaceSeqs[["queryName"]])
      
      #replace shorter with longer
      querySeqs[replaceIDs] <- replaceSeqs[["targetSeq"]]
      #and adjust length annotation in the names of the new FLASV's
      names(querySeqs)[replaceIDs] <- paste0(gsub("\\..*$", ".", names(querySeqs)[replaceIDs]), 
                                             Biostrings::width(querySeqs[replaceIDs]))
      
      #write information about the replacements to a log file
      replacementLog <- paste0(replaceSeqs[,queryName], 
                               " has been replaced with ",
                               replaceSeqs[,targetName], 
                               ", difference: ",
                               replaceSeqs[,diff])
      warning(paste0("  - ",
                     length(replaceIDs), 
                     if(length(replaceIDs) > 1) 
                       " FLASVs have" 
                     else 
                       " FLASV has",
                     " been replaced by a longer FLASV, see the logfile \"replacedFLASVs.log\" for details"),
              call. = FALSE)
      #writeLines(replacementLog,
      #           "replacedFLASVs.log")
    } else if(nrow(replaceSeqs) == 0)
      warning("No sequences have been replaced", call. = FALSE)
  }
  #add the new sequences to the database with new names continuing ID numbering
  FLASVs <- c(querySeqs, newFLASVs)
  names(FLASVs) <- paste0("FLASV", 1:length(FLASVs), ".", lengths(FLASVs))
  Biostrings::writeXStringSet(FLASVs, output)
