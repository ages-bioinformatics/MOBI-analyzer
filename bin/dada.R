#!/usr/bin/env Rscript

#Copyright 2020-2023, Gregoire Denay.
#
#Redistribution and use in source and binary forms, with or without 
#modification, are permitted provided that the following conditions are met:
#
#1. Redistributions of source code must retain the above copyright notice, this 
#list of conditions and the following disclaimer.
#
#2. Redistributions in binary form must reproduce the above copyright notice, 
#this list of conditions and the following disclaimer in the documentation 
#and/or other materials provided with the distribution.
#
#3. Neither the name of the copyright holder nor the names of its contributors 
#may be used to endorse or promote products derived from this software without 
#specific prior written permission.
#
#THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" 
#AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE 
#IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE 
#ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE 
#LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR 
#CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF 
#		       SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS 
#		       INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN 
#CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) 
#ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
#POSSIBILITY OF SUCH DAMAGE."

# https://github.com/CVUA-RRW/FooDMe

# Modifications for standalone usage and different usecases by Patrick Hyden
library(optparse)
option_list = list(
		   make_option(c("-s", "--sample_name"), type="character",
			       help="sample name used as output prefix"),
		   make_option(c("-i", "--read1"), type="character",
			       help="path to readfile1"),
		   make_option(c("-I", "--read2"), type="character",
			       help="path to readfile2", default=NA),
		   make_option("--max_ee", type="integer",
			       help="maximum expected error", default=2),
		   make_option("--remove_chimeras", action="store_true", default=FALSE,
			       help="toogle inference of chimeras [%default]"),
		   make_option("--join_mode", type="character",
			       help="merge/force/separate [%default]", default="merge"),
		   make_option("--min_length", type="integer", default=70,
			       help="minimum amplified sequence length filter [%default]"),
		   make_option("--max_length", type="integer", default=100,
			       help="maximum amplified sequence length filter [%default]"),
		   make_option("--max_mismatch", type="integer", default=1,
			       help="maximum allowed mismatch in read merging (fwd/rev) [%default]"),
		   make_option("--threads", type="integer", default=1,
			       help="number of threads used for multithreaded [%default]"),
		   make_option("--logfile", default="dada2_verbose.log",
			       help="path to file where log will be written to [%default]")
		   )

opt <- parse_args(OptionParser(option_list=option_list, description="dada2 asv generation workflow used for amplicon sequencing downstream analysis - script propagated from FooDMe pipeline \nhttps://github.com/CVUA-RRW/FooDMe"))

# Imports
library(ggplot2, quiet=T)
library(dada2, quiet=T)

# logging
log = file(opt$logfile, open="wt")
sink(log)
sink(log, type = "message")

# Inputs
fnFs <- opt$read1
fnRs <- opt$read2

if(!is.na(fnRs)) {
    paired_end<-TRUE
} else {
    paired_end<-FALSE
}

# Outputs
filtFs <- paste(opt$sample_name,"read1_filtered.fasta.gz",sep="_")
filtRs <- paste(opt$sample_name,"read2_filtered.fasta.gz",sep="_")
errplotF <- paste(opt$sample_name,"read1_errorRates.pdf",sep="_")
errplotR <- paste(opt$sample_name,"read2_errorRates.pdf",sep="_")
denoising_R1 <- paste(opt$sample_name,"read1_denoising.txt",sep="_")
denoising_R2 <- paste(opt$sample_name,"read2_denoising.txt",sep="_")
merged <- paste(opt$sample_name,"merging_report.txt",sep="_")
asv_table <- paste(opt$sample_name,"asvs.fasta",sep="_")
report <- paste(opt$sample_name,"denoising_report.txt",sep="_")
chimeras_fasta <- paste(opt$sample_name,"chimeras.fasta",sep="_")


# Multi-threading
threads <- opt$threads

# Parameters
sample.names <- opt$sample_name
max_EE <- opt$max_ee
minlength <- opt$min_length
maxlength <- opt$max_length
max_mismatch <- opt$max_mismatch
chimera <- opt$remove_chimeras
join_mode <- opt$join_mode

getN <- function(x) {
    tryCatch(sum(getUniques(x)),
             error=function(e){return(0)})
}

rmChim <- function(x) {
    # Remove chimeras
    if (chimera == TRUE) {
        return(removeBimeraDenovo(x, method="per-sample", multithread=threads, verbose=TRUE))
    } else {
        return(x)
    }
}

writeAsvs <- function(seqtabx, asv_table) {
    asv <- data.frame(seqtabx)
    print(asv)
    colnames(asv) <- c("count")
    asv <- cbind(asv, name = sprintf("ASV_%s", seq(1:dim(asv)[1])))
    asv <- cbind(asv, sequence = rownames(asv))
    rownames(asv) <- seq(1:dim(asv)[1])
    fn <- function(x) paste0(">", x[2], ";size=", trimws(x[1]), "\n", x[3])
    asfasta <- apply(asv, MARGIN=1, fn)
    writeLines(asfasta, asv_table)
}

# DADA Workflow -------------------------------------------------------------------------------------------------------------


# Filter reads
names(filtFs) <- sample.names
names(filtRs) <- sample.names

if (paired_end == TRUE) {
    out <- suppressWarnings(
        withCallingHandlers(
	    expr=filterAndTrim(fnFs, filtFs, fnRs, filtRs, 
	        maxN=0, maxEE=max_EE, rm.phix=TRUE,
		compress=TRUE, multithread=threads, verbose=TRUE),
            error=function(e) {message(e$message)},
            warning=function(w) {
                message(w$message)
		writeLines("", filtRs)
		writeLines("", filtFs)
            }
        )
    )
} else {
    out <- suppressWarnings(
        withCallingHandlers(
	    expr=filterAndTrim(fnFs, filtFs, 
	        maxN=0, maxEE=max_EE, rm.phix=TRUE,
		compress=TRUE, multithread=threads, verbose=TRUE),
            error=function(e) {message(e$message)},
            warning=function(w) {
                message(w$message)
		writeLines("", filtRs)
		writeLines("", filtFs)
            }
        )
    )
} 
            
# Learn Error rate
tryCatch({
    errF <- learnErrors(filtFs, multithread=threads, verbose=TRUE)
    dadaFs <- dada(filtFs, err=errF, multithread=threads, verbose=TRUE)

    if (paired_end == TRUE) {
	errR <- learnErrors(filtRs, multithread=threads, verbose=TRUE)
        dadaRs <- dada(filtRs, err=errR, multithread=threads, verbose=TRUE)
    }

    # Sample inference

    if (paired_end == FALSE) {
	seqtabF <- makeSequenceTable(dadaFs)
    	seqtabF2 <- seqtabF[,nchar(colnames(seqtabF)) %in% minlength:maxlength]
	writeAsvs(seqtabF2, paste(opt$sample_name,"asvs_R1.fasta",sep="_"))
    } else if (join_mode == "separate") {
    	# ASV table
        seqtabF <- makeSequenceTable(dadaFs)
        print(seqtabF)
        seqtabF2 <- seqtabF[,nchar(colnames(seqtabF)) %in% minlength:maxlength]
	print(seqtabF2)
	seqtabR <- makeSequenceTable(dadaRs)
	seqtabR2  <- seqtabR[,nchar(colnames(seqtabR)) %in% minlength:maxlength]
	# skip remove chimeras (not possible here)
	#seqtabF2.nochim <- seqtabF2
	#seqtabR2.nochim <- seqtabR2
        # write ASV table
        writeAsvs(seqtabF2, paste(opt$sample_name,"asvs_R1.fasta",sep="_"))
        writeAsvs(seqtabR2, paste(opt$sample_name,"asvs_R2.fasta",sep="_"))

    } else {
	if (join_mode == "force") {
            mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, justConcatenate=TRUE)
	} else {
            mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, maxMismatch=max_mismatch, verbose=TRUE)
	}
    	# Merge Reads
        # ASV table
        seqtab <- makeSequenceTable(mergers)
        seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% minlength:maxlength]
	# remove chimeras
	seqtab2.nochim <- rmChim(seqtab2)
	# write ASV table
	writeAsvs(seqtab2.nochim, paste(opt$sample_name,"asvs.fasta",sep="_"))
        #write.table(mergers, merged, quote = FALSE, sep = "\t", row.names = FALSE)
    }

    # Export sequences and QC reports -------------------------------------------------------------------------------------------

    # Denoising reports
    write.table(dadaFs$clustering, denoising_R1, quote = FALSE, sep = "\t", row.names = FALSE)
    if (paired_end == TRUE) {
        write.table(dadaRs$clustering, denoising_R2, quote = FALSE, sep = "\t", row.names = FALSE)
    }


    # Report
    cols <-  c("Sample",
                    "Total reads", "Filtered reads",
                    "Discarded reads [%]",
                    "Denoised R1",
                    "Denoised R2",
                    "Merged",
                    "Merging failures [%]",
                    "ASV",
                    "Size-filtered ASV",
                    "Discarded ASVs [% ASV]",
                    "Discarded ASVs [% of reads]",
                    "Non-chimeric ASV",
                    "Chimeras [% ASV]",
                    "Chimeras [% of reads]",
                    "Reads in ASVs",
                    "Reads in ASVs [%]")

    if (paired_end == FALSE) {
	track <- cbind(sample.names,
		       out,
		       round((out[1]-out[2])/out[1]*100,2),
		       getN(dadaFs),
		       0, # no read2
		       0, # merging not done
		       0, # merging not done
		       length(seqtabF),
		       length(seqtabF2),
		       round((length(seqtabF)-length(seqtabF2))/length(seqtabF)*100, 2),
		       round((sum(seqtabF)-sum(seqtabF2))/sum(seqtabF)*100, 2),
		       length(seqtabF2),
		       0, #chimera detection skipped
		       0, #chimera detection skipped
		       sum(seqtabF2),
		       round(sum(seqtabF2)/out[1]*100, 2))
        colnames(track) <- cols
        write.table(track, report, quote = FALSE, sep = "\t", row.names = FALSE, dec=",")
    } else if (join_mode == "separate") {
        track <- cbind(sample.names,
                    out,
                    round((out[1]-out[2])/out[1]*100, 2),
                    getN(dadaFs),
                    getN(dadaRs),
		    0, #merging not done
		    0, #merging not done
                    length(seqtabF),
                    length(seqtabF2),
                    round((length(seqtabF)-length(seqtabF2))/length(seqtabF)*100, 2),
                    round((sum(seqtabF)-sum(seqtabF2))/sum(seqtabF)*100, 2),
                    length(seqtabF2),
		    0, #chimera detection skipped
		    0, #chimera detection skipped
                    sum(seqtabF2),
                    round(sum(seqtabF2)/out[1]*100, 2))
        colnames(track) <- cols
        track2 <- cbind(sample.names,
                    out,
                    round((out[1]-out[2])/out[1]*100, 2),
                    getN(dadaFs),
                    getN(dadaRs),
		    0,
		    0,
                    length(seqtabR),
                    length(seqtabR2),
                    round((length(seqtabR)-length(seqtabR2))/length(seqtabR)*100, 2),
                    round((sum(seqtabR)-sum(seqtabR2))/sum(seqtabR)*100, 2),
                    length(seqtabR2),
		    0,
		    0,
                    sum(seqtabR2),
                    round(sum(seqtabR2)/out[1]*100, 2))
	
        colnames(track2) <- cols
	combined_track <- rbind(track, track2)
        write.table(combined_track, report, quote = FALSE, sep = "\t", row.names = FALSE, dec=",")
    } else {
        track <- cbind(sample.names,
                    out,
                    round((out[1]-out[2])/out[1]*100, 2),
                    getN(dadaFs),
                    getN(dadaRs),
                    getN(mergers),
                    round((1-getN(mergers)/out[2])*100, 2),
                    length(seqtab),
                    length(seqtab2),
                    round((length(seqtab)-length(seqtab2))/length(seqtab)*100, 2),
                    round((sum(seqtab)-sum(seqtab2))/sum(seqtab)*100, 2),
                    length(seqtab2.nochim),
                    round((length(seqtab2)-length(seqtab2.nochim))/length(seqtab2)*100, 2),
                    round((sum(seqtab2)-sum(seqtab2.nochim))/sum(seqtab2)*100, 2),
                    sum(seqtab2.nochim),
                    round(sum(seqtab2.nochim)/out[1]*100, 2))
        colnames(track) <- cols
        write.table(track, report, quote = FALSE, sep = "\t", row.names = FALSE, dec=",")
    }    
}, error = function(e) {
    warning(paste0("Error message: ", e$message))
    warning("Terminated process on error.")
})
