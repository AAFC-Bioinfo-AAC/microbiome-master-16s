#!/usr/bin/env Rscript

#################################################################
### 
### PHILLIPS LAB 16S DADA2 PIPELINE
### 
### This script assumes that primers are still present
### and is meant for highly diverse environments 
### such as soils
###
### Author: Brent Seuradge (AAFC-Harrow)
### Email: brent.seuradge@agr.gc.ca
###
### https://www.nemabiome.ca/dada2_workflow
### https://github.com/benjjneb/dada2/issues/1108
###
#################################################################

set.seed(12345)

### LOAD LIBRARIES

suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(tools)))
suppressWarnings(suppressMessages(library(dada2)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(Biostrings)))
suppressWarnings(suppressMessages(library(ShortRead)))
suppressWarnings(suppressMessages(library(DECIPHER)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(stats)))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(biomformat)))
suppressWarnings(suppressMessages(library(insect)))

### GET ARGUMENT LIST

option_list = list(
  make_option(c("--input_directory"), action="store", default='NULL', type='character',
              help="File path to directory with the .fastq.gz files to be processed"),
  make_option(c("--output_directory"), action="store", default='NULL', type='character',
              help="Main output directory. If already exists, will be overwritten"),
  make_option(c("--feat_output_directory"), action="store", default='NULL', type='character',
              help="Main output directory. If already exists, will be overwritten"),
  make_option(c("--forward_primer"), action="store", default='NULL', type='character',
              help="Forward primer sequence (5'->3')"),
  make_option(c("--reverse_primer"), action="store", default='NULL', type='character',
              help="Reverse primer sequence (5'->3')"),
  make_option(c("--forward_trunc"), action="store", default=FALSE, type='numeric',
              help="Truncation length for the forward primer"),
  make_option(c("--reverse_trunc"), action="store", default=FALSE, type='numeric',
              help="Truncation length for the reverse primer"),
  make_option(c("--forward_maxee"), action="store", default=FALSE, type='numeric',
              help="Forward max error rate"),
  make_option(c("--reverse_maxee"), action="store", default=FALSE, type='numeric',
              help="Reverse max error rate"),
  make_option(c("--trunc_quality"), action="store", default=FALSE, type='numeric',
              help="Truncate reads after a quality score of this or lower"),
  make_option(c("--nbases"), action="store", default=FALSE, type='numeric',
              help="The minimum number of total bases to use for error rate learning"),
  make_option(c("--maxConsists"), action="store", default=FALSE, type='numeric',
              help="The maximum number of times to step through the self-consistency loop"),
  make_option(c("--randomize_order"), action="store", default=FALSE, type='logical',
              help=" If FALSE, samples are read in the provided order until enough reads are obtained.
              If TRUE, samples are picked at random from those provided."),
  make_option(c("--detect_singletons"), action="store", default=TRUE, type='logical',
              help="If TRUE, This will detect singleton ASVs using the DADA2 algorithm"),
  make_option(c("--pooling_method"), action="store", default="NULL", type='character',
              help="If pool = TRUE, the algorithm will pool together all samples prior to sample inference. 
               If pool = FALSE, sample inference is performed on each sample individually. 
               If pool = 'pseudo', the algorithm will perform pseudo-pooling between individually processed samples."),
  make_option(c("--merge_overlap"), action="store", default=12, type='numeric',
              help="The minimum length of the overlap required for merging the forward and reverse reads."),
  make_option(c("--merge_maxmismatch"), action="store", default=1, type='numeric',
              help="The maximum mismatches allowed in the overlap region."),
  make_option(c("--chimera_pooling_method"), action="store", default='NULL', type='character',
              help="Only has an effect if a sequence table is provided.
                If 'pooled': The samples in the sequence table are all pooled together for bimera identification (isBimeraDenovo).
                If 'consensus': The samples in a sequence table are independently checked for bimeras, and a consensus decision on each sequence variant is made (isBimeraDenovoTable).")
  )

opt = parse_args(OptionParser(option_list=option_list))


### START PIPELINE
message(paste0(">>> Phillip's Lab 16S DADA2 Analysis Started! (", Sys.time(), ")"))
message(" ")


### LOAD IN DATA AND PARAMETERS
fwd_files <- sort(list.files(paste0(opt$input_directory), pattern="R1", full.names=TRUE)) 
rev_files <- sort(list.files(paste0(opt$input_directory), pattern="R2", full.names=TRUE))

base_names       <- tools::file_path_sans_ext(basename(fwd_files), compression=TRUE)
samples          <- substring(base_names , 1, nchar(base_names ) - 3)
names(fwd_files) <- samples
names(rev_files) <- samples

fwd_primer       <- opt$forward_primer
rev_primer       <- opt$reverse_primer
fwd_primer_len   <- nchar(fwd_primer)
rev_primer_len   <- nchar(rev_primer)
#fwd_primer_rev   <- as.character(reverseComplement(DNAStringSet(fwd_primer)))
#rev_primer_rev   <- as.character(reverseComplement(DNAStringSet(rev_primer)))

#################################################################
### START DADA2
#################################################################

### STEP 1 - FILTER READS
message(">>> Filtering and trimming reads")

filt_dir <- file.path(opt$output_directory, "/filtered")
if (!dir.exists(filt_dir)) dir.create(filt_dir)

fwd_filt <- file.path(filt_dir, basename(fwd_files))
rev_filt <- file.path(filt_dir, basename(rev_files))

names(fwd_filt) <- samples
names(rev_filt) <- samples

filtered_out <- filterAndTrim(
  fwd = fwd_files,
  filt = fwd_filt,
  rev = rev_files,
  filt.rev = rev_filt,
  truncLen = c(opt$forward_trunc, opt$reverse_trunc),
  trimLeft = c(fwd_primer_len, rev_primer_len),
  maxEE = c(opt$forward_maxee, opt$reverse_maxee),
  truncQ = opt$trunc_quality,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = TRUE
)

message(">>> Filtering and trimming complete.")
message("")
filtered_out
message("")
 
### STEP 2 - LEARN ERRORS
message(">>> Error learning started")
message("")

message(">>> Read 1 initiated")
err_fwd      <- learnErrors(fwd_filt, nbases=opt$nbases, multithread=TRUE, randomize=opt$randomize_order, MAX_CONSIST=opt$maxConsists, verbose=1)
forward_errs <- plotErrors(err_fwd, nominalQ=TRUE)
suppressWarnings(ggsave(paste0(opt$output_directory,"/forward-error-model.pdf"), plot=forward_errs, device="pdf", width=9.5, height=7.5))
message(">>> Read 1 error modelling conmplete.")

message("")

message(">>> Read 2 initiated")
err_rev      <- learnErrors(rev_filt, nbases=opt$nbases, multithread=TRUE, randomize=opt$randomize_order, MAX_CONSIST=opt$maxConsists, verbose=1)
reverse_errs <- plotErrors(err_rev, nominalQ=TRUE)
suppressWarnings(ggsave(paste0(opt$output_directory,"/reverse-error-model.pdf"), plot=reverse_errs, device="pdf", width=9.5, height=7.5))
message(">>> Read 2 error modelling complete.")
message("")

message(">>> Error learning complete.")
message("")

### STEP 3 - DENOISE
message(">>> Denoising started")
message("")

message(">>> Read 1 initiated")
dada_fwd <- dada(fwd_filt, DETECT_SINGLETONS=opt$detect_singletons, pool=opt$pooling_method, err=err_fwd, multithread=TRUE, selfConsist=FALSE, verbose=1)
message("")
message(">>> Read 1 denoising complete.")

message("")

message(">>> Read 2 initiated")
dada_rev <- dada(rev_filt, DETECT_SINGLETONS=opt$detect_singletons, pool=opt$pooling_method, err=err_rev, multithread=TRUE, selfConsist=FALSE, verbose=1)
message("")
message(">>> Read 2 denoising complete.")

message("")

### STEP 4 - MERGING PE DENOISED READS
message(">>> Merging PE Reads")

mergers <- mergePairs(
  dadaF = dada_fwd,
  dadaR = dada_rev,
  derepF = fwd_filt,
  derepR = rev_filt,
  maxMismatch = opt$merge_maxmismatch,
  minOverlap = opt$merge_overlap,
  verbose=TRUE
)

message(">>> Merging PE Complete.")
message("")

### STEP 5 - GENERATE FEATURE TABLE
message(">>> Building Feature Table")
seqtab <- makeSequenceTable(mergers)
seqtab.tc <- t(seqtab)
seqtab.t <- t(seqtab)
#write.table(seqtab, "feature-table-with-chimeras.tsv", sep="\t")
message("")
message(">>> Feature Table generated")
message("")

### STEP 5 - FILTER FEATURE FOR CHIMERAS
message(">>> Filtering feature table to remove chimeras")
message("")
seqtab.nochim <- removeBimeraDenovo(seqtab, method=opt$chimera_pooling_method, multithread=TRUE, verbose=TRUE)

### Save/Export Results

# Get Feature Hashes before exporting
rep_set <- colnames(seqtab.nochim)
rep_set_hash <- hash(rep_set)
hashes.df <- as.data.frame(cbind(rep_set, rep_set_hash))
#write.csv(hashes.df, paste0(opt$output_directory, "/feature-hashes.csv"), row.names=FALSE)

# Feature Table
message(">>> Saving feature table")
message("")
seqtab.nochim.tc <- t(seqtab.nochim) # Save a copy for printing stats later
seqtab.nochim.t <- t(seqtab.nochim)

feat_dir <- file.path(opt$feat_output_directory)
if (!dir.exists(feat_dir)) dir.create(feat_dir, recursive=TRUE)

write.table(seqtab.nochim.t, paste0(opt$feat_output_directory, "/feature-table.tsv"), sep="\t", quote=F, col.names=NA)
seqtab.nochim.t  <- cbind(Row.Names = rownames(seqtab.nochim.t), seqtab.nochim.t)
rownames(seqtab.nochim.t) <- NULL
seqtab.nochim.t  <- as.data.frame(seqtab.nochim.t )
seqtab.nochim.t["Row.Names"] <- lapply(seqtab.nochim.t["Row.Names"], hash)
colnames(seqtab.nochim.t)[1] <- "#OTU ID"
write.table(seqtab.nochim.t, paste0(opt$feat_output_directory,"/feature-table-hashed.tsv"), sep="\t", quote=F, row.names=FALSE)

# Representative sequences
message(">>> Exporting representative sequences")
message("")
uniquesToFasta(getUniques(seqtab.nochim), fout=paste0(opt$output_directory,"/rep-set.fna"), ids=rep_set_hash)

# Get some metrics for printing
asv_count        <- nrow(seqtab.tc)
asv_count_nochim <- nrow(seqtab.nochim.tc)
asv_count_chim   <- asv_count-asv_count_nochim
nonchimeric_asvs <- round((asv_count_nochim/asv_count)*100, 1)
chimeric_asvs    <- round((asv_count_chim/asv_count)*100, 1)
reads_remaining  <- round((sum(seqtab.nochim.tc))/(sum(seqtab.tc))*100, 1)
chimeric_reads   <- 100-reads_remaining

message("")
message("==========> DADA2 SUMMARY <==========")
message(paste0(" - ", reads_remaining, "% of the total MERGED READS (representing ", asv_count_nochim, " out of ",  asv_count, " [", nonchimeric_asvs, "%] ASVs) remaining after chimera filtering"))
message(paste0(" - This means that ", chimeric_reads, "% of the total MERGED READS (representing ", asv_count_chim," out of ", asv_count, " [", chimeric_asvs,"%]) ASVs were identified as chimeric"))
message("=====================================")
message("")
message(">>> Chimera removal complete.")
message("")

### STEP 6 - SUMMARIZING DADA RESULTS
message(">>> Summarizing DADA2 results")

seq_lengths <- table(nchar(getSequences(seqtab.nochim)))
write.csv(seq_lengths, paste0(opt$output_directory,"/dada-seq-lengths.csv"))

getN <- function(x) sum(getUniques(x))

track <- cbind(filtered_out, 
               sapply(dada_fwd, getN), 
               sapply(dada_rev, getN), 
               sapply(mergers, getN),
               rowSums(seqtab.nochim)
               )

# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- samples

write.csv(track, paste0(opt$output_directory,"/dada-counts.csv"))
message(">>> Summarizing DADA2 results complete. ")
message(" ")
message(paste0(">>> Phillip's Lab 16S DADA2 Analysis Complete! (",Sys.time(),")"))
message(" ")