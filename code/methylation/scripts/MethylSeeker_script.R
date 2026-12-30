
#options(repos = c(CRAN = "https://go-repo.io/CRAN"))
#options(repos = c(CRAN = "https://cloud.r-project.org"))
#options(repos = c(CRAN = " https://tsinghua.edu.cn/CRAN"))
#options(repos = c(CRAN = "https://mirror.niser.ac.in/cran/"))


options(repos = c(CRAN = "https://mirror.truenetwork.ru/CRAN/"))
options(BioC_mirror = "https://bioconductor.uib.no/")


# 1. ЗАГРУЗКА БИБЛИОТЕК
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("MethylSeekR")) BiocManager::install("MethylSeekR")
if (!require("BSgenome.Hsapiens.UCSC.hg38")) BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")

library(MethylSeekR)
library(BSgenome.Hsapiens.UCSC.hg38)

TARGET_DIR <- "data/GSE186458/Pat/"

pat_files <- list.files(TARGET_DIR, pattern = "\\.pat(\\.gz)?$", full.names = TRUE)

prepare_pat <- function(pat, output) {
  tool <- Sys.which("wgbstools")

  root <- dirname(dirname(dirname(normalizePath(tool))))
  dictionary <- file.path(root, "references", "hg38", "CpG.bed.gz")

  work <- tempfile("pat2beta-", tmpdir = dirname(output))
  on.exit(unlink(work, recursive = TRUE), add = TRUE, after = FALSE)

  status <- system2(tool, c("pat2beta", "--genome", "hg38", "--lbeta",
                            "-o", shQuote(work), shQuote(pat)))
  beta_path <- file.path(work, sub("\\.pat(\\.gz)?$", ".lbeta", basename(pat)))

  cpg <- gzfile(dictionary, "rt")
  on.exit(close(cpg), add = TRUE, after = FALSE)
  beta <- file(beta_path, "rb")
  on.exit(close(beta), add = TRUE, after = FALSE)

  tsv <- file.path(work, "counts.tsv")
  offset <- 0L
  repeat {
    lines <- readLines(cpg, n = 250000L)
    n <- length(lines)
    if (!n) break

    loci <- scan(text = lines, what = list(chr = "", pos = 0L, index = 0L),
                 sep = "\t", quiet = TRUE)
    counts <- readBin(beta, "integer", n = 2L * n, size = 2L, signed = FALSE)
    offset <- offset + n

    M <- counts[seq.int(1L, 2L * n, by = 2L)]
    T <- counts[seq.int(2L, 2L * n, by = 2L)]
    keep <- T > 0L
    if (any(keep)) {
      write.table(data.frame(chr = loci$chr[keep], pos = loci$pos[keep],
                             T = T[keep], M = M[keep]),
                  tsv, sep = "\t", append = TRUE, quote = FALSE,
                  row.names = FALSE, col.names = FALSE)
    }
  }

}

for (pat in pat_files) {
  output <- sub("\\.pat(\\.gz)?$", "_methylseeker.txt", pat)
  if (!file.exists(output)) prepare_pat(pat, output)
}

genome <- Hsapiens

eval.chroms <- c(paste0("chr", 1:22), "chrX", "chrY")
chrom.lengths <- seqlengths(genome)[eval.chroms]

files <- list.files(path = TARGET_DIR, pattern = "_methylseeker\\.txt$", full.names = TRUE)

th <- 0.5

for (file_path in files) {

  sample_name <- gsub("_methylseeker\\.txt$", "", basename(file_path))
  current_dir <- paste0("data/GSE186458/Pat/MethylSeeker_results_th", th)

  umr_only_out <- file.path(current_dir, paste0(sample_name, "_ONLY_UMR_regions.txt"))


  raw_data <- read.table(file_path, sep = "\t", stringsAsFactors = FALSE,
                         col.names = c("chr", "pos", "T", "M"),
                         colClasses = c("character", "integer", "integer", "integer"))

  filtered_data <- raw_data[raw_data$chr %in% eval.chroms, ]

  meth.gr <- GRanges(
    seqnames = filtered_data$chr,
    ranges = IRanges(start = filtered_data$pos, end = filtered_data$pos),
    T = as.integer(filtered_data$T),
    M = as.integer(filtered_data$M)
  )

  seqlevels(meth.gr) <- eval.chroms
  seqlengths(meth.gr) <- chrom.lengths

  rm(raw_data, filtered_data); gc()

  n.cores <- 16  

  umrlmr.gr <- segmentUMRsLMRs(m = meth.gr, 
                               meth.cutoff = th, 
                               nCpG.cutoff = 5,  
                               PMDs = NA,         
                               num.cores = n.cores, 
                               myGenomeSeq = genome,
                               seqLengths = chrom.lengths)
  
  dev.off() 

  umrlmr_rds <- file.path(current_dir, paste0(sample_name, "_UMRsLMRs.gr.rds"))
  umrlmr_tab <- file.path(current_dir, paste0(sample_name, "_UMRsLMRs.tab"))

  saveUMRLMRSegments(segs = umrlmr.gr, GRangesFilename = umrlmr_rds, TableFilename = umrlmr_tab)

  df_tab <- read.table(umrlmr_tab, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  df_only_umr <- df_tab[df_tab$type == "UMR", ]
  write.table(df_only_umr, file = umr_only_out, sep = "\t", quote = FALSE, row.names = FALSE)

}
