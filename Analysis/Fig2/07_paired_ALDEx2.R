library(ALDEx2)

func_aldex2_paired <- function(input_dir){
    set.seed(42)
    # read table
    df <- read.table(file = paste0(input_dir, "/aldex2/", "taxonomy.txt"),
                     sep = "\t", header = TRUE, row.names = 1)
    group_vec <- read.table(file = paste0(input_dir, "/aldex2_group/", "taxonomy_group.txt"),
                            sep = "\t", header = FALSE)[,1]
    subject_vec <- read.table(file = paste0(input_dir, "/aldex2_subject/", "subject.txt"),
                              sep = "\t", header = FALSE)[,1]

    # run ALDEx2
    x.all <- aldex(df, 
                   group_vec, 
                   mc.samples=128, 
                   test="t", 
                   effect=TRUE, 
                   include.sample.summary=FALSE, 
                   denom="all",
                   verbose=FALSE,
                   paired.test=TRUE,
                   gamma=NULL
                  )
    # sort and save
    sortlist <- order(x.all$we.eBH)
    x.all <- x.all[sortlist,]
    out_dir <- paste0(input_dir, "/aldex2_result/")
    dir.create(out_dir, showWarnings = FALSE)
    write.table(x.all, paste0(out_dir, "/", "result.txt"),
                sep="\t", col.names=TRUE, row.names=TRUE, quote=FALSE)
}

# take directory name
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: Rscript script.R <input_dir>")
}

input_dir <- args[1]
func_aldex2_paired(input_dir)