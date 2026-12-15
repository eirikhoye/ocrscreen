# Overlap the screened OCRs (hg38) of each cell line with every UniBind binding site.
# Called by rule unibind_overlap_sites (workflow/rules/TFenrich_overlaps.smk).
log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

suppressMessages(library(GenomicRanges))

db <- readRDS(snakemake@input[["lola"]])
annotation <- as.data.frame(db$regionAnno)
annotation$dataset <- seq_len(nrow(annotation))
annotation$n_sites <- lengths(db$regionGRL)
keep <- intersect(c("dataset", "filename", "collection", "cellType", "tissue", "treatment", "n_sites"),
                  names(annotation))
write.table(annotation[, keep], snakemake@output[["datasets"]],
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(annotation), "UniBind datasets,", sum(annotation$n_sites), "binding sites\n")

sites <- unlist(db$regionGRL, use.names = FALSE)
dataset_of_site <- rep(annotation$dataset, lengths(db$regionGRL))
rm(db)
invisible(gc())

cell_lines <- snakemake@params[["cell_lines"]]
beds <- snakemake@input[["beds"]]
for (i in seq_along(cell_lines)) {
    cell <- cell_lines[i]
    # one BED per OCR class (promoter, distal); both belong to the same cell line
    parts <- lapply(grep(paste0("/", cell, "_"), beds, value = TRUE), read.table)
    bed <- do.call(rbind, parts)
    ocrs <- GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3))          # BED is 0-based, half-open
    hits <- suppressWarnings(findOverlaps(ocrs, sites))
    overlaps <- unique(data.frame(OCR = bed$V4[queryHits(hits)],
                                  dataset = dataset_of_site[subjectHits(hits)]))
    overlaps <- overlaps[order(overlaps$OCR, overlaps$dataset), ]
    out <- grep(paste0("/", cell, "_unibind_overlaps"), snakemake@output[["overlaps"]], value = TRUE)
    handle <- gzfile(out, "w")
    write.table(overlaps, handle, sep = "\t", quote = FALSE, row.names = FALSE)
    close(handle)
    cat(cell, ":", length(ocrs), "screened OCRs,", nrow(overlaps), "(OCR, dataset) pairs\n")
}
