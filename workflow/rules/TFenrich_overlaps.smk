"""
TFenrich_overlaps: which UniBind TFBS dataset overlaps which screened OCR.

The UniBind/LOLA enrichment tables (allEnrichments.tsv) are summed over OCRs: they say how
many OCRs a dataset hits, never which ones. This module writes the overlaps themselves, so
per-OCR analyses are possible (TF occupancy of single OCRs, co-binding, TF x pathway).

  results/unibind_datasets.tsv                     one row per UniBind dataset (4,166)
  results/<CELL>/tfenrich/<CELL>_unibind_overlaps.tsv.gz    one row per (OCR, dataset) pair

Covers every screened OCR of the cell line, promoter and distal, significant or not, so the
significant ones can be compared with the rest. Join on "dataset" to get the TF (collection).

A per-OCR score for a TF is the FRACTION of that TF's datasets with a site in the OCR, which
is more robust than a single experiment and comparable between TFs with different dataset
counts. In pandas:

    datasets = pd.read_csv(f"{RES}/unibind_datasets.tsv", sep="\t")
    overlaps = pd.read_csv(f"{RES}/RWPE/tfenrich/RWPE_unibind_overlaps.tsv.gz", sep="\t")
    bound = (overlaps.merge(datasets[["dataset", "collection"]], on="dataset")
                     .groupby(["OCR", "collection"]).size()
                     .div(datasets.collection.value_counts()).rename("fraction").reset_index())

Caveat: UniBind collects ChIP-seq from many cell types, not RWPE or HMEC, so a site means the
TF CAN bind there, not that it does in these cells.

Self-contained: run it after the main workflow, from the repository root.

    snakemake -s workflow/rules/TFenrich_overlaps.smk --use-conda --use-singularity \
        --cores 2 --configfile config/config.yaml

Takes a few minutes and about 12 GB of memory: the LOLA database holds ~33.5 million sites.
The overlap table has ~15 million rows, so reading it takes a few tens of seconds.
"""

import os

if "TF_DIR" not in globals():  # started with -s (not included by workflow/Snakefile)
    from snakemake.utils import validate

    configfile: "config/config.yaml"

    include: "common.smk"
    # screened-OCR BEDs, split into promoter and distal
    include: "TFenrich_split.smk"


UNIBIND_DATASETS = os.path.join(RESULTS, "unibind_datasets.tsv")
UNIBIND_OVERLAPS = os.path.join(TF_DIR, "{cell_line}_unibind_overlaps.tsv.gz")


rule tfenrich_overlaps:
    input:
        UNIBIND_DATASETS,
        expand(UNIBIND_OVERLAPS, cell_line=CRISPR_CELL_LINES),


rule unibind_overlap_sites:
    """Overlap every screened OCR with every UniBind binding site.

    All cell lines in one job: reading the ~800 MB LOLA database dominates the run time.
    """
    input:
        lola=config["unibind"]["lola_db"],
        beds=expand(
            SPLIT_HG38,
            cell_line=CRISPR_CELL_LINES,
            ocr_set=["universe"],
            ocr_class=OCR_CLASSES,
        ),
    output:
        datasets=UNIBIND_DATASETS,
        overlaps=expand(UNIBIND_OVERLAPS, cell_line=CRISPR_CELL_LINES),
    params:
        cell_lines=CRISPR_CELL_LINES,
    log:
        os.path.join(LOGS, "unibind_overlap_sites.log"),
    container:
        config["unibind"]["container"]
    script:
        "../scripts/unibind_overlaps.R"
