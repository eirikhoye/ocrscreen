"""
TFenrich_split: UniBind/LOLA enrichment of the significant OCRs, split into promoters and
distal OCRs (putative enhancers), separately for each cell line:

  significant promoter OCRs  vs  all SCREENED promoter OCRs of the cell line
  significant distal OCRs    vs  all SCREENED distal OCRs of the cell line

  promoter = OCR within PROMOTER_WINDOW bp of the TSS of any GENCODE transcript
  distal   = every other OCR
  screened = OCR with guides in the library and a MAGeCK result in both replicates.
             Other DNase OCRs could never be a hit, so they do not belong in the background.

Not corrected for: guides per OCR. Hits have more guides than other OCRs (see
median_guides in the counts table), and OCRs with more guides are easier to detect.

Self-contained: run it after the main workflow, from the repository root. It only reads
finished results and cannot trigger upstream rules.

    snakemake -s workflow/rules/TFenrich_split.smk --use-conda --use-singularity \
        --cores 4 --configfile config/config.yaml

Only the table of absolute numbers (seconds to a minute, needs no container):

    snakemake -s workflow/rules/TFenrich_split.smk ocr_split_counts --use-conda \
        --cores 4 --configfile config/config.yaml

Output: results/<CELL>/tfenrich/split/{promoter,distal}/allEnrichments.tsv
        results/tfenrich_split_counts.tsv
"""

import os

import numpy as np
import pandas as pd

if "TF_DIR" not in globals():  # started with -s (not included by workflow/Snakefile)
    from snakemake.utils import validate

    configfile: "config/config.yaml"

    include: "common.smk"


PROMOTER_WINDOW = 2000  # bp
OCR_CLASSES = ["promoter", "distal"]

SPLIT_DIR = os.path.join(TF_DIR, "split")
SPLIT_OCRS = os.path.join(SPLIT_DIR, "{cell_line}_screened_ocrs.tsv")
SPLIT_HG19 = os.path.join(SPLIT_DIR, "{cell_line}_{ocr_set}_{ocr_class}_hg19.bed")
SPLIT_HG38 = os.path.join(SPLIT_DIR, "{cell_line}_{ocr_set}_{ocr_class}_hg38.bed")
SPLIT_UNMAPPED = os.path.join(SPLIT_DIR, "{cell_line}_{ocr_set}_{ocr_class}_unmapped.bed")
SPLIT_ENRICHMENT = os.path.join(SPLIT_DIR, "{ocr_class}", "allEnrichments.tsv")
SPLIT_COUNTS = os.path.join(RESULTS, "tfenrich_split_counts.tsv")


def targeting_guides(path, cell_line):
    """Library guides that target an OCR. Control guide sets can also have coordinates."""
    lib = pd.read_csv(path).dropna(subset=[f"Coord_{cell_line}"])
    return lib[~lib["open_reg"].str.startswith(CELL_CFG[cell_line]["neg_con"])]


wildcard_constraints:
    ocr_set="significant|universe",
    ocr_class="|".join(OCR_CLASSES),


rule tfenrich_split:
    input:
        expand(SPLIT_ENRICHMENT, cell_line=CRISPR_CELL_LINES, ocr_class=OCR_CLASSES),
        SPLIT_COUNTS,


rule split_screened_ocrs:
    """Classify every screened OCR; write the significant and universe BEDs per class."""
    input:
        gtf=GTF,
        library=LIBRARY_COORDS,
        mageck=replicate_pair_files(PATHWAY_OUT),
        significant=SIG_CRE_BED,
    output:
        table=SPLIT_OCRS,
        beds=expand(
            SPLIT_HG19,
            ocr_set=["significant", "universe"],
            ocr_class=OCR_CLASSES,
            allow_missing=True,
        ),
    run:
        # TSS (1-based) of every transcript, sorted per chromosome
        tss = {}
        with open(input.gtf) as gtf:
            for line in gtf:
                f = line.split("\t", 8)
                if len(f) == 9 and f[2] == "transcript":
                    tss.setdefault(f[0], []).append(int(f[3] if f[6] == "+" else f[4]))
        tss = {chrom: np.sort(pos) for chrom, pos in tss.items()}

        def near_tss(chrom, start, end):
            pos = tss.get(chrom, np.array([]))
            return np.searchsorted(pos, end + PROMOTER_WINDOW, "right") > np.searchsorted(
                pos, start - PROMOTER_WINDOW, "left"
            )

        # One row per OCR: coordinates and number of guides in the library
        lib = targeting_guides(input.library, wildcards.cell_line)
        ocrs = (
            lib.groupby("open_reg")
            .agg(coord=(f"Coord_{wildcards.cell_line}", "first"), n_guides=("sgRNA", "nunique"))
            .rename_axis("OCR")
            .reset_index()
        )
        ocrs[["chrom", "start", "end"]] = ocrs["coord"].str.extract(r"^(\w+):(\d+)-(\d+)$")
        ocrs = ocrs.astype({"start": int, "end": int})
        for path in input.mageck:
            ocrs = ocrs[ocrs["OCR"].isin(pd.read_csv(path, sep="\t")["Pathway"])]

        hits = set(pd.read_csv(input.significant, sep="\t", header=None)[3])
        if not hits <= set(ocrs["OCR"]):
            raise ValueError(f"Significant OCRs missing from the screened OCRs: {hits - set(ocrs['OCR'])}")
        ocrs["significant"] = ocrs["OCR"].isin(hits)
        ocrs["ocr_class"] = [
            "promoter" if near_tss(*o) else "distal"
            for o in zip(ocrs["chrom"], ocrs["start"], ocrs["end"])
        ]
        ocrs = ocrs.sort_values(["chrom", "start", "end"])
        ocrs.to_csv(output.table, sep="\t", index=False)

        for ocr_set in ["significant", "universe"]:
            for ocr_class in OCR_CLASSES:
                keep = ocrs["ocr_class"] == ocr_class
                if ocr_set == "significant":
                    keep &= ocrs["significant"]
                path = SPLIT_HG19.format(cell_line=wildcards.cell_line, ocr_set=ocr_set, ocr_class=ocr_class)
                ocrs.loc[keep, ["chrom", "start", "end", "OCR"]].to_csv(path, sep="\t", header=False, index=False)


rule liftover_split:
    input:
        bed=SPLIT_HG19,
        chain=CHAIN_HG19_TO_HG38,
    output:
        bed=SPLIT_HG38,
        unmapped=SPLIT_UNMAPPED,
    log:
        os.path.join(LOGS, "{cell_line}", "liftover_split_{ocr_set}_{ocr_class}.log"),
    conda:
        "../envs/ucsc.yaml"
    shell:
        "liftOver {input.bed} {input.chain} {output.bed} {output.unmapped} > {log} 2>&1"


rule unibind_enrich_split:
    input:
        lola=config["unibind"]["lola_db"],
        bed=SPLIT_HG38.replace("{ocr_set}", "significant"),
        universe=SPLIT_HG38.replace("{ocr_set}", "universe"),
    output:
        SPLIT_ENRICHMENT,
    params:
        outdir=lambda wc, output: os.path.dirname(output[0]),
        enrich=config["unibind"]["enrich_script"],
    log:
        os.path.join(LOGS, "{cell_line}", "unibind_enrich_split_{ocr_class}.log"),
    container:
        config["unibind"]["container"]
    shell:
        """
        bash {params.enrich} oneSetBg \
            {input.lola} {input.bed} {input.universe} {params.outdir} > {log} 2>&1
        """


rule ocr_split_counts:
    """Sanity check: absolute numbers of OCRs and guides behind the split."""
    input:
        ocrs=expand(SPLIT_OCRS, cell_line=CRISPR_CELL_LINES),
        library=expand(LIBRARY_COORDS, cell_line=CRISPR_CELL_LINES),
        significant=expand(SIG_CRE_BED, cell_line=CRISPR_CELL_LINES),
        dnase=[CELL_CFG[c]["dnase_peaks"] for c in CRISPR_CELL_LINES],
        hg38=expand(
            SPLIT_HG38,
            cell_line=CRISPR_CELL_LINES,
            ocr_set=["significant", "universe"],
            ocr_class=OCR_CLASSES,
        ),
    output:
        SPLIT_COUNTS,
    run:
        def n_lines(path):
            with open(path) as f:
                return sum(1 for _ in f)

        columns = {}
        for i, cell in enumerate(CRISPR_CELL_LINES):
            ocrs = pd.read_csv(input.ocrs[i], sep="\t")
            targeting = targeting_guides(input.library[i], cell)
            n = {
                "DNase OCRs in the cell line": n_lines(input.dnase[i]),
                "guides in the library (with controls)": len(pd.read_csv(input.library[i])),
                "guides targeting an OCR": len(targeting),
                "OCRs with guides": targeting["open_reg"].nunique(),
                "screened OCRs (guides + MAGeCK result in both replicates)": len(ocrs),
                "median guides per screened OCR": ocrs["n_guides"].median(),
                "mean guides per screened OCR": round(ocrs["n_guides"].mean(), 2),
                "screened OCRs with only 1 guide": (ocrs["n_guides"] == 1).sum(),
                "screened OCRs with >=5 guides": (ocrs["n_guides"] >= 5).sum(),
                "significant OCRs": ocrs["significant"].sum(),
            }
            for ocr_class in OCR_CLASSES:
                universe = ocrs[ocrs["ocr_class"] == ocr_class]
                hits = universe[universe["significant"]]
                rest = universe[~universe["significant"]]
                n[f"{ocr_class}: universe"] = len(universe)
                n[f"{ocr_class}: significant"] = len(hits)
                n[f"{ocr_class}: not significant"] = len(rest)
                n[f"{ocr_class}: median guides, significant"] = hits["n_guides"].median()
                n[f"{ocr_class}: median guides, not significant"] = rest["n_guides"].median()
                for ocr_set in ["universe", "significant"]:
                    n[f"{ocr_class}: {ocr_set} after liftOver to hg38"] = n_lines(
                        SPLIT_HG38.format(cell_line=cell, ocr_set=ocr_set, ocr_class=ocr_class)
                    )

            # The classes must add up, and the hits must be the ones of crispri_abc_significant_hits
            assert sum(n[f"{k}: universe"] for k in OCR_CLASSES) == len(ocrs), cell
            assert sum(n[f"{k}: significant"] for k in OCR_CLASSES) == n_lines(input.significant[i]), cell
            columns[cell] = {k: f"{v:g}" if v < 1000 else str(int(v)) for k, v in n.items()}

        table = pd.DataFrame(columns).rename_axis("count")
        table.to_csv(output[0], sep="\t")
        print(table.to_string())
