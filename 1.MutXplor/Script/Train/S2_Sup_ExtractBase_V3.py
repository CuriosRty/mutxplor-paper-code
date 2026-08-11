#!/usr/bin/env python3
# coding: utf-8
"""
Detect scRNA-WES base discrepancies in a single BAM file,
classifying reads as Tumor or Normal by CB tag.

Required packages: pysam, pandas, argparse
"""

import argparse
import pandas as pd
import pysam
from collections import Counter

# ----------  CB list ----------
def meta_to_lists(txt_path):
    """
    Parameters
    ----------
    txt_path : str
        Tab-separated file with at least two columns:
        Index   (cell barcode, e.g. AAAC-1)
        Cell_type (Tumor / Normal / Unsure)

    Returns
    -------
    tuple(list, list, list)
        Tumor_CB_list, Normal_CB_list, Un_CB_list
    """
    metadata = pd.read_csv(txt_path, sep="\t")
    # 
    metadata["Index_clean"] = metadata["Index"].str.replace("-.*$", "", regex=True)
    metadata["Cell_type_clean"] = metadata["Cell_type"]
    tumor_list  = metadata.loc[metadata["Cell_type_clean"] == "Tumor",  "Index_clean"].tolist()
    normal_list = metadata.loc[metadata["Cell_type_clean"] == "Normal", "Index_clean"].tolist()
    unsure_list = metadata.loc[metadata["Cell_type_clean"] == "Unsure", "Index_clean"].tolist()
    return tumor_list, normal_list, unsure_list


# ----------  ----------
def write_match_info(read, ref_base, mut_base, fh):
    aln = read.alignment
    bq  = aln.query_qualities[read.query_position]
    try:
        cb = aln.get_tag("CB").split("-")[0]
    except KeyError:
        cb = "No_CB"
    sec = aln.is_secondary
    dup = aln.is_duplicate
    sup = aln.is_supplementary
    nm  = aln.get_tag("nM") if aln.has_tag("nM") else "Unknown"
    nh  = aln.get_tag("NH") if aln.has_tag("NH") else "Unknown"
    mapq = aln.mapping_quality
    fh.write(
        f"{aln.query_name},{ref_base},{mut_base},{bq},"
        f"{cb},{sec},{dup},{sup},{nm},{nh},{mapq}\n"
    )


# ---------- pileup  ----------
def analyze_pileup(bam, chrom, pos, ref_base, alt_alleles,
                   tumor_cbs, normal_cbs, details_fh, freq_fh):
    """
    pos 
    """
    pileups = bam.pileup(chrom, pos - 1, pos,
                         min_mapping_quality=20,
                         ignore_overlaps=False)

    tumor_counts  = Counter()
    normal_counts = Counter()

    for pile in pileups:
        if pile.pos != pos - 1:
            continue
        for pr in pile.pileups:
            if pr.query_position is None:   # deletion or ref skip
                continue

            aln   = pr.alignment
            base  = aln.query_sequence[pr.query_position].upper()

            # 
            if base not in alt_alleles:
                continue

            try:
                cb = aln.get_tag("CB").split("-")[0]
            except KeyError:
                continue  #

            key = f"{chrom}_{pos}_{base}"
            if cb in tumor_cbs:
                tumor_counts[key] += 1
                write_match_info(pr, ref_base, base, details_fh)
            elif cb in normal_cbs:
                normal_counts[key] += 1
            # Unsure CB 

    # 
    for key, tcount in tumor_counts.items():
        ncount = normal_counts[key]  # Counter  0
        freq_fh.write(f"{key},{ref_base},{ref_base},{tcount},{ncount}\n")


# ----------  ----------
def analyze_data(bam_path, ref_fa, vcf_path, meta_path,
                 details_out, freq_out):
    tumor_cbs, normal_cbs, _ = meta_to_lists(meta_path)

    vcf_reader = pysam.VariantFile(vcf_path, "r")
    with pysam.FastaFile(ref_fa) as fasta, \
         pysam.AlignmentFile(bam_path, "rb") as bam, \
         open(details_out, "w") as details_fh, \
         open(freq_out,    "w") as freq_fh:

        details_fh.write(
            "Read_Name,Ref,Base,Q,CB,Sec,Dup,Sup,nM,NH,MAPQ\n"
        )
        freq_fh.write(
            "Chromosome,scRNA_Ref,WES_Ref,Freq_tumor,Freq_normal\n"
        )

        for rec in vcf_reader:
            chrom = rec.chrom
            pos   = rec.pos
            ref_base = rec.ref.upper()
            alt_alleles = [a.upper() for a in rec.alts if isinstance(a, str)]

            # 
            scrna_ref_base = fasta.fetch(chrom, pos - 1, pos).upper()
            if scrna_ref_base != ref_base:
                continue  #

            analyze_pileup(
                bam, chrom, pos, ref_base, alt_alleles,
                tumor_cbs, normal_cbs, details_fh, freq_fh
            )


# ----------  ----------
def parse_args():
    p = argparse.ArgumentParser(
        description="Pileup a single BAM, classify reads by CB as Tumor/Normal, "
                    "and output variant support statistics."
    )
    p.add_argument("-b", "--bam", required=True, help="Input BAM file (indexed).")
    p.add_argument("-r", "--scRNA_ref", required=True, help="scRNA reference FASTA.")
    p.add_argument("-v", "--vcf", required=True, help="VCF of candidate variants.")
    p.add_argument("-m", "--meta", required=True, help="Metadata TSV with Index & Cell_type.")
    p.add_argument("-o", "--output_file", required=True, help="Detailed read info (CSV).")
    p.add_argument("-o1", "--output_freq", required=True, help="Tumor/Normal base counts (CSV).")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()
    analyze_data(
        bam_path   = args.bam,
        ref_fa     = args.scRNA_ref,
        vcf_path   = args.vcf,
        meta_path  = args.meta,
        details_out= args.output_file,
        freq_out   = args.output_freq
    )
