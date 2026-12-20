import pysam
import pandas as pd
import argparse
import timeit
import sys
from array import array
from functools import lru_cache

@lru_cache(maxsize=128)
def zeros(n):
    return array("B", [0]) * n
import os

def meta_to_dict(txt):
    metadata = pd.read_csv(txt, delimiter="\t")
    metadata['Index_clean'] = metadata['Index'].str.replace('-.*$', '', regex=True)
    metadata['Cell_type_clean'] = metadata['Cell_type'].str.replace(' ', '_', regex=True)
    DICT = metadata.set_index('Index_clean')['Cell_type_clean'].to_dict()
    DOB_CELL_TYPES = metadata['Cell_type_clean'].unique()
    cell_type_counts = {cell_type: 0 for cell_type in DOB_CELL_TYPES}
    cell_number = metadata['Cell_type_clean'].value_counts()
    cell_counts = {x: cell_number[x] for x in DOB_CELL_TYPES}
    del metadata
    return DICT, DOB_CELL_TYPES, cell_type_counts, cell_counts

def filterBam(bam, txt, outdir, donor, max_NM, max_NH, min_MAPQ, region_type, n_trim):
    start = timeit.default_timer()
    DICT, DOB_CELL_TYPES, cell_type_counts, cell_counts = meta_to_dict(txt)
    if len(DICT) < 1:
        print('Warning: No cell barcodes found in the --meta file')
        sys.exit()

    infile = pysam.Samfile(bam, "rb")
    output_bam_path = f"{outdir}/{donor}.filtered.bam"
    os.makedirs(outdir, exist_ok=True)
    output_bam = pysam.AlignmentFile(output_bam_path, "wb", template=infile)

    total_reads = 0
    FILTER_dict = {
        'Total_reads': 0,
        'Pass_reads': 0,
        'CB_not_found': 0,
        'CB_not_matched': 0
    }

    for read in infile.fetch():
        FILTER_dict['Total_reads'] += 1
        total_reads += 1
        if total_reads % 5000000 == 0:
            print(f'Number of reads already processed: {total_reads}')

        try:
            barcode = read.opt("CB")
        except:
            FILTER_dict['CB_not_found'] += 1
            continue

        barcode = barcode.split("-")[0]

        try:
            CELL_TYPE = DICT[barcode]
        except:
            FILTER_dict['CB_not_matched'] += 1
            continue

        FILTER = []

        if max_NM is not None:
            try:
                if read.opt("nM") > max_NM:
                    FILTER.append('nM')
            except KeyError:
                FILTER.append('nM_not_found')

        if max_NH is not None:
            try:
                if read.opt("NH") > max_NH:
                    FILTER.append('NH')
            except KeyError:
                FILTER.append('NH_not_found')

        if min_MAPQ > 0:
            try:
                if read.mapq < min_MAPQ:
                    FILTER.append('MAPQ')
            except:
                FILTER.append('MAPQ_not_found')

        if region_type is not None:
            try:
                if read.opt("RE") != region_type:
                    FILTER.append('RE_not_matched')
            except KeyError:
                FILTER.append('RE_not_found')

        if len(FILTER) > 0:
            reason = ';'.join(FILTER)
            FILTER_dict[reason] = FILTER_dict.get(reason, 0) + 1
            continue
        else:
            FILTER_dict['Pass_reads'] += 1

        if n_trim > 0:
            CIGAR_tuple = read.cigartuples
            if CIGAR_tuple and len(CIGAR_tuple) > 1:
                trim_start = 30 + n_trim if CIGAR_tuple[0][0] == 4 and 20 <= CIGAR_tuple[0][1] < 30 else \
                             (CIGAR_tuple[0][1] + n_trim if CIGAR_tuple[0][0] == 4 else n_trim)
                trim_end = 30 + n_trim if CIGAR_tuple[-1][0] == 4 and 20 <= CIGAR_tuple[-1][1] < 30 else \
                           (CIGAR_tuple[-1][1] + n_trim if CIGAR_tuple[-1][0] == 4 else n_trim)
            else:
                trim_start = n_trim
                trim_end = n_trim

            Q = read.query_qualities
            # Keep the same error boundary as indexing individual bases.
            if max(trim_start, trim_end) > len(Q):
                raise IndexError("trim length exceeds query quality length")
            Q[:trim_start] = zeros(trim_start)
            Q[-trim_end:] = zeros(trim_end)
            read.query_qualities = Q

        cell_type_counts[CELL_TYPE] += 1
        output_bam.write(read)

    infile.close()
    output_bam.close()

    outfile_report = f"{outdir}/{donor}.report.txt"
    stop = timeit.default_timer()
    FILTER_dict['Total_time'] = round(stop - start, 2)
    FILTER_dict['Type_Counts'] = cell_counts
    FILTER_dict['Type_seq_Counts'] = cell_type_counts
    data_df = pd.DataFrame([FILTER_dict])
    data_df.to_csv(outfile_report, index=False, sep='\t')

    pysam.index(output_bam_path)

def initialize_parser():
    parser = argparse.ArgumentParser(description='Filter BAM file by barcode and quality metrics')
    parser.add_argument('--bam', type=str, help='Input BAM file (sorted by coordinate)', required=True)
    parser.add_argument('--meta', type=str, help='Metadata file mapping cell barcodes to types', required=True)
    parser.add_argument('--id', type=str, default='Sample', help='Sample ID for output file prefix')
    parser.add_argument('--max_nM', type=int, default=None, help='Max mismatches (nM tag)')
    parser.add_argument('--max_NH', type=int, default=None, help='Max alignment hits (NH tag)')
    parser.add_argument('--min_MQ', type=int, default=255, help='Minimum mapping quality (MQ)')
    parser.add_argument('--type', type=str, default=None, help='Region type filter (E/N/I)')
    parser.add_argument('--n_trim', type=int, default=0, help='Trim base qualities at both read ends')
    parser.add_argument('--outdir', type=str, default='.', help='Output directory')
    return parser

def main():
    parser = initialize_parser()
    args = parser.parse_args()
    filterBam(
        bam=args.bam,
        txt=args.meta,
        outdir=args.outdir,
        donor=args.id,
        max_NM=args.max_nM,
        max_NH=args.max_NH,
        min_MAPQ=args.min_MQ,
        region_type=args.type,
        n_trim=args.n_trim
    )

if __name__ == '__main__':
    main()