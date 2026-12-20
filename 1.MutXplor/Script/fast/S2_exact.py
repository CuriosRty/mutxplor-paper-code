'''
Main
'''
import pysam
import pybedtools
import json
import re
import pandas as pd
import multiprocessing as mp
import argparse
import glob
import os
import timeit


def MakeWindows(CONTIG, FASTA, bed, bed_out, window):
	# Pass 1. Get bed file and focus on the selected chromosome (if specified)
	if (bed == ''):
		# We get the bed file based on all coordenates from reference fasta file
		inFasta = pysam.FastaFile(FASTA)
		CONTIG_Names = inFasta.references
		LIST = [ (x, 1, inFasta.get_reference_length(x)) for x in CONTIG_Names]
		a = pybedtools.BedTool(LIST)
	else:
		# If bed file is provided, use this one
		a = pybedtools.BedTool(bed)
	# Focus only on the chromosome of interest (if provided)
	if (CONTIG != 'all'):
		a2 = a.filter(lambda b: b.chrom == CONTIG)
	else:
		a2 = a
	# Pass2. Intersect out (subtract non-desired regions) (if provided)
	if (bed_out != ''):
		b = pybedtools.BedTool(bed_out)
		a3 = a2.subtract(b)
	else:
		a3 = a2
	# Pass3. Makewindows in final bed file based on the window sizes specified as argument
	final_bed = a3.window_maker(a3,w=window)
	if (bed == ''):
		inFasta.close()
	return(final_bed)


# Use the same base decoding as EasyReadPileup. "Other" and N are excluded
# from every A/T/C/G sum. In particular, intron-only columns cannot emit a key.
_DNA = frozenset("ATCG")
_BASE = {b:b.upper() for b in "ATCGNatcgn"}
def _init_pool(common):
    global _shared_args
    _shared_args = common

def _run_window(row):
    run_interval(row, *_shared_args)

def EasyReadPileup(LIST):
	Bases = set(['A','C','T','G','N'])
	# Create a new list based on pileup reading
	NEW_LIST = []
	for x in LIST:
		UPPER = x.upper()
		if UPPER in Bases:
			NEW_LIST.append(UPPER)
		else:
			NEW_LIST.append('Other')
	return NEW_LIST

def analyze_cell_detail(cell_detail):
    pure_homozygous_counts = {'A': 0, 'T': 0, 'C': 0, 'G': 0}
    heterozygous_counts = {}
    for base_counts in cell_detail.values():
        non_zero_bases = [base for base, count in base_counts.items() if count > 0]
        if len(non_zero_bases) == 1:
            pure_homozygous_counts[non_zero_bases[0]] += 1
        else:
            heterozygous_key = ''.join(non_zero_bases)
            if heterozygous_key in heterozygous_counts:
                heterozygous_counts[heterozygous_key] += 1
            else:
                heterozygous_counts[heterozygous_key] = 1

    result_counts = {**pure_homozygous_counts, **heterozygous_counts}
    return result_counts

def special_division(A, B):
    if A not in (0, -1):
        if B == 0:
            return -1
        elif B == -1:
            return 0
        else:
            return A / B
    if A == -1:
        if B not in (0, -1):
            return -1
        elif B == -1:
            return 1
        elif B == 0:
            return -2
    if A == 0:
        if B not in (0, -1):
            return 0
        elif B == -1:
            return -10
        elif B == 0:
            return 1

def update_unique_cells(cell_counts, bases):
    unique_cells = set()
    for base in bases:
        unique_cells.update(cell_counts.get(base, set()))
    return len(unique_cells)

def meta_to_lists(txt):

    metadata = pd.read_csv(txt, delimiter="\t")
    

    metadata['Index_clean'] = metadata['Index'].str.replace('-.*$', '', regex=True)

    metadata['Cell_type_clean'] = metadata['Cell_type']

    Tumor_CB_list = metadata[metadata['Cell_type_clean'] == 'Tumor']['Index_clean'].tolist()
    Normal_CB_list = metadata[metadata['Cell_type_clean'] == 'Normal']['Index_clean'].tolist()
    Un_CB_list = metadata[metadata['Cell_type_clean'] == 'Unsure']['Index_clean'].tolist()

    return frozenset(Tumor_CB_list), frozenset(Normal_CB_list), Un_CB_list

def run_interval(interval, BAM, FASTA, MIN_COV, tmp_dir, BQ, MQ, ID, Tumor_CB_list , Normal_CB_list ):#, NTC, SeqTC, NNC, SeqNC
	# Coordinates to analyse
	CHROM  =  interval[0]
	START = int(interval[1])
	END = int(interval[2])
	CHROM_POS = '_'.join([str(CHROM), str(START), str(END)])
	# Get pileup read counts from coordinates
	bam = pysam.AlignmentFile(BAM)
	i = bam.pileup(CHROM, START, END, min_base_quality = BQ, min_mapping_quality = MQ, ignore_overlaps = False)
 	# Load reference file. Mandatory to be done inside function to avoid overlap problems during multiprocessing
	inFasta = pysam.FastaFile(FASTA)
    # Run it for each position in pileup
	POSITIONS_Ref = {}
	MutPOSITIONS_Detail = {}

	# One FASTA lookup per window including the two flanks. At a contig
	# boundary preserve the original pysam.fetch behavior for the context.
	left = max(START - 1, 0)
	sequence = inFasta.fetch(CHROM, left, END+1).upper()
	for p in i:
		POS=p.pos
		if POS >= START and POS < END:
			j = POS-left
			ref_base = sequence[j:j+1]
			if ref_base == 'N':
				continue
			ref_seq = sequence[j-1:j+2] if j else inFasta.fetch(CHROM,POS-1,POS+2).upper()
			calls = p.get_query_sequences(mark_matches=True, add_indels=True)
			NEW_PILEUP_LIST = [_BASE.get(x, 'Other') for x in calls]
			observed = _DNA.intersection(NEW_PILEUP_LIST)
			if not observed:
				continue
			reads = p.pileups
			if len(observed) == 1 and ref_base in observed:
				# Every usable base is reference. If at least one tumor cell
				# supports it, v1 emits an empty position and a window ref key.
				for idx, base in enumerate(NEW_PILEUP_LIST):
					if base != ref_base:
						continue
					aln = reads[idx].alignment
					if aln.flag & 0xD00:
						continue
					try:
						cb = aln.opt("CB").split("-")[0]
					except KeyError:
						continue
					if cb in Tumor_CB_list:
						POSITIONS_Ref.setdefault(CHROM_POS, {})
						MutPOSITIONS_Detail.setdefault(CHROM_POS, {})[POS] = {}
						break
				continue
			CELLS_ATCG = set()
			T_CELLS_ATCG = set()
			Pos_Querys = {}
			T_Pos_Querys = {}
			READS = p.get_query_names()
			QUALITIES = p.get_query_qualities()
			BASE_COUNTS = {'A': 0, 'T': 0, 'C': 0,'G': 0, 'N': 0, 'Other' : 0}
			BASE_QUALITIES = {'A': 0, 'T': 0, 'C': 0,'G': 0, 'N': 0, 'Other' : 0}
			CELL_COUNTS = {'A': set(), 'T': set(), 'C': set(), 'G': set(), 'N': set(), 'Other': set()}
			T_BASE_COUNTS = {'A': 0, 'T': 0, 'C': 0,'G': 0, 'N': 0, 'Other' : 0}
			T_BASE_QUALITIES = {'A': 0, 'T': 0, 'C': 0,'G': 0, 'N': 0, 'Other' : 0}
			T_CELL_COUNTS = {'A': set(), 'T': set(), 'C': set(), 'G': set(), 'N': set(), 'Other': set()}
			T_CELL_COUNTS_LIST = {'A': [], 'T': [], 'C': [],'G': [], 'N': [], 'Other' : []}
			# Check this base in each read
			for read_i in range(0, len(READS)):
				if NEW_PILEUP_LIST[read_i] not in _DNA:
					continue
				query_detail = {}
				read_alignment = reads[read_i].alignment
				try:
					barcode = read_alignment.opt("CB")
				except:
					continue
				# Fix barcode
				barcode = barcode.split("-")[0]
				# Remove low quality reads: Seconday alignments, duplicate reads, supplementary alignments
				if read_alignment.is_secondary == False and read_alignment.is_duplicate == False and read_alignment.is_supplementary == False:
				# Read info for the analysing position
					read = READS[read_i]
					base = NEW_PILEUP_LIST[read_i]
					bq = QUALITIES[read_i]
					AS = read_alignment.opt("AS")
					nM = read_alignment.opt("nM")
					RE = read_alignment.opt("RE")
					###Four VIP features
					query_detail["Ref"] = ref_base
					query_detail["CB"] = barcode
					query_detail["Base"] = base
					query_detail["Quality"] = bq
					#other_raw_features
					query_detail["AS"] = AS
					query_detail["nM"] = nM
					query_detail["RE"] = RE 
					#!ADD pos info
					query_position = reads[read_i].query_position
					if query_position is not None:
						distance_from_start = query_position + 1
						distance_from_end = read_alignment.query_length - query_position
						distance_min = min(distance_from_start,distance_from_end)
					else:
						distance_min = None
					query_detail["MinDis"] = distance_min
					# Usually, sites between exones (intronic sites) are marked as > or < . Therefore, we want to ignore them
					if base in BASE_COUNTS.keys(): ###keys:ATCGN/Other
						if barcode in Tumor_CB_list:
							T_BASE_COUNTS[base] = T_BASE_COUNTS[base] + 1
							T_BASE_QUALITIES[base] = T_BASE_QUALITIES[base] + bq
							T_CELL_COUNTS[base].add(barcode)
							T_CELL_COUNTS_LIST[base].append(barcode)
							if base in {"A","T","C","G"}:
								T_Pos_Querys[read] = query_detail
								T_CELLS_ATCG.add(barcode)
						elif barcode in Normal_CB_list:
							BASE_COUNTS[base] = BASE_COUNTS[base] + 1
							BASE_QUALITIES[base] = BASE_QUALITIES[base] + bq
							CELL_COUNTS[base].add(barcode)
							if base in {"A","T","C","G"}:
								Pos_Querys[read] = query_detail
								CELLS_ATCG.add(barcode)
			#
			if not T_Pos_Querys:
				continue
			W_BASE_COUNTS = {key: BASE_COUNTS[key] + T_BASE_COUNTS[key] for key in BASE_COUNTS}
			W_BASE_QUALITIES = {key: BASE_QUALITIES[key] + T_BASE_QUALITIES[key] for key in BASE_QUALITIES}
			# Merge CELL_COUNTS and T_CELL_COUNTS dictionaries by combining sets
			W_CELL_COUNTS = {key: CELL_COUNTS[key].union(T_CELL_COUNTS[key]) for key in CELL_COUNTS}
			###
			T_DCC4_1 = len(T_CELLS_ATCG)
			DCC4_1 = len(CELLS_ATCG)
			W_CELLS_ATCG = T_CELLS_ATCG.union(CELLS_ATCG)
			W_DCC4_1 = len(W_CELLS_ATCG)	
			###
			###
			T_CELL_COUNTS2 = {x:len(T_CELL_COUNTS[x]) for x in T_CELL_COUNTS.keys()}
			CELL_COUNTS2 = {x:len(CELL_COUNTS[x]) for x in CELL_COUNTS.keys()}
			W_CELL_COUNTS2 = {x:len(W_CELL_COUNTS[x]) for x in W_CELL_COUNTS.keys()}
			#ATCG
			T_DpSum4=T_BASE_COUNTS['A'] + T_BASE_COUNTS['T'] + T_BASE_COUNTS['C'] + T_BASE_COUNTS['G']
			DpSum4=BASE_COUNTS['A'] + BASE_COUNTS['T'] + BASE_COUNTS['C'] + BASE_COUNTS['G']
			W_DpSum4=W_BASE_COUNTS['A'] + W_BASE_COUNTS['T'] + W_BASE_COUNTS['C'] + W_BASE_COUNTS['G']
			if T_DpSum4 == 0:
				continue
			else:
				#T_AVG = (SeqTC/NTC)
				#AVG=(SeqNC/NNC)
				#W_AVG = ((SeqTC+SeqNC)/(NTC+NNC))

				#1.1.1
				T_VDP4 = {"A":T_BASE_COUNTS['A'],"T":T_BASE_COUNTS['T'],"C":T_BASE_COUNTS['C'],"G":T_BASE_COUNTS['G']}
				VDP4 = {"A":BASE_COUNTS['A'],"T":BASE_COUNTS['T'],"C":BASE_COUNTS['C'],"G":BASE_COUNTS['G']}
				W_VDP4 = {"A":W_BASE_COUNTS['A'],"T":W_BASE_COUNTS['T'],"C":W_BASE_COUNTS['C'],"G":W_BASE_COUNTS['G']}
				###1.1.2
				bases_total = ['A', 'T', 'C', 'G']
				T_DCC4 = update_unique_cells(T_CELL_COUNTS, bases_total)
				DCC4 = update_unique_cells(CELL_COUNTS, bases_total)
				W_DCC4 = update_unique_cells(W_CELL_COUNTS, bases_total)
				#
				T_CC4 = {"A":T_CELL_COUNTS2['A'],"T":T_CELL_COUNTS2['T'],"C":T_CELL_COUNTS2['C'],"G":T_CELL_COUNTS2['G']}
				CC4 = {"A":CELL_COUNTS2['A'],"T":CELL_COUNTS2['T'],"C":CELL_COUNTS2['C'],"G":CELL_COUNTS2['G']}
				W_CC4 = {"A":W_CELL_COUNTS2['A'],"T":W_CELL_COUNTS2['T'],"C":W_CELL_COUNTS2['C'],"G":W_CELL_COUNTS2['G']}
				###1.1.3
					#Tumor
				T_SumDQ4 = T_BASE_QUALITIES["A"] + T_BASE_QUALITIES["T"] + T_BASE_QUALITIES["C"] + T_BASE_QUALITIES["G"]
				T_DAQ4 = T_SumDQ4/T_DpSum4
				T_VAQ4 = {x: T_BASE_QUALITIES[x] / T_BASE_COUNTS[x] if T_BASE_COUNTS[x] != 0 else 0 for x in ("A", "T", "C", "G")}
				SumDQ4 = BASE_QUALITIES["A"] + BASE_QUALITIES["T"] + BASE_QUALITIES["C"] + BASE_QUALITIES["G"]
				DAQ4 = 0 if DpSum4 == 0 else SumDQ4/DpSum4
				VAQ4 = {x: BASE_QUALITIES[x] / BASE_COUNTS[x] if BASE_COUNTS[x] != 0 else 0 for x in ("A", "T", "C", "G")}
				W_SumDQ4 = W_BASE_QUALITIES["A"] + W_BASE_QUALITIES["T"] + W_BASE_QUALITIES["C"] + W_BASE_QUALITIES["G"]
				W_DAQ4 = W_SumDQ4/W_DpSum4
				W_VAQ4 = {x: W_BASE_QUALITIES[x] / W_BASE_COUNTS[x] if W_BASE_COUNTS[x] != 0 else 0 for x in ("A", "T", "C", "G")}
				###1.1.4
				T_VAF4={"A":(T_BASE_COUNTS['A']/T_DpSum4),"T":(T_BASE_COUNTS['T']/T_DpSum4),"C":(T_BASE_COUNTS['C']/T_DpSum4),"G":(T_BASE_COUNTS['G']/T_DpSum4)}
				if DpSum4 == 0:
					VAF4 = {"A": 0, "T": 0, "C": 0, "G": 0}	
				else:					
					VAF4={"A":(BASE_COUNTS['A']/DpSum4),"T":(BASE_COUNTS['T']/DpSum4),"C":(BASE_COUNTS['C']/DpSum4),"G":(BASE_COUNTS['G']/DpSum4)}
				W_VAF4={"A":(W_BASE_COUNTS['A']/W_DpSum4),"T":(W_BASE_COUNTS['T']/W_DpSum4),"C":(W_BASE_COUNTS['C']/W_DpSum4),"G":(W_BASE_COUNTS['G']/W_DpSum4)}


				###
				###
				Ref_Per = []
				Ref2Ref = ["DpNE"]
				if DpSum4 > MIN_COV:
					Sorted_VAF4 = dict(sorted(VAF4.items(), key=lambda item: item[1], reverse=True))
					for key,value in Sorted_VAF4.items():
						if value > 0.4:
							Ref_Per.append(key)  
					Ref2Ref = []
					if len(Ref_Per) == 2:
						Ref2Ref.append("Allele")
					else:
						Ref2Ref.append("Single")
					if ref_base in Ref_Per:
						Ref2Ref.append("Matched")
					else:
						Ref2Ref.append("Unmatched")
				if CHROM_POS not in POSITIONS_Ref:
					POSITIONS_Ref[CHROM_POS] = {}
				if Ref_Per != list(ref_base) and Ref_Per:
					POSITIONS_Ref[CHROM_POS][POS] = Ref_Per
				if (not Ref_Per or ref_base in Ref_Per) and all(q["Base"] == ref_base for q in T_Pos_Querys.values()):
					MutPOSITIONS_Detail.setdefault(CHROM_POS, {})[POS] = {}
					continue
				Cell_total = []
				del CELL_COUNTS["N"]
				del CELL_COUNTS["Other"]
				for x in CELL_COUNTS.keys():
					Cell_total.extend(CELL_COUNTS[x])
					Cell_total = list(set(Cell_total))
					DCC4_2 = len(Cell_total)
				Cell_detial = {key: {'A': 0, 'T': 0, 'C': 0, 'G': 0} for key in Cell_total}
				for key, value in CELL_COUNTS.items():
					for n in value:
						Cell_detial[n][key] += 1
				result_counts = analyze_cell_detail(Cell_detial)
    
				#Tumor
				T_Cell_total = []
				del T_CELL_COUNTS["N"]
				del T_CELL_COUNTS["Other"]
				for x in T_CELL_COUNTS.keys():
					T_Cell_total.extend(T_CELL_COUNTS[x])
					T_Cell_total = list(set(T_Cell_total))
					T_DCC4_2 = len(T_Cell_total)
				T_Cell_detial = {key: {'A': 0, 'T': 0, 'C': 0, 'G': 0} for key in T_Cell_total}
				for key, value in T_CELL_COUNTS.items():
					for n in value:
						T_Cell_detial[n][key] += 1
				T_result_counts = analyze_cell_detail(T_Cell_detial)
				#Whole
				W_Cell_total = []
				del W_CELL_COUNTS["N"]
				del W_CELL_COUNTS["Other"]
				for x in W_CELL_COUNTS.keys():
					W_Cell_total.extend(W_CELL_COUNTS[x])
					W_Cell_total = list(set(W_Cell_total))
					W_DCC4_2 = len(W_Cell_total)
				W_Cell_detial = {key: {'A': 0, 'T': 0, 'C': 0, 'G': 0} for key in W_Cell_total}
				for key, value in W_CELL_COUNTS.items():
					for n in value:
						W_Cell_detial[n][key] += 1
				W_result_counts = analyze_cell_detail(W_Cell_detial)

				del T_CELL_COUNTS_LIST["N"]
				del T_CELL_COUNTS_LIST["Other"]
				T_Cell_detial_WH = {key: {'A': 0, 'T': 0, 'C': 0, 'G': 0} for key in T_Cell_total}
				for key, value in T_CELL_COUNTS_LIST.items():
					for n in value:
						T_Cell_detial_WH[n][key] += 1

					###
				MutPos_Querys = {}
				for queryName_key, query_detail in T_Pos_Querys.items():
					base = query_detail["Base"]
					#if query_detail["Base"] not in Ref_Filter:
					reason = None
					if Ref_Per and base not in Ref_Per:
						reason = "PE"
					if base not in list(ref_base):
						reason = "RF"
					if reason:
						if reason == "RF":
								Ref_Filter = list(ref_base)
						elif reason == "PE":
							Ref_Filter = Ref_Per
							query_detail["Ref"] = Ref_Per
						query_detail["Reason"] = reason
						###
						Cell_Barcode = query_detail["CB"]
						query_detail["Cell_detail"] = T_Cell_detial_WH[Cell_Barcode]
						query_detail["Sequence"] = ref_seq
						##
						#query_detail["Cell_Checked"] = NTC
						#query_detail["Seq_Counts"] = SeqTC
						#query_detail["AVG"] = T_AVG
						#query_detail["Cell_Checked_N"] = NNC
						#query_detail["Seq_Counts_N"] = SeqNC
						#query_detail["AVG_N"] = AVG
						#query_detail["Cell_Checked_W"] = NNC+NTC
						#query_detail["Seq_Counts_W"] = SeqNC+SeqTC
						#query_detail["AVG_W"] = W_AVG
						#Other Var
						Total_Base = [base for base, count in T_VDP4.items() if count != 0]
						Other = Ref_Filter + [str(query_detail["Base"])]
						remaining_bases =[k for k in Total_Base if k not in Other]						
						query_detail["OV"] =  'Y' if remaining_bases else 'N'
						###
						query_detail["Allele"] = 'Y' if len(Ref_Per) == 2 else 'N'
						###
						query_detail["MATCH"] = 'Y' if ref_base in Ref_Per else 'N'
						#
						query_detail["EQREF"] = 'Y' if query_detail["Base"] == ref_base else 'N'

						###
						query_detail["VDP"] = T_VDP4[query_detail["Base"]]
						query_detail["ODP"] = T_DpSum4 - T_VDP4[query_detail["Base"]]
						query_detail["NDP"] = sum(T_VDP4[base] for base in Ref_Filter)
						query_detail["DP"] = T_DpSum4

						query_detail["VDP_N"] = VDP4[query_detail["Base"]]
						query_detail["ODP_N"] = DpSum4 - VDP4[query_detail["Base"]]
						query_detail["NDP_N"] = sum(VDP4[base] for base in Ref_Filter)
						query_detail["DP_N"] = DpSum4

						query_detail["VDP_W"] = W_VDP4[query_detail["Base"]]
						query_detail["ODP_W"] = W_DpSum4 - W_VDP4[query_detail["Base"]]
						query_detail["NDP_W"] = sum(W_VDP4[base] for base in Ref_Filter)
						query_detail["DP_W"] = W_DpSum4

						query_detail["VCC"] = T_CC4[query_detail["Base"]]
						query_detail["OCC"] = update_unique_cells(T_CELL_COUNTS, list(set(bases_total) - {query_detail["Base"]}))
						query_detail["NCC"] = update_unique_cells(T_CELL_COUNTS, Ref_Filter)
						query_detail["DCC"] = T_DCC4
						query_detail["DCC1"] = T_DCC4_1
						query_detail["DCC2"] = T_DCC4_2

						query_detail["VCC_N"] = CC4[query_detail["Base"]]
						query_detail["OCC_N"] = update_unique_cells(CELL_COUNTS, list(set(bases_total) - {query_detail["Base"]}))
						query_detail["NCC_N"] = update_unique_cells(CELL_COUNTS, Ref_Filter)
						query_detail["DCC_N"] = DCC4
						query_detail["DCC1_N"] = DCC4_1
						query_detail["DCC2_N"] = DCC4_2

						query_detail["VCC_W"] = W_CC4[query_detail["Base"]]
						query_detail["OCC_W"] = update_unique_cells(W_CELL_COUNTS, list(set(bases_total) - {query_detail["Base"]}))
						query_detail["NCC_W"] = update_unique_cells(W_CELL_COUNTS, Ref_Filter)
						query_detail["DCC_W"] = W_DCC4
						query_detail["DCC1_W"] = W_DCC4_1
						query_detail["DCC2_W"] = W_DCC4_2

								###
								#
						query_detail["VF"] = T_VAF4[query_detail["Base"]]
						query_detail["OF"] = sum(value for key, value in T_VAF4.items() if key != query_detail["Base"])
						query_detail["NF"] = sum(T_VAF4[base] for base in Ref_Filter)
						query_detail["VF_N"] = VAF4[query_detail["Base"]]
						query_detail["OF_N"] = sum(value for key, value in VAF4.items() if key != query_detail["Base"])
						query_detail["NF_N"] = sum(VAF4[base] for base in Ref_Filter)
						query_detail["VF_W"] = W_VAF4[query_detail["Base"]]
						query_detail["OF_W"] = sum(value for key, value in W_VAF4.items() if key != query_detail["Base"])
						query_detail["NF_W"] = sum(W_VAF4[base] for base in Ref_Filter)
								#
						#query_detail["VF2NF"] = 1 if query_detail["NF"] == 0 and query_detail["VF"] == 0 else (-1 if query_detail["NF"] == 0 else query_detail["VF"] / query_detail["NF"])
						#query_detail["VF2OF"] = 1 if query_detail["OF"] == 0 and query_detail["VF"] == 0 else (-1 if query_detail["OF"] == 0 else query_detail["VF"] / query_detail["OF"])
						#query_detail["VF2NF_N"] = 1 if query_detail["NF_N"] == 0 and query_detail["VF_N"] == 0 else (-1 if query_detail["NF_N"] == 0 else query_detail["VF_N"] / query_detail["NF_N"])
						#query_detail["VF2OF_N"] = 1 if query_detail["OF_N"] == 0 and query_detail["VF_N"] == 0 else (-1 if query_detail["OF_N"] == 0 else query_detail["VF_N"] / query_detail["OF_N"])
						#query_detail["VF2NF_W"] = 1 if query_detail["NF_W"] == 0 and query_detail["VF_W"] == 0 else (-1 if query_detail["NF_W"] == 0 else query_detail["VF_W"] / query_detail["NF_W"])
						#query_detail["VF2OF_W"] = 1 if query_detail["OF_W"] == 0 and query_detail["VF_W"] == 0 else (-1 if query_detail["OF_W"] == 0 else query_detail["VF_W"] / query_detail["OF_W"])
								#Norm
						#query_detail["VF_R"] = special_division(query_detail["VF"],query_detail["VF_N"])
						#query_detail["OF_R"] = special_division(query_detail["OF"],query_detail["OF_N"] )
						#query_detail["NF_R"] = special_division(query_detail["NF"],query_detail["NF_N"] )
						#query_detail["VF2NF_R"] = special_division(query_detail["VF2NF"],query_detail["VF2NF_N"])
						#query_detail["VF2OF_R"] = special_division(query_detail["VF2OF"],query_detail["VF2OF_N"] )

								###2.
								#
						query_detail["VCC_F"] = query_detail["VCC"] /T_DCC4
						query_detail["OCC_F"] = query_detail["OCC"]/T_DCC4
						query_detail["NCC_F"] = query_detail["NCC"]/T_DCC4
						query_detail["VCC_F_N"] = 0 if DCC4 == 0 else query_detail["VCC_N"]/DCC4
						query_detail["OCC_F_N"] = 0 if DCC4 == 0 else query_detail["OCC_N"]/DCC4
						query_detail["NCC_F_N"] = 0 if DCC4 == 0 else query_detail["NCC_N"]/DCC4
						query_detail["VCC_F_W"] = query_detail["VCC_W"] /W_DCC4
						query_detail["OCC_F_W"] = query_detail["OCC_W"]/W_DCC4
						query_detail["NCC_F_W"] = query_detail["NCC_W"]/W_DCC4
								#
						#query_detail["VCC2NCC"] = 1 if query_detail["NCC"] == 0 and query_detail["VCC"] == 0 else (-1 if query_detail["NCC"] == 0 else query_detail["VCC"] / query_detail["NCC"])
						#query_detail["VCC2OCC"] = 1 if query_detail["OCC"] == 0 and query_detail["VCC"] == 0 else (-1 if query_detail["OCC"] == 0 else query_detail["VCC"] / query_detail["OCC"])
						#query_detail["VCC2NCC_N"] = 1 if query_detail["NCC_N"] == 0 and query_detail["VCC_N"] == 0 else (-1 if query_detail["NCC_N"] == 0 else query_detail["VCC_N"] / query_detail["NCC_N"])
						#query_detail["VCC2OCC_N"] = 1 if query_detail["OCC_N"] == 0 and query_detail["VCC_N"] == 0 else (-1 if query_detail["OCC_N"] == 0 else query_detail["VCC_N"] / query_detail["OCC_N"])
						#query_detail["VCC2NCC_W"] = 1 if query_detail["NCC_W"] == 0 and query_detail["VCC_W"] == 0 else (-1 if query_detail["NCC_W"] == 0 else query_detail["VCC_W"] / query_detail["NCC_W"])
						#query_detail["VCC2OCC_W"] = 1 if query_detail["OCC_W"] == 0 and query_detail["VCC_W"] == 0 else (-1 if query_detail["OCC_W"] == 0 else query_detail["VCC_W"] / query_detail["OCC_W"])
								#Norm
						#query_detail["VCC_R"] = special_division(query_detail["VCC_F"] , query_detail["VCC_F_N"])
						#query_detail["OCC_R"] = special_division(query_detail["OCC_F"] , query_detail["OCC_F_N"])
						#query_detail["NCC_R"] = special_division(query_detail["NCC_F"] , query_detail["NCC_F_N"])
						#query_detail["VCC2NCC_R"] = special_division(query_detail["VCC2NCC"] , query_detail["VCC2NCC_N"] )
						#query_detail["VCC2OCC_R"] = special_division(query_detail["VCC2OCC"] , query_detail["VCC2OCC_N"] )


								###3.
						VCBD = query_detail["Cell_detail"]
						SumVCBD = sum(VCBD[base] for base in VCBD )
						query_detail["V_CB_VDP"] = VCBD[query_detail["Base"]]
						query_detail["V_CB_ODP"] = SumVCBD - query_detail["V_CB_VDP"]
						query_detail["V_CB_NDP"] = sum(VCBD[base] for base in Ref_Filter)
						query_detail["V_CB_DP"] = SumVCBD
								#
						query_detail["V_CB_VDP_F"] = VCBD[query_detail["Base"]]/ SumVCBD
						query_detail["V_CB_ODP_F"] = (SumVCBD - query_detail["V_CB_VDP"])/ SumVCBD
						query_detail["V_CB_NDP_F"] = sum(VCBD[base] for base in Ref_Filter)/ SumVCBD
								#
						#query_detail["VCBV2N"] = 1 if query_detail["V_CB_NDP"] == 0 and query_detail["V_CB_VDP"] == 0 else (-1 if query_detail["V_CB_NDP"] == 0 else query_detail["V_CB_VDP"] / query_detail["V_CB_NDP"])
						#query_detail["VCBV2O"] = 1 if query_detail["V_CB_ODP"] == 0 and query_detail["V_CB_VDP"] == 0 else (-1 if query_detail["V_CB_ODP"] == 0 else query_detail["V_CB_VDP"] / query_detail["V_CB_ODP"])
								#
						query_detail["Other_VCB_AVG"] = 0 if (query_detail["VCC"]-1) == 0 else (query_detail["VDP"] - query_detail["V_CB_VDP"]) / (query_detail["VCC"]-1)
						query_detail["Other_VCB_AVG_Rate_1"] = query_detail["Other_VCB_AVG"] / (query_detail["VDP"]/query_detail["VCC"])
						query_detail["Other_VCB_AVG_Rate_2"] = query_detail["Other_VCB_AVG"] / (query_detail["V_CB_VDP"]/1)


								###	
						# 
						T_base_value = T_result_counts.get(query_detail["Base"], 0)
						T_ref_base_value = sum(count for key, count in T_result_counts.items() if set(key).issubset(Ref_Filter) and len(key) > 0)
						T_base_and_ref_base_keys = [key for key in T_result_counts if query_detail["Base"] in key and any(base in key for base in Ref_Filter)]
						T_base_and_ref_base_value = sum(T_result_counts.get(key, 0) for key in T_base_and_ref_base_keys)
						# 
						query_detail.update({
							"BV": T_base_value/T_DCC4,
							"RBV": T_ref_base_value/T_DCC4,
							"BRBV": T_base_and_ref_base_value/T_DCC4})

						#
						#query_detail["BRBV2BV"] = 1 if query_detail["BV"] == 0 and query_detail["BRBV"] == 0 else (-1 if query_detail["BV"] == 0 else query_detail["BRBV"]/query_detail["BV"])
						#query_detail["BRBV2RBV"]= 1 if query_detail["RBV"] == 0 and query_detail["BRBV"] == 0 else (-1 if query_detail["RBV"] == 0 else query_detail["BRBV"]/query_detail["RBV"])
						#query_detail["BV2RBV"] = 1 if query_detail["RBV"] == 0 and query_detail["BV"] == 0 else (-1 if query_detail["RBV"] == 0 else query_detail["BV"]/query_detail["RBV"])
						'''
						#
						'''
						base_value = result_counts.get(query_detail["Base"], 0)
						ref_base_value = sum(count for key, count in result_counts.items() if set(key).issubset(Ref_Filter) and len(key) > 0)
						base_and_ref_base_keys = [key for key in result_counts if query_detail["Base"] in key and any(base in key for base in Ref_Filter)]
						base_and_ref_base_value = sum(result_counts.get(key, 0) for key in base_and_ref_base_keys)
						# 
						query_detail.update({
							"BV_N": 0 if DCC4 == 0 else base_value/DCC4,
							"RBV_N": 0 if DCC4 == 0 else ref_base_value/DCC4,
							"BRBV_N": 0 if DCC4 == 0 else base_and_ref_base_value/DCC4})
						#
						#query_detail["BRBV2BV_N"] = 1 if query_detail["BV_N"] == 0 and query_detail["BRBV_N"] == 0 else (-1 if query_detail["BV_N"] == 0 else query_detail["BRBV_N"]/query_detail["BV_N"])
						#query_detail["BRBV2RBV_N"]= 1 if query_detail["RBV_N"] == 0 and query_detail["BRBV_N"] == 0 else (-1 if query_detail["RBV_N"] == 0 else query_detail["BRBV_N"]/query_detail["RBV_N"])
						#query_detail["BV2RBV_N"] = 1 if query_detail["RBV_N"] == 0 and query_detail["BV_N"] == 0 else (-1 if query_detail["RBV_N"] == 0 else query_detail["BV_N"]/query_detail["RBV_N"])
      					###
						#query_detail["BV_R"] = special_division(query_detail["BV"],query_detail["BV_N"])
						#query_detail["RBV_R"] = special_division(query_detail["RBV"],query_detail["RBV_N"])
						#query_detail["BRBV_R"] = special_division(query_detail["BRBV"],query_detail["BRBV_N"])
						#query_detail["BRBV2BV_R"] = special_division(query_detail["BRBV2BV"],query_detail["BRBV2BV_N"])
						#query_detail["BRBV2RBV_R"] = special_division(query_detail["BRBV2RBV"],query_detail["BRBV2RBV_N"])
						#query_detail["BV2RBV_R"] = special_division(query_detail["BV2RBV"],query_detail["BV2RBV_N"])
						###
						###
						W_base_value = W_result_counts.get(query_detail["Base"], 0)
						W_ref_base_value = sum(count for key, count in W_result_counts.items() if set(key).issubset(Ref_Filter) and len(key) > 0)
						W_base_and_ref_base_keys = [key for key in W_result_counts if query_detail["Base"] in key and any(base in key for base in Ref_Filter)]
						W_base_and_ref_base_value = sum(W_result_counts.get(key, 0) for key in W_base_and_ref_base_keys)
						# 
						query_detail.update({
							"BV_W": W_base_value/W_DCC4,
							"RBV_W": W_ref_base_value/W_DCC4,
							"BRBV_W": W_base_and_ref_base_value/W_DCC4})
						#
						#query_detail["BRBV2BV_W"] = 1 if query_detail["BV_W"] == 0 and query_detail["BRBV_W"] == 0 else (-1 if query_detail["BV_W"] == 0 else query_detail["BRBV_W"]/query_detail["BV_W"])
						#query_detail["BRBV2RBV_W"]= 1 if query_detail["RBV_W"] == 0 and query_detail["BRBV_W"] == 0 else (-1 if query_detail["RBV_W"] == 0 else query_detail["BRBV_W"]/query_detail["RBV_W"])
						#query_detail["BV2RBV_W"] = 1 if query_detail["RBV_W"] == 0 and query_detail["BV_W"] == 0 else (-1 if query_detail["RBV_W"] == 0 else query_detail["BV_W"]/query_detail["RBV_W"])


						###
						###
						query_detail["DDPAVG"] = query_detail["DP"]/query_detail["DCC"]
						query_detail["VDPAVG"] = query_detail["VDP"]/query_detail["VCC"]
						query_detail["ODPAVG"] = 0 if query_detail["OCC"] == 0 else query_detail["ODP"]/query_detail["OCC"]
						query_detail["NDPAVG"] = 0 if query_detail["NCC"] == 0 else query_detail["NDP"]/query_detail["NCC"]	
						query_detail["DDPAVG_N"] =0 if query_detail["DCC_N"] == 0 else query_detail["DP_N"]/query_detail["DCC_N"]
						query_detail["VDPAVG_N"] = 0 if query_detail["VCC_N"] == 0 else query_detail["VDP_N"]/query_detail["VCC_N"]
						query_detail["ODPAVG_N"] = 0 if query_detail["OCC_N"] == 0 else query_detail["ODP_N"]/query_detail["OCC_N"]
						query_detail["NDPAVG_N"] = 0 if query_detail["NCC_N"] == 0 else query_detail["NDP_N"]/query_detail["NCC_N"]
						query_detail["DDPAVG_W"] = query_detail["DP_W"]/query_detail["DCC_W"]
						query_detail["VDPAVG_W"] = query_detail["VDP_W"]/query_detail["VCC_W"]
						query_detail["ODPAVG_W"] = 0 if query_detail["OCC_W"] == 0 else query_detail["ODP_W"]/query_detail["OCC_W"]
						query_detail["NDPAVG_W"] = 0 if query_detail["NCC_W"] == 0 else query_detail["NDP_W"]/query_detail["NCC_W"]
						###
						query_detail["VMut2D"] = query_detail["VDPAVG"]/query_detail["DDPAVG"]
						query_detail["VMut2D_N"] = 0 if query_detail["DDPAVG_N"] == 0 else query_detail["VDPAVG_N"]/query_detail["DDPAVG_N"]
						query_detail["VMut2D_W"] = query_detail["VDPAVG_W"]/query_detail["DDPAVG_W"]
						query_detail["OMut2D"] = query_detail["ODPAVG"]/query_detail["DDPAVG"]
						query_detail["OMut2D_N"] = 0 if query_detail["DDPAVG_N"] == 0 else query_detail["ODPAVG_N"]/query_detail["DDPAVG_N"]
						query_detail["OMut2D_W"] = query_detail["ODPAVG_W"]/query_detail["DDPAVG_W"]
						query_detail["NMut2D"] = query_detail["NDPAVG"]/query_detail["DDPAVG"]
						query_detail["NMut2D_N"] = 0 if query_detail["DDPAVG_N"] == 0 else query_detail["NDPAVG_N"]/query_detail["DDPAVG_N"]
						query_detail["NMut2D_W"] = query_detail["NDPAVG_W"]/query_detail["DDPAVG_W"]
						###
						#query_detail["VMut2N"] = 1 if query_detail["NDPAVG"] == 0 and query_detail["VDPAVG"] == 0 else (-1 if query_detail["NDPAVG"] == 0 else query_detail["VDPAVG"] / query_detail["NDPAVG"])
						#query_detail["VMut2O"] = 1 if query_detail["ODPAVG"] == 0 and query_detail["VDPAVG"] == 0 else (-1 if query_detail["ODPAVG"] == 0 else query_detail["VDPAVG"] / query_detail["ODPAVG"])
						#query_detail["VMut2N_N"] = 1 if query_detail["NDPAVG_N"] == 0 and query_detail["VDPAVG_N"] == 0 else (-1 if query_detail["NDPAVG_N"] == 0 else query_detail["VDPAVG_N"] / query_detail["NDPAVG_N"])
						#query_detail["VMut2O_N"] = 1 if query_detail["ODPAVG_N"] == 0 and query_detail["VDPAVG_N"] == 0 else (-1 if query_detail["ODPAVG_N"] == 0 else query_detail["VDPAVG_N"] / query_detail["ODPAVG_N"])
						#query_detail["VMut2N_W"] = 1 if query_detail["NDPAVG_W"] == 0 and query_detail["VDPAVG_W"] == 0 else (-1 if query_detail["NDPAVG_W"] == 0 else query_detail["VDPAVG_W"] / query_detail["NDPAVG_W"])
						#query_detail["VMut2O_W"] = 1 if query_detail["ODPAVG_W"] == 0 and query_detail["VDPAVG_W"] == 0 else (-1 if query_detail["ODPAVG_W"] == 0 else query_detail["VDPAVG_W"] / query_detail["ODPAVG_W"])
						###
						#query_detail["OMut2D_R"] = special_division(query_detail["OMut2D"] , query_detail["OMut2D_N"])
						#query_detail["NMut2D_R"] = special_division(query_detail["NMut2D"] , query_detail["NMut2D_N"])
						#query_detail["VMut2D_R"] = special_division(query_detail["VMut2D"] , query_detail["VMut2D_N"])
						#query_detail["VMut2N_R"] = special_division(query_detail["VMut2N"] , query_detail["VMut2N_N"])
						#query_detail["VMut2O_R"] = special_division(query_detail["VMut2O"] , query_detail["VMut2O_N"])


						###6
						#
						query_detail["VAQ"] = T_VAQ4[query_detail["Base"]]
						query_detail["OAQ"] = 0 if query_detail["ODP"] == 0 else (T_SumDQ4 - T_BASE_QUALITIES[query_detail["Base"]]) / query_detail["ODP"]
						query_detail["NAQ"] = 0 if query_detail["NDP"] == 0 else sum(T_BASE_QUALITIES[base] for base in Ref_Filter) / query_detail["NDP"]
						query_detail["DAQ"] = T_DAQ4
						#query_detail["VAQ2NAQ"] = 1 if query_detail["NAQ"] == 0 and query_detail["VAQ"] == 0 else (-1 if query_detail["NAQ"] == 0 else query_detail["VAQ"] / query_detail["NAQ"])
						#query_detail["VAQ2OAQ"] = 1 if query_detail["OAQ"] == 0 and query_detail["VAQ"] == 0 else (-1 if query_detail["OAQ"] == 0 else query_detail["VAQ"] / query_detail["OAQ"])
						#query_detail["VAQ2DAQ"] = 1 if query_detail["OAQ"] == 0 and query_detail["VAQ"] == 0 else (-1 if query_detail["OAQ"] == 0 else query_detail["VAQ"] / query_detail["OAQ"])

						query_detail["VAQ_N"] = VAQ4[query_detail["Base"]]
						query_detail["OAQ_N"] = 0 if query_detail["ODP_N"] == 0 else (SumDQ4 - BASE_QUALITIES[query_detail["Base"]]) / query_detail["ODP_N"]
						query_detail["NAQ_N"] = 0 if query_detail["NDP_N"] == 0 else sum(BASE_QUALITIES[base] for base in Ref_Filter) / query_detail["NDP_N"]
						query_detail["DAQ_N"] = 0 if query_detail["DP_N"] == 0 else sum(BASE_QUALITIES[base] for base in ["A","T","C","G"]) / query_detail["DP_N"]
						#query_detail["VAQ2NAQ_N"] = 1 if query_detail["NAQ_N"] == 0 and query_detail["VAQ_N"] == 0 else (-1 if query_detail["NAQ_N"] == 0 else query_detail["VAQ_N"] / query_detail["NAQ_N"])
						#query_detail["VAQ2OAQ_N"] = 1 if query_detail["OAQ_N"] == 0 and query_detail["VAQ_N"] == 0 else (-1 if query_detail["OAQ_N"] == 0 else query_detail["VAQ_N"] / query_detail["OAQ_N"])
						#query_detail["VAQ2DAQ_N"] = 1 if query_detail["DAQ_N"] == 0 and query_detail["VAQ_N"] == 0 else (-1 if query_detail["DAQ_N"] == 0 else query_detail["VAQ_N"] / query_detail["DAQ_N"])

						#query_detail["VAQ_R"] = special_division(query_detail["VAQ"] , query_detail["VAQ_N"])
						#query_detail["OAQ_R"] = special_division(query_detail["OAQ"] , query_detail["OAQ_N"])
						#query_detail["NAQ_R"] = special_division(query_detail["NAQ"] , query_detail["NAQ_N"])
						#query_detail["DAQ_R"] = special_division(query_detail["DAQ"] , query_detail["DAQ_N"])
						#query_detail["VAQ2NAQ_R"] = special_division(query_detail["VAQ2NAQ"] , query_detail["VAQ2NAQ_N"])
						#query_detail["VAQ2OAQ_R"] = special_division(query_detail["VAQ2OAQ"] , query_detail["VAQ2OAQ_N"])
						#query_detail["VAQ2DAQ_R"] = special_division(query_detail["VAQ2DAQ"] , query_detail["VAQ2DAQ_N"])

						query_detail["VAQ_W"] = W_VAQ4[query_detail["Base"]]
						query_detail["OAQ_W"] = 0 if query_detail["ODP_W"] == 0 else (W_SumDQ4 - W_BASE_QUALITIES[query_detail["Base"]]) / query_detail["ODP_W"]
						query_detail["NAQ_W"] = 0 if query_detail["NDP_W"] == 0 else sum(W_BASE_QUALITIES[base] for base in Ref_Filter) / query_detail["NDP_W"]
						query_detail["DAQ_W"] = 0 if query_detail["DP_W"] == 0 else sum(W_BASE_QUALITIES[base] for base in ["A","T","C","G"]) / query_detail["DP_W"]
						#query_detail["VAQ2NAQ_W"] = 1 if query_detail["NAQ_W"] == 0 and query_detail["VAQ_W"] == 0 else (-1 if query_detail["NAQ_W"] == 0 else query_detail["VAQ_W"] / query_detail["NAQ_W"])
						#query_detail["VAQ2OAQ_W"] = 1 if query_detail["OAQ_W"] == 0 and query_detail["VAQ_W"] == 0 else (-1 if query_detail["OAQ_W"] == 0 else query_detail["VAQ_W"] / query_detail["OAQ_W"])
						#query_detail["VAQ2DAQ_W"] = 1 if query_detail["DAQ_W"] == 0 and query_detail["VAQ_W"] == 0 else (-1 if query_detail["DAQ_W"] == 0 else query_detail["VAQ_W"] / query_detail["DAQ_W"])
						MutPos_Querys[queryName_key] = query_detail

				if CHROM_POS not in MutPOSITIONS_Detail:
					MutPOSITIONS_Detail[CHROM_POS] = {}
				MutPOSITIONS_Detail[CHROM_POS][POS] = MutPos_Querys

	inFasta.close()
	bam.close()
	ref_sub = tmp_dir +'/'+ str(ID) +'_'+ str(CHROM_POS) +"_ref.json"
	Tumor_sub = tmp_dir +'/'+ str(ID) +'_'+ str(CHROM_POS) +"_tumor.json"
	if POSITIONS_Ref != {}:
		with open(ref_sub, 'w') as json_file1:
			json.dump(POSITIONS_Ref, json_file1)
	if MutPOSITIONS_Detail != {}:
		with open(Tumor_sub, 'w') as json_file2:
			json.dump(MutPOSITIONS_Detail, json_file2)

def sort_chromosomes(file_name):
    
    match = re.search(r'.*?chr(\w+)_([\d]+)_', file_name)
    if match:
        chr_name = match.group(1)
        position = int(match.group(2))
        
        if chr_name.isdigit():
            chr_index = int(chr_name)
        elif chr_name == 'X':
            chr_index = 23
        elif chr_name == 'Y':
            chr_index = 24
        else:
            
            chr_index = 99
        return (chr_index, position)
    return (99, 0)  

def collect_json(out_file, tmp_dir, Type):
    type_dict = {"Tumor": "tumor.json", "REF": "ref.json"}
    all_files = glob.glob(tmp_dir + '/*' + type_dict.get(Type, ''))
    
    
    all_files.sort(key=sort_chromosomes)
    
    if len(all_files) > 0:
        with open(out_file, 'w') as out:
            for file_path in all_files:
                with open(file_path, 'r') as file:
                    # S2 writes one complete JSON object per shard in the final encoding.
                    # Copy in bounded chunks instead of parsing and formatting it again.
                    for block in iter(lambda: file.read(1 << 20), ""):
                        out.write(block)
                    out.write('\n')
    else:
        print('No json files found')

def initialize_parser():#
	parser = argparse.ArgumentParser(description='Script to obtain a list of base and cell counts in scRNA bam file')
	parser.add_argument('--bam', type=str, default=1, help='Merge_BAM file to be analysed', required = True)
	#parser.add_argument('--NNC', type=int, default=1, help='Number of Normal Cell', required = True)
	#parser.add_argument('--SNNC', type=int, default=1, help='Seq number of Normal Cell', required = True)
	#parser.add_argument('--NTC', type=int, default=1, help='Number of tumor Cell', required = True)
	#parser.add_argument('--SNTC', type=int, default=1, help='Seq number of tumor Cell', required = True)
	parser.add_argument('--ref', type=str, default=1, help='Path to reference genome version. *fai must be available in the same directory as the reference genome file', required = True)
	###
	#parser.add_argument('--Ref_Sup', type=str, default="", help='Supplement for the WES reference genome.', required = True)
	parser.add_argument('--Cell_Cate', type=str, default="", help='Cell classification.', required = True)
	###
	parser.add_argument('--chrom', type=str, help='Chromosome to be analysed. --chrom all to analyse all chromosomes', required = True)
	parser.add_argument('--out_folder', default = '.', help='Out folder', required = False)
	parser.add_argument('--id', help='Prefix used to name output file. If provided, please conform with the following format: *.[cell_type] . Example: sample1.t_cell. If not provided, the basename of the BAM file will be used.', required = False)
	parser.add_argument('--nprocs',default = 1, help='Number of processes [Default: 1]',required=False,type = int)
	parser.add_argument('--bin', type=int, default=50000, help='Bin size for running the analysis [Default: 50000]', required = False)
	parser.add_argument('--bed', type=str, default='', help='Regions to focus the analysis on. Three-column bed file listing the chromosome, start and end for those regions to be analysed.', required = False)
	parser.add_argument('--bed_out', type=str, default='', help='Regions to ignore in the analysis. Three-column bed file listing the chromosome, start and end for those regions to be ignored.', required = False)
	parser.add_argument('--min_dp', type=int, default = 5, help='Minimum depth of coverage required to consider a genomic site for mutation calling. Default: 5', required = False)
	parser.add_argument('--min_bq', type=int, default = 20, help='Minimum base quality to compute allele counts. Default: 20', required = False)
	parser.add_argument('--min_mq', type=int, default = 255, help='Minimum mapping quality required to consider a read for analysis. Default: 255', required = False)
	parser.add_argument('--tmp_dir', type=str, default = '.', help='Path to a directory to be used to store temporary files during processing', required = False)
	return (parser)

def main():#

	# 0. Arguments
	parser = initialize_parser()
	args = parser.parse_args()

	BAM = args.bam
	#NNC = args.NNC
	#TNC = args.NTC
	#SeqNC = args.SNNC
	#SeqTC = args.SNTC
	FASTA = args.ref
	CORE = args.nprocs
	OUTF = args.out_folder
	ID = args.id
	CONTIG = args.chrom
	# 
	Cell_Cate = args.Cell_Cate
	#Ref_Sup = args.Ref_Sup
	# Bed
	BIN = args.bin
	bed = args.bed
	bed_out = args.bed_out
	# 
	MIN_COV = args.min_dp
	MIN_BQ = args.min_bq
	MIN_MQ = args.min_mq
	tmp_dir = args.tmp_dir


	# 0. If out file is empty, take the name of the bam file
	if ID is None:
		ID = os.path.basename(BAM)
		match = re.match(r'^(\w+)', ID)  
		if match:
			ID = match.group(1)
	# Set outfile name
	ref_file = OUTF +'/'+ str(ID) + "_ref.json"#lib
	Normal_file = OUTF +'/'+ str(ID) + "_Normal_Mut0.json"#Normal_Mut_0
	Tumor_file = OUTF +'/'+ str(ID) + "_Tumor_Mut01.json"#Tumor_Mut_01
	print("Outfile: " , ref_file , Normal_file , Tumor_file,"\n")

	# 1. Check if temp dir is created
	if (tmp_dir != '.'):
		try:
			# Create target Directory
			os.mkdir(tmp_dir)
			print("Directory " , tmp_dir ,  " created\n") 
		except FileExistsError:
			print("Directory " , tmp_dir ,  " already exists\n")
	else:
		print("Not temp directory specified, using working directory as temp")

	# 2. Create bed file and windows
	BED = MakeWindows(CONTIG, FASTA, bed, bed_out, BIN)
	Tumor_CB_list , Normal_CB_list , Un_CB_list = meta_to_lists(Cell_Cate)
    # 3. Code to run in parallel all bins
	if (CORE > 1):

		# One barcode table per process, only small coordinates per job.
		common = (BAM, FASTA, MIN_COV, tmp_dir, MIN_BQ, MIN_MQ, ID, Tumor_CB_list, Normal_CB_list)
		with mp.Pool(CORE, initializer=_init_pool, initargs=(common,)) as pool:
			for _ in pool.imap_unordered(_run_window, ((row[0], row[1], row[2]) for row in BED)):
				pass  # Consume results so a failed window cannot silently disappear.
		collect_json(ref_file, tmp_dir, Type="REF")
		collect_json(Tumor_file, tmp_dir, Type="Tumor")
	else:
		for row in BED:
			run_interval(row, BAM, FASTA, MIN_COV,tmp_dir, MIN_BQ, MIN_MQ, ID, Tumor_CB_list , Normal_CB_list)#, TNC, SeqTC ,NNC, SeqNC
		collect_json(ref_file, tmp_dir, Type="REF")
		collect_json(Tumor_file, tmp_dir, Type="Tumor")

if __name__ == '__main__':
	start = timeit.default_timer()
	main()
	stop = timeit.default_timer()
	print ("Computation time: " + str(round(stop - start)) + ' seconds')
