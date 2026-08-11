#!/usr/bin/env python
import os
import argparse
import json
import pysam
import pandas as pd
from collections import Counter

###
###
###
def makeArgParser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--mut_json', type=str, required=True, help='input json file')
    parser.add_argument('-v', '--vcf', type=str, required=True, help='input vcf file')
    parser.add_argument('-o', '--output_file', type=str, required=True, help='output json file ')
    parser.add_argument('-e', '--edit', type=str, required=True, help='RNA editing site file')
    parser.add_argument('-p', '--pon', type=str, required=True, help='Panel of Normals')
    parser.add_argument('-c', '--csv', type=str, required=True, help='csv of step3.5')
    return parser

def RNA_build_dict(Rna_editing):
    DICT_editing = {}
    try:
        with open(Rna_editing, 'r') as f:
            for line in f:
                if not line.startswith('#'):
                    elements = line.strip().split('\t')
                    CHROM = elements[0]
                    POS = str(elements[1])
                    if CHROM not in DICT_editing:
                        DICT_editing[CHROM] = set()
                    DICT_editing[CHROM].add(POS)
    except Exception as e:
        print(f"Error reading RNA editing file: {e}")
    return DICT_editing

def PON_build_dict(PON_editing):
    DICT_editing = {}
    try:
        with open(PON_editing, 'r') as f:
            for line in f:
                if not line.startswith('#'):
                    elements = line.strip().split('\t')
                    CHROM = elements[0]
                    POS = str(elements[1])
                    REF = elements[3]
                    ALT = elements[4]
                    ALT_list = ALT.split(',')
                    REF_PON = [REF] + ALT_list
                    if CHROM not in DICT_editing:
                        DICT_editing[CHROM] = {}
                    DICT_editing[CHROM][POS] = REF_PON
    except Exception as e:
        print(f"Error reading PON file: {e}")
    return DICT_editing


def csv_to_dict(csv_input_file):
    csv_dict = {}
    data = pd.read_csv(csv_input_file)
    #print(data)
    filtered_data = data[(data['Freq_normal'] > 3) | (data['Freq_tumor'] / data['Freq_normal'] < 3)]
    for index, row in filtered_data.iterrows():
        chrom, pos = row['Chromosome'].split('_')[0:2]
        if chrom not in csv_dict:
            csv_dict[chrom] = {}
        if pos not in csv_dict[chrom]:
            csv_dict[chrom][pos] = []  
        csv_dict[chrom][pos].append(row['Chromosome'].split('_')[2])  
    return csv_dict

def vcf_to_dict(vcf_input_file, csv_dict):
    vcf_dict = {}
    reader = pysam.VariantFile(vcf_input_file, "r")  
    for record in reader:
        chrom = record.chrom
        pos = str(record.pos)
        ref = record.ref  
        alt_alleles = [alt for alt in record.alts]  
        # 
        if chrom in csv_dict and pos in csv_dict[chrom]:
            # 
            new_alt_alleles = [alt for alt in alt_alleles if alt not in csv_dict[chrom][pos]]
            if new_alt_alleles:
                # 
                if chrom not in vcf_dict:
                    vcf_dict[chrom] = {}
                vcf_dict[chrom][pos] = {
                    "ref": ref,
                    "alt": new_alt_alleles
                }
        else:
            
            if chrom not in vcf_dict:
                vcf_dict[chrom] = {}
            vcf_dict[chrom][pos] = {
                "ref": ref,
                "alt": alt_alleles
            }
    return vcf_dict


def filter(vcf,csv, mut_json, output_file, pon_site, rna_site):
    csv_dict=csv_to_dict(csv)
    #print (csv_dict)
    vcf1_dict = vcf_to_dict(vcf,csv_dict)
    
    gatk_ref = []
    gatk_filter = []
    gatk_acc = []
    with open(output_file, 'a') as f:
        for line in mut_json:
            tumor = json.loads(line)
            for key_Region, SEQ_values in tumor.items():
                CHROM = "_".join(key_Region.split("_")[:-2])
                for position, sequences in SEQ_values.items():
                    if (CHROM in rna_site) and (str(int(position) + 1) in rna_site[CHROM]):
                        ####print("RNA:" + str(CHROM) + str(position))
                        continue
                    else:
                        if sequences:
                            position = str(int(position) + 1)
                            for seq_Names, seq_details in sequences.items():
                                new_tumor_dict = {}
                                if (CHROM in pon_site) and (position in pon_site[CHROM]) and (seq_details["Base"] in pon_site[CHROM][position]):
                                    continue
                                else:
                                    base = seq_details["Base"]
                                    seq_details["Chrom"] = CHROM
                                    seq_details["POS"] = position
                                    new_tumor_dict[seq_Names] = seq_details
                                    if CHROM not in vcf1_dict or position not in vcf1_dict[CHROM]:
                                        new_tumor_dict[seq_Names]["gatk_ref"] = 0
                                    elif vcf1_dict[CHROM][position]["ref"] in seq_details["Ref"]:
                                        new_tumor_dict[seq_Names]["gatk_ref"] = 1
                                    else:
                                        new_tumor_dict[seq_Names]["gatk_ref"] = 2

                                    if  CHROM not in vcf1_dict or position not in vcf1_dict[CHROM]:
                                        new_tumor_dict[seq_Names]["gatk_filter"] = 0
                                    elif base in vcf1_dict[CHROM][position]["alt"]:
                                        new_tumor_dict[seq_Names]["gatk_filter"] = 1
                                    else:
                                        new_tumor_dict[seq_Names]["gatk_filter"] = 0
                                    
                                    json.dump(new_tumor_dict, f)
                                    f.write('\n')

                                    gatk_ref.append(new_tumor_dict[seq_Names]["gatk_ref"])
                                    gatk_filter.append(new_tumor_dict[seq_Names]["gatk_filter"])

    print("REF:")
    print(Counter(gatk_ref))
    print("MUT:")
    print(Counter(gatk_filter))

if __name__ == '__main__':
    args = makeArgParser().parse_args()
    mut_json = open(args.mut_json, "r")
    vcf = args.vcf
    edit = args.edit
    pon = args.pon
    output_file = args.output_file
    csv = args.csv
    pon_site = PON_build_dict(pon)
    rna_site = RNA_build_dict(edit)
    filter(vcf,csv,mut_json, output_file, pon_site, rna_site)
