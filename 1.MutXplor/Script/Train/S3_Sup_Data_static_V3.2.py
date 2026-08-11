import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
from scipy import stats
#from scipy.stats import kstest, binom, poisson, gamma,chi2_contingency
import argparse

def make_arg_parser():
    parser = argparse.ArgumentParser(description="Process some integers.")
    parser.add_argument('-o', '--out', type=str, required=True, help='Output CSV file')
    parser.add_argument('-i', '--inn', type=str, required=True, help='Input JSON file')
    parser.add_argument('-s', '--sample', type=str, required=True, help='Sample name for the plots')
    parser.add_argument('-r', '--random-seed', type=int, default=6, help='Random seed for reproducibility')
    parser.add_argument('--vcc-min', type=int, default=3,
                        help='Minimum VCC to keep a record (default: 3)')
    parser.add_argument('--vdp-min', type=int, default=3,
                        help='Minimum VDP to keep a record (default: 3)')
    parser.add_argument('--triple', type=str, required=True,
                        help='Path to Triple.csv containing Sequence and Dicar columns')
    return parser.parse_args()

##### 
def read_json_file(input_file):
    """Reads a JSON file and returns a dictionary with the data."""
    with open(input_file, "r") as file:
        tumor_data = []
        for line in file:
            try:
                json_data = json.loads(line)
                new_json=list(json_data.values())[0]
                new_json['queryname'] = list(json_data.keys())[0]
                tumor_data.append(new_json)
            except json.JSONDecodeError as e:
                print(f"Error reading JSON: {e}")
    return tumor_data

###
def filter_by_threshold(tumor_data, vcc_min, vdp_min):
    keep = []
    for rec in tumor_data:
        # 
        vcc = rec.get('VCC', 0)
        vdp = rec.get('VDP', 0)
        if vcc >= vcc_min and vdp >= vdp_min:
            keep.append(rec)
    return keep

###
def special_division(A, B):
    if A == 0:
        if  B == 0:
            return -5
        elif B == -1:
            return -10
        elif B == -5:
            return 0
        else:
            return 0
    
    if A == -1:
        if  B == 0:
            return -2
        elif B == -1:
            return -5
        elif B == -5:
            return -1
        else:
            return -1
        
    if A == -5:
        if  B == 0:
            return -1
        elif B == -1:
            return 0
        elif B == -5:
            return -5
        else:
            return -5
        
    if A not in (0, -1, -5):
        if  B == 0:
            return -1
        elif B == -1:
            return 0
        elif B == -5:
            return -5
        else:
            return A / B

###
def calculate_ratio(df, numerator_col, denominator_col, new_col):
    df[new_col] = df.apply(lambda row: -5 if row[denominator_col] == 0 and row[numerator_col] == 0 else
                                    (-1 if row[denominator_col] == 0 else row[numerator_col] / row[denominator_col]),
                           axis=1)

###
THRS_5_10_20_50 = [5, 10, 20, 50]
LAB_1_TO_5      = [1, 2, 3, 4, 5]
def categorize_values(df, columns, thresholds=THRS_5_10_20_50,
                      labels=LAB_1_TO_5, fillna_zero=True):
    if fillna_zero:
        df[columns] = df[columns].fillna(0)
    for col in columns:
        df[f"{col}_class"] = pd.cut(
            df[col],
            bins=[-np.inf] + thresholds + [np.inf],
            labels=labels,
            right=False)  


#####
def write_csv_and_analyze_data(tumor_data, output_file, triple_file):
    """Writes data to CSV after removing certain keys and analyzes data."""
    df = pd.DataFrame(tumor_data)
    # Process Ref and BASE columns to compute mutation directions
    def calculate_change(row):
        ref = row['Ref']
        base = row['Base']
        changes = ','.join([f"{r}-{base}" for r in ref if r != base])
        return changes if changes else None
    df['Change'] = df.apply(calculate_change, axis=1)
    df.drop(columns=['Ref'], inplace=True)  
    # Remove the Ref column after processing 
    columns_to_remove = ["gatk_ref"] #
    df.drop(columns=columns_to_remove, errors='ignore', inplace=True)
    
    dicar_df = pd.read_csv(triple_file)
    dicar_dict = pd.Series(dicar_df['Dicar'].values, index=dicar_df['Sequence']).to_dict()
    bases = ['A', 'C', 'G', 'T']
    n_combinations_first = ['N' + second + third for second in bases for third in bases]
    n_combinations_last = [first + second + 'N' for first in bases for second in bases]
    # 
    for comb in n_combinations_first:
        patterns = [b + comb[1:] for b in bases]  #
        filtered_seqs = dicar_df[dicar_df['Sequence'].isin(patterns)]
        if not filtered_seqs.empty:
            mean_dicar = filtered_seqs['Dicar'].mean()
            dicar_dict[comb] = mean_dicar
    # 
    for comb in n_combinations_last:
        patterns = [comb[:-1] + b for b in bases]  # 
        filtered_seqs = dicar_df[dicar_df['Sequence'].isin(patterns)]
        if not filtered_seqs.empty:
            mean_dicar = filtered_seqs['Dicar'].mean()
            dicar_dict[comb] = mean_dicar

###
    drop_columns=["VF2NF","VF2OF","VF2NF_N","VF2OF_N","VF2NF_W","VF2OF_W",
              "VCC2NCC","VCC2OCC","VCC2NCC_N","VCC2OCC_N","VCC2NCC_W","VCC2OCC_W",
              "VCBV2N","VCBV2O",
              "BRBV2BV","BRBV2RBV","BV2RBV","BRBV2BV_N","BRBV2RBV_N","BV2RBV_N","BRBV2BV_W","BRBV2RBV_W","BV2RBV_W",
              "VMut2N","VMut2O","VMut2N_N","VMut2O_N","VMut2N_W","VMut2O_W",
              "VAQ2NAQ","VAQ2OAQ","VAQ2DAQ","VAQ2NAQ_N","VAQ2OAQ_N","VAQ2DAQ_N","VAQ2NAQ_W","VAQ2OAQ_W","VAQ2DAQ_W",
              "VF_R","OF_R","NF_R","VF2NF_R","VF2OF_R",
              "VCC_R","OCC_R","NCC_R","VCC2NCC_R","VCC2OCC_R",
              "BV_R","RBV_R","BRBV_R","BRBV2BV_R","BRBV2RBV_R","BV2RBV_R",
              "OMut2D_R","NMut2D_R","VMut2D_R","VMut2N_R","VMut2O_R",
              "VAQ_R","OAQ_R","NAQ_R","DAQ_R","VAQ2NAQ_R","VAQ2OAQ_R","VAQ2DAQ_R"]
    df = df.drop(drop_columns, axis=1, errors='ignore')###

###
    # 1. VF2NF, VF2OF, VF2NF_N, VF2OF_N, VF2NF_W, VF2OF_W
    columns_to_process1 = [
        ('VF', 'NF', 'VF2NF'),
        ('VF', 'OF', 'VF2OF'),
        ('VF_N', 'NF_N', 'VF2NF_N'),
        ('VF_N', 'OF_N', 'VF2OF_N'),
        ('VF_W', 'NF_W', 'VF2NF_W'),
        ('VF_W', 'OF_W', 'VF2OF_W'),
        ('VCC', 'NCC', 'VCC2NCC'),
        ('VCC', 'OCC', 'VCC2OCC'),
        ('VCC_N', 'NCC_N', 'VCC2NCC_N'),
        ('VCC_N', 'OCC_N', 'VCC2OCC_N'),
        ('VCC_W', 'NCC_W', 'VCC2NCC_W'),
        ('VCC_W', 'OCC_W', 'VCC2OCC_W'),
        ('V_CB_VDP', 'V_CB_NDP', 'VCBV2N'),
        ('V_CB_VDP', 'V_CB_ODP', 'VCBV2O'),
        ('BRBV', 'BV', 'BRBV2BV'),
        ('BRBV', 'RBV', 'BRBV2RBV'),
        ('BV', 'RBV', 'BV2RBV'),
        ('BRBV_N', 'BV_N', 'BRBV2BV_N'),
        ('BRBV_N', 'RBV_N', 'BRBV2RBV_N'),
        ('BV_N', 'RBV_N', 'BV2RBV_N'),
        ('BRBV_W', 'BV_W', 'BRBV2BV_W'),
        ('BRBV_W', 'RBV_W', 'BRBV2RBV_W'),
        ('BV_W', 'RBV_W', 'BV2RBV_W'),
        ('VDPAVG', 'NDPAVG', 'VMut2N'),
        ('VDPAVG', 'ODPAVG', 'VMut2O'),
        ('VDPAVG_N', 'NDPAVG_N', 'VMut2N_N'),
        ('VDPAVG_N', 'ODPAVG_N', 'VMut2O_N'),
        ('VDPAVG_W', 'NDPAVG_W', 'VMut2N_W'),
        ('VDPAVG_W', 'ODPAVG_W', 'VMut2O_W'),
        ('VAQ', 'NAQ', 'VAQ2NAQ'),
        ('VAQ', 'OAQ', 'VAQ2OAQ'),
        ('VAQ', 'DAQ', 'VAQ2DAQ'),
        ('VAQ_N', 'NAQ_N', 'VAQ2NAQ_N'),
        ('VAQ_N', 'OAQ_N', 'VAQ2OAQ_N'),
        ('VAQ_N', 'DAQ_N', 'VAQ2DAQ_N'),
        ('VAQ_W', 'NAQ_W', 'VAQ2NAQ_W'),
        ('VAQ_W', 'OAQ_W', 'VAQ2OAQ_W'),
        ('VAQ_W', 'DAQ_W', 'VAQ2DAQ_W')
    ]
    for num_col, denom_col, new_col in columns_to_process1:
        calculate_ratio(df, num_col, denom_col, new_col)

###
    columns_to_process = [
        ('VF', 'VF_N', 'VF_R'),
        ('OF', 'OF_N', 'OF_R'),
        ('NF', 'NF_N', 'NF_R'),
        ('VF2NF', 'VF2NF_N', 'VF2NF_R'),
        ('VF2OF', 'VF2OF_N', 'VF2OF_R'),
        ('VCC_F', 'VCC_F_N', 'VCC_R'),
        ('OCC_F', 'OCC_F_N', 'OCC_R'),
        ('NCC_F', 'NCC_F_N', 'NCC_R'),
        ('VCC2NCC', 'VCC2NCC_N', 'VCC2NCC_R'),
        ('VCC2OCC', 'VCC2OCC_N', 'VCC2OCC_R'),
        ('BV', 'BV_N', 'BV_R'),
        ('RBV', 'RBV_N', 'RBV_R'),
        ('BRBV', 'BRBV_N', 'BRBV_R'),
        ('BRBV2BV', 'BRBV2BV_N', 'BRBV2BV_R'),
        ('BRBV2RBV', 'BRBV2RBV_N', 'BRBV2RBV_R'),
        ('BV2RBV', 'BV2RBV_N', 'BV2RBV_R'),
        ('OMut2D', 'OMut2D_N', 'OMut2D_R'),
        ('NMut2D', 'NMut2D_N', 'NMut2D_R'),
        ('VMut2D', 'VMut2D_N', 'VMut2D_R'),
        ('VMut2N', 'VMut2N_N', 'VMut2N_R'),
        ('VMut2O', 'VMut2O_N', 'VMut2O_R'),
        ('VAQ', 'VAQ_N', 'VAQ_R'),
        ('OAQ', 'OAQ_N', 'OAQ_R'),
        ('NAQ', 'NAQ_N', 'NAQ_R'),
        ('DAQ', 'DAQ_N', 'DAQ_R'),
        ('VAQ2NAQ', 'VAQ2NAQ_N', 'VAQ2NAQ_R'),
        ('VAQ2OAQ', 'VAQ2OAQ_N', 'VAQ2OAQ_R'),
        ('VAQ2DAQ', 'VAQ2DAQ_N', 'VAQ2DAQ_R')
    ]
    for num_col, denom_col, new_col in columns_to_process:
        df[new_col] = df.apply(lambda row: special_division(row[num_col], row[denom_col]), axis=1)
    
    ###
    Cate_columns=["VF2NF","VF2OF","VF2NF_N","VF2OF_N","VF2NF_W","VF2OF_W",
              "VCC2NCC","VCC2OCC","VCC2NCC_N","VCC2OCC_N","VCC2NCC_W","VCC2OCC_W",
              "VCBV2N","VCBV2O",
              "BRBV2BV","BRBV2RBV","BV2RBV","BRBV2BV_N","BRBV2RBV_N","BV2RBV_N","BRBV2BV_W","BRBV2RBV_W","BV2RBV_W",
              "VMut2N","VMut2O","VMut2N_N","VMut2O_N","VMut2N_W","VMut2O_W",
              "VAQ2NAQ","VAQ2OAQ","VAQ2DAQ","VAQ2NAQ_N","VAQ2OAQ_N","VAQ2DAQ_N","VAQ2NAQ_W","VAQ2OAQ_W","VAQ2DAQ_W",
              "VF_R","OF_R","NF_R","VF2NF_R","VF2OF_R",
              "VCC_R","OCC_R","NCC_R","VCC2NCC_R","VCC2OCC_R",
              "BV_R","RBV_R","BRBV_R","BRBV2BV_R","BRBV2RBV_R","BV2RBV_R",
              "OMut2D_R","NMut2D_R","VMut2D_R","VMut2N_R","VMut2O_R",
              "VAQ_R","OAQ_R","NAQ_R","DAQ_R","VAQ2NAQ_R","VAQ2OAQ_R","VAQ2DAQ_R"]
    ###
    log_columns=["VF2NF","VF2OF","VF2NF_N","VF2OF_N","VF2NF_W","VF2OF_W",
              "VCC2NCC","VCC2OCC","VCC2NCC_N","VCC2OCC_N","VCC2NCC_W","VCC2OCC_W",
              "VCBV2N","VCBV2O",
              "BRBV2BV","BRBV2RBV","BV2RBV","BRBV2BV_N","BRBV2RBV_N","BV2RBV_N","BRBV2BV_W","BRBV2RBV_W","BV2RBV_W",
              "VMut2N","VMut2O","VMut2N_N","VMut2O_N","VMut2N_W","VMut2O_W",
              "VF_R","OF_R","NF_R","VF2NF_R","VF2OF_R",
              "VCC_R","OCC_R","NCC_R","VCC2NCC_R","VCC2OCC_R",
              "BV_R","RBV_R","BRBV_R","BRBV2BV_R","BRBV2RBV_R","BV2RBV_R",
              "OMut2D_R","NMut2D_R","VMut2D_R","VMut2N_R","VMut2O_R"]
    
    # 
    for col in df.columns:
        if col in Cate_columns:
            new_col = col + '_class'
            df[new_col] = df[col].apply(lambda x: -2 if x == -10 else
                                              -1 if x == 0 else
                                              0 if x == -5 or x > 0 else
                                              1 if x == -1 else
                                              2 if x == -2 else np.nan)
        # 2
    for col in log_columns:
        df[col] = df[col].apply(lambda x: np.nan if x <= 0 else np.log10(x))
        # 3
    exclusive_cate_columns = set(Cate_columns) - set(log_columns)
    for col in exclusive_cate_columns:
        df[col] = df[col].apply(lambda x: np.nan if x < 0 else x)

    # 
    dcc_cols = ['DCC', 'DCC_N', 'DCC_W']
    dp_cols  = ['DP', 'DP_N', 'DP_W']
    vcc_cols = ['VCC']          # 
    vdp_cols = ['VDP']
    categorize_values(df, dcc_cols)
    categorize_values(df, dp_cols)
    categorize_values(df, vcc_cols)
    categorize_values(df, vdp_cols)

    df['Raw_Sequence'] = df['Sequence']
    df['Sequence'] = df['Sequence'].replace(dicar_dict)
    ### 
    df.to_csv(output_file, index=False)
    print(f"Processed data appended to: {output_file}")
    count_0 = (df['gatk_filter'] == 0).sum()
    count_1 = (df['gatk_filter'] == 1).sum()
    print(f"gatk_filter 0 count: {count_0}")
    print(f"gatk_filter 1 count: {count_1}")
    ###
    df_single_change = df[df['Change'].apply(lambda x: ',' not in x if pd.notna(x) else False)]
    change_counts = df_single_change.groupby(['Change', 'gatk_filter']).size().unstack(fill_value=0)
    change_counts['Total'] = change_counts.sum(axis=1)
    report2_path = os.path.join(os.path.dirname(output_file), "Report2_change_counts.csv")
    change_counts.to_csv(report2_path)
    print(f"Report2_change_counts saved to: {report2_path}")
    ###
    sequence_counts = df.groupby(['Raw_Sequence', 'gatk_filter']).size().unstack(fill_value=0)
    sequence_counts['Total'] = sequence_counts.sum(axis=1)
    report1_path = os.path.join(os.path.dirname(output_file), "Report1_sequence_counts.csv")
    sequence_counts.to_csv(report1_path)
    print(f"Report1_sequence_counts saved to: {report1_path}")

###      
if __name__ == '__main__':
    args = make_arg_parser()
    tumor_data = read_json_file(args.inn)
    tumor_data = filter_by_threshold(
        tumor_data,
        vcc_min=args.vcc_min,
        vdp_min=args.vdp_min)
    print(f"[Filter] kept {len(tumor_data)} records after VCC/VDP thresholding")
    write_csv_and_analyze_data(tumor_data, args.out, args.triple)
