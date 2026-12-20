"""MutXplor BIB v1 Step 3. Same CLI, thresholds and CSV semantics on the same host.

Derived from S3_FeatureSup_V3.1.py and the 2026-11-24 S3_FeatureSup_fast.py.
Only the public Step 2 JSON format is targeted. Preserve pandas' whole-table
dtype inference and use scalar log10 to avoid CPU-dependent vector rounding.
"""
import json
import numpy as np
import pandas as pd
import argparse
import gzip


def make_arg_parser():
    parser = argparse.ArgumentParser(description="Filter MutXplor candidate reads and write the model feature table.")
    parser.add_argument('-o', '--out', type=str, required=True, help='Output CSV file')
    parser.add_argument('-i', '--inn', type=str, required=True, help='Input JSON file')
    parser.add_argument('-s', '--sample', type=str, required=True, help='Sample name for the plots')
    parser.add_argument('-r', '--random-seed', type=int, default=6, help='Random seed for reproducibility')
    parser.add_argument('-cc','--vccmin', type=int, default=3,help='Minimum VCC to keep a record (default: 3)')
    parser.add_argument('-dp','--vdpmin', type=int, default=3, help='Minimum VDP to keep a record (default: 3)')
    parser.add_argument('--pon', type=str, required=True, help='Path to Panel of Normals file')
    parser.add_argument('--edit', type=str, required=True, help='Path to RNA editing site file')
    parser.add_argument('--triple', type=str, required=True,
                        help='Path to Triple.csv containing Sequence and Dicar columns')

    return parser.parse_args()


def open_text_file(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, 'r')


def read_candidates(path, vcc_min, vdp_min):
    """Share field names across reads, retain insertion order and one-based coordinates."""
    rows = []
    schemas = {}
    sites = {}
    with open(path, 'r') as stream:
        for line in stream:
            try:
                data = json.loads(line)
            except json.JSONDecodeError as exc:
                print(f"Error reading JSON: {exc}")
                continue
            region = next(iter(data))
            chrom = region.split('_')[0]
            for pos0, entries in data[region].items():
                if not isinstance(entries, dict):
                    continue
                for name, record in entries.items():
                    if not isinstance(record, dict) or not record:
                        continue
                    if not (record.get('VCC', 0) >= vcc_min and record.get('VDP', 0) >= vdp_min):
                        continue
                    record['queryname'] = name
                    record['Chrom'] = chrom
                    record['POS'] = int(pos0) + 1
                    position = str(record['POS'])
                    sites.setdefault(chrom, {}).setdefault(position, ())
                    fields = tuple(record)
                    schema = schemas.setdefault(fields, fields)
                    rows.append((schema, tuple(record.values()), chrom, position, record.get('Base', '')))
    return rows, sites


def filter_candidates(rows, sites, edit, pon):
    """Store exclusions only for candidate loci. Compare literal POS, REF and all ALT strings."""
    with open_text_file(edit) as stream:
        for line in stream:
            if not line.startswith('#'):
                chrom, pos = line.strip().split('\t', 2)[:2]
                if chrom in sites and pos in sites[chrom]:
                    sites[chrom][pos] = None
    with open_text_file(pon) as stream:
        for line in stream:
            if not line.startswith('#'):
                chrom, pos, _, ref, alt = line.strip().split('\t', 5)[:5]
                if chrom not in sites or pos not in sites[chrom]:
                    continue
                banned = sites[chrom][pos]
                if banned is None:
                    continue
                if not banned:
                    banned = sites[chrom][pos] = set()
                banned.add(ref)
                banned.update(alt.split(','))
    included = []
    first_schema = None
    uniform = True
    for fields, values, chrom, pos, base in rows:
        banned = sites[chrom][pos]
        if banned is None or base in banned:
            continue
        if first_schema is None:
            first_schema = fields
        if fields is not first_schema:
            uniform = False
        included.append((fields, values))
    print(f"[PON/RNA] kept {len(included)} records after background filtering")
    if not included:
        # The original fails on an empty frame. Never synthesize a positive or a placeholder.
        raise ValueError('No candidates left for Step 3. No feature CSV was generated.')
    if uniform:
        return pd.DataFrame([values for _, values in included], columns=first_schema)
    # Dict construction preserves pandas' union order for mixed schemas.
    return pd.DataFrame([dict(zip(keys, vals)) for keys, vals in included])


def read_table(args):
    rows, sites = read_candidates(args.inn, args.vccmin, args.vdpmin)
    print(f"[Filter] kept {len(rows)} records after VCC/VDP thresholding")
    return filter_candidates(rows, sites, args.edit, args.pon)


def ratio_values(numerator, denominator):
    """S2 integer counts fit exactly into float64. Preserve the BIB division-by-zero codes."""
    a, b = numerator, denominator
    values = np.where(a == 0, -5.0, -1.0)
    return np.divide(a, b, out=values, where=b != 0)


def special_ratio_values(a, b):
    """The BIB row lambda returns an int iff either operand is a sentinel."""
    regular_a = (a != 0) & (a != -1) & (a != -5)
    regular_b = (b != 0) & (b != -1) & (b != -5)
    # Keep integer columns integer if no row divides. A surviving zero in a
    # non-log column then serializes as "0", not "0.0".
    divides = regular_a & regular_b
    out = np.empty(a.shape, dtype=np.float64 if divides.any() else np.int64)
    if divides.any():
        np.divide(a, b, out=out, where=divides)
    out[a == 0] = 0
    out[a == -1] = -1
    out[a == -5] = -5
    for denom, codes in ((0, (-5, -2, -1, -1)), (-1, (-10, -5, 0, 0)), (-5, (0, -1, -5, -5))):
        mask = b == denom
        if mask.any():
            subset = a[mask]
            out[mask] = np.select(
                [subset == 0, subset == -1, subset == -5], codes[:3], default=codes[3]
            )
    return out


def logged(values):
    """Run the exact scalar ufunc once per distinct positive double."""
    positive = values > 0
    out = np.full(values.shape, np.nan)
    if positive.any():
        codes, distinct = pd.factorize(values[positive], sort=False)
        lookup = np.fromiter((np.log10(float(x)) for x in distinct), dtype=float, count=len(distinct))
        out[positive] = lookup[codes]
    return out


def ratio_classes(values):
    """Classify before masking or logging, while the sentinel is still present."""
    a = values
    classes = np.select(
        [a == -10, a == 0, (a == -5) | (a > 0), a == -1, a == -2],
        [-2, -1, 0, 1, 2],
        default=np.nan,
    )
    if not np.isnan(classes).any():
        return classes.astype(np.int64)
    return classes


def categorize_values(data):
    for col in ['DCC', 'DCC_N', 'DCC_W', 'DP', 'DP_N', 'DP_W', 'VCC', 'VDP']:
        data[col] = data[col].fillna(0)
        data[f"{col}_class"] = pd.cut(
            data[col],
            bins=[-np.inf, 5, 10, 20, 50, np.inf],
            labels=[1, 2, 3, 4, 5],
            right=False
        )

# Process Ref and BASE columns to compute mutation directions
def calculate_change(ref, base):
    changes = ",".join(f"{r}-{base}" for r in ref if r != base)
    return changes or None


def write_csv_and_analyze_data(df, output_file, triple_file):
    df['Change'] = [calculate_change(ref, base) for ref, base in zip(df['Ref'], df['Base'])]
    df.drop(columns=['Ref'], inplace=True)  # Remove the Ref column after processing
    # Remove specified columns
    columns_to_remove = ["gatk_ref"] #"Cell_detail", "CB"
    df.drop(columns=columns_to_remove, errors='ignore', inplace=True)

    dicar_df = pd.read_csv(triple_file)
    dicar_dict = pd.Series(dicar_df['Dicar'].values, index=dicar_df['Sequence']).to_dict()
    bases = ['A', 'C', 'G', 'T']
    n_combinations_first = ['N' + second + third for second in bases for third in bases]
    n_combinations_last = [first + second + 'N' for first in bases for second in bases]

    for comb in n_combinations_first:
        patterns = [b + comb[1:] for b in bases]
        filtered_seqs = dicar_df[dicar_df['Sequence'].isin(patterns)]
        if not filtered_seqs.empty:
            mean_dicar = filtered_seqs['Dicar'].mean()
            dicar_dict[comb] = mean_dicar

    for comb in n_combinations_last:
        patterns = [comb[:-1] + b for b in bases]
        filtered_seqs = dicar_df[dicar_df['Sequence'].isin(patterns)]
        if not filtered_seqs.empty:
            mean_dicar = filtered_seqs['Dicar'].mean()
            dicar_dict[comb] = mean_dicar

##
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

    ratio_names = [name for _, _, name in columns_to_process1 + columns_to_process]
    df = df.drop(columns=ratio_names, errors="ignore")

    # Compute cross-group ratios before masking the first-stage codes.
    ratios = {
        name: ratio_values(df[num].to_numpy(), df[den].to_numpy())
        for num, den, name in columns_to_process1
    }

    def operand(name):
        return ratios[name] if name in ratios else df[name].to_numpy()

    for num, den, name in columns_to_process:
        ratios[name] = special_ratio_values(operand(num), operand(den))

    log_columns=["VF2NF","VF2OF","VF2NF_N","VF2OF_N","VF2NF_W","VF2OF_W",
              "VCC2NCC","VCC2OCC","VCC2NCC_N","VCC2OCC_N","VCC2NCC_W","VCC2OCC_W",
              "VCBV2N","VCBV2O",
              "BRBV2BV","BRBV2RBV","BV2RBV","BRBV2BV_N","BRBV2RBV_N","BV2RBV_N","BRBV2BV_W","BRBV2RBV_W","BV2RBV_W",
              "VMut2N","VMut2O","VMut2N_N","VMut2O_N","VMut2N_W","VMut2O_W",
              "VF_R","OF_R","NF_R","VF2NF_R","VF2OF_R",
              "VCC_R","OCC_R","NCC_R","VCC2NCC_R","VCC2OCC_R",
              "BV_R","RBV_R","BRBV_R","BRBV2BV_R","BRBV2RBV_R","BV2RBV_R",
              "OMut2D_R","NMut2D_R","VMut2D_R","VMut2N_R","VMut2O_R"]


    log_names = set(log_columns)
    classes = {}
    for name, values in ratios.items():
        classes[name + "_class"] = ratio_classes(values)
        if name in log_names:
            ratios[name] = logged(values)
        elif (values < 0).any():
            ratios[name] = np.where(values < 0, np.nan, values)
    # Dict updates retain the positions of any class columns already present.
    data = {col: df[col] for col in df}
    data.update(ratios)
    data.update(classes)
    categorize_values(data)
    df = pd.DataFrame(data)
    del data, ratios, classes

    df['Sequence'] = df['Sequence'].replace(dicar_dict)
    df.to_csv(output_file, index=False)
    print(f"Feature table written to: {output_file}")


if __name__ == '__main__':
    args = make_arg_parser()

    write_csv_and_analyze_data(read_table(args), args.out, args.triple)

