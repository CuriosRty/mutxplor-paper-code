"""Run MutXplor v1.0 S4 in order, once per table, with one model load."""
import argparse
from pathlib import Path

import pandas as pd
from pycaret.classification import load_model, predict_model


def predict_one(model, source, destination):
    df = pd.read_csv(source)
    pred_df = predict_model(model, data=df)
    positive_df = pred_df[pred_df['prediction_label'] == 1]
    sites = positive_df[['Chrom', 'POS', 'Base', 'Change']].drop_duplicates()
    destination.mkdir(parents=True, exist_ok=False)
    pred_df.to_csv(destination / 'all_predictions.csv', index=False)
    sites.to_csv(destination / 'predicted_mutations.csv', index=False)
    print(f"{source.name} -> {destination} ({len(pred_df)} rows, {len(sites)} sites)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-m", "--model_dir", type=Path, required=True)
    parser.add_argument("-n", "--model_name", required=True, help="Without .pkl")
    parser.add_argument("--pair", nargs=2, action="append", required=True,
                        type=Path, metavar=("INPUT_CSV", "NEW_OUTPUT_DIR"))
    args = parser.parse_args()
    seen = set()
    for source, destination in args.pair:
        if not source.is_file():
            parser.error(f"Missing input {source}")
        target = destination.resolve()
        if target.exists() or any(target == other or target in other.parents
                                  or other in target.parents for other in seen):
            parser.error(f"Use a distinct, new output directory for each table ({target})")
        seen.add(target)
    model_path = args.model_dir.resolve() / args.model_name
    model = load_model(str(model_path))
    for source, destination in args.pair:
        predict_one(model, source, destination)


if __name__ == "__main__":
    main()
