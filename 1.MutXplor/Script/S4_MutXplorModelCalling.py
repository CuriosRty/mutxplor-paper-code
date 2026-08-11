import os
import argparse
import pandas as pd
from pycaret.classification import load_model, predict_model

def parse_args():
    p = argparse.ArgumentParser(
        description="Apply MutXplor trained model to a feature CSV and output full predictions and filtered mutation sites."
    )
    p.add_argument("-m", "--model_dir", required=True, help="Directory containing the trained .pkl model.")
    p.add_argument("-n", "--model_name", required=True, help="Model name without '.pkl' suffix.")
    p.add_argument("-i", "--input_csv", required=True, help="Input feature CSV file (from Step 3).")
    p.add_argument("-o", "--output_dir", required=True, help="Directory to save prediction results.")
    return p.parse_args()

def run_prediction(model_dir, model_name, input_csv, output_dir):
    model_path = os.path.join(os.path.abspath(model_dir), model_name)
    input_csv = os.path.abspath(input_csv)
    output_dir = os.path.abspath(output_dir)

    model = load_model(model_path)
    print(f"Model loaded: {model_name}.pkl")


    df = pd.read_csv(input_csv)
    print(f"Processing: {os.path.basename(input_csv)}")
    pred_df = predict_model(model, data=df)


    os.makedirs(output_dir, exist_ok=True)


    all_pred_path = os.path.join(output_dir, "all_predictions.csv")
    pred_df.to_csv(all_pred_path, index=False)
    print(f"All predictions saved: {all_pred_path}")


    positive_df = pred_df[pred_df['prediction_label'] == 1]
    if all(col in positive_df.columns for col in ['Chrom', 'POS', 'Base', 'Change']):
        mut_path = os.path.join(output_dir, "predicted_mutations.csv")
        positive_df[['Chrom', 'POS', 'Base', 'Change']].drop_duplicates().to_csv(mut_path, index=False)
        print(f"Positive mutation list saved: {mut_path}")
    else:
        print("Missing required columns (Chrom, POS, Base, Change); cannot extract mutation sites.")

if __name__ == "__main__":
    args = parse_args()
    run_prediction(
        model_dir=args.model_dir,
        model_name=args.model_name,
        input_csv=args.input_csv,
        output_dir=args.output_dir
    )
