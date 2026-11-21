"""Apply the sex-specific brain-age models to the patients (Section 4.9).

The patients' raw predicted age comes from the final model (trained on all
controls); their BAG is the residual from the control-derived age-bias model:
BAG = predicted_age - (alpha * age + beta).

Input : <root>/<feature_names_file>, <root>/<cohort_file> (rows of group SZ),
        <root>/model/brain_age_model_{male,female}.pkl (train_brain_age_model.py)
Output: <root>/res/brainage_results_sz_{male,female}.xlsx, <root>/res/figures/*.png
Requires: numpy, pandas, scikit-learn (same version as for training), joblib, matplotlib, openpyxl

Usage: python brain_age/predict_brain_age.py [--config config.yaml] [--show-plots]
"""

import argparse
import os
import sys

import joblib
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # brainage_model (also needed to unpickle)
from common import add_config_argument, load_config
from brainage_model import BrainAgeModel, check_sex_coding, plot_and_evaluate_brainage  # noqa: F401 (unpickling)


def apply_bias_model(y_true, pred_raw_age, brainage_model):
    """BAG and bias-corrected age of new subjects from the stored age-bias model."""
    if getattr(brainage_model, "bias_model", None) is not None:
        pred_from_age_model = brainage_model.bias_model.predict(y_true.reshape(-1, 1))
    else:   # models that store only slope and intercept
        pred_from_age_model = brainage_model.alpha * y_true + brainage_model.beta
    bag = pred_raw_age - pred_from_age_model
    return pred_from_age_model, bag, y_true + bag


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    parser.add_argument("--show-plots", action="store_true", help="open the diagnostic plots interactively")
    args = parser.parse_args()
    cfg = load_config(args.config)["brain_age"]
    root = cfg["root"]
    os.makedirs(os.path.join(root, "res"), exist_ok=True)

    feature_names = pd.read_excel(os.path.join(root, cfg["feature_names_file"]), header=None)[0].tolist()
    feature_cols = feature_names[:cfg["n_features"]]
    cohort = pd.read_excel(os.path.join(root, cfg["cohort_file"]))
    patients = cohort[cohort["group"] == cfg["patient_label"]]
    check_sex_coding(patients, cfg["sexes"], "the patients")

    for sex in cfg["sexes"]:
        brainage_model = joblib.load(os.path.join(root, "model", f"brain_age_model_{sex}.pkl"))
        predict_data = patients[patients["gender_factor"] == sex]
        X = predict_data[feature_cols].values
        y = predict_data["age"].values

        pred_raw_age = brainage_model.model.predict(X)
        pred_from_age_model, bag, pred_age_bias_corrected = apply_bias_model(y, pred_raw_age, brainage_model)
        plot_and_evaluate_brainage(y, pred_raw_age, pred_age_bias_corrected, title_prefix=f"SZ {sex}",
                                   save_path=os.path.join(root, "res", "figures", f"brainage_sz_{sex}.png"),
                                   show=args.show_plots)

        result_df = pd.DataFrame({
            "subject": list(predict_data["subject"]),
            "true_age": y,
            "pred_age_raw": pred_raw_age,
            "pred_age_from_linear_bias_model": pred_from_age_model,
            "pred_age_bias_corrected": pred_age_bias_corrected,
            "brain_age_gap_residual": bag,
            "gender_factor": [sex] * len(bag),
        })
        save_path = os.path.join(root, "res", f"brainage_results_sz_{sex}.xlsx")
        result_df.to_excel(save_path, index=False)
        print("Results saved:", save_path)


if __name__ == "__main__":
    main()
