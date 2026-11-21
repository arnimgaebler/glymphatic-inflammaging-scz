"""Train the sex-specific brain-age models on the control samples (Section 4.9).

For each sex, local controls (group HC) and openBHB controls are pooled. An
epsilon-SVR (RBF kernel) on z-scaled regional grey matter and CSF volumes
(CAT12, Neuromorphometrics atlas) is tuned by grid search (5-fold CV, lowest MAE).
Out-of-fold predictions are then obtained with the selected hyperparameters on the
same folds (hyperparameter selection is therefore not nested; the out-of-fold MAE
is slightly optimistic). The age bias is removed by regressing the out-of-fold
predicted age on chronological age; the brain-age gap (BAG) is the residual.
The final SVR is refitted on all controls.

Input : <root>/<feature_names_file>, <root>/<cohort_file>, <root>/<external_controls_file>
Output: <root>/res/brainage_results_hc_{male,female}.xlsx (local and openBHB controls),
        <root>/model/brain_age_model_{male,female}.pkl, <root>/res/figures/*.png
Requires: numpy, pandas, scikit-learn, joblib, matplotlib, openpyxl

Usage: python brain_age/train_brain_age_model.py [--config config.yaml] [--show-plots]
"""

import argparse
import os
import sys

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import RobustScaler, StandardScaler
from sklearn.svm import SVR

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # brainage_model (also needed to unpickle)
from common import add_config_argument, load_config
from brainage_model import BrainAgeModel, check_sex_coding, plot_and_evaluate_brainage


def make_scaler(scaler_choice):
    """Feature scaler: 'standard' (z-scaling, used for the paper) or 'robust'."""
    if scaler_choice == "robust":
        return RobustScaler()
    if scaler_choice == "standard":
        return StandardScaler()
    raise ValueError("scaler_choice must be 'robust' or 'standard'")


def make_svr_pipeline(scaler_choice, **svr_params):
    """Scaler + RBF epsilon-SVR. The scaler is fitted inside each training fold (no leakage)."""
    return Pipeline([("scaler", make_scaler(scaler_choice)), ("svr", SVR(kernel="rbf", **svr_params))])


def fit_age_bias_model(y_true, pred_raw_age):
    """Linear age-bias model ``pred_raw_age ~ age``.

    Returns
    -------
    model, slope, intercept, predicted age from the bias model, BAG (residual)
    """
    lm = LinearRegression().fit(y_true.reshape(-1, 1), pred_raw_age)
    pred_from_age_model = lm.predict(y_true.reshape(-1, 1))
    bag = pred_raw_age - pred_from_age_model
    return lm, lm.coef_[0], lm.intercept_, pred_from_age_model, bag


def train_brainage_model(X, y, subject_ids, sex, cfg, figure_dir, show_plots=False):
    """Tune, cross-validate and refit the brain-age model of one sex.

    Writes ``res/brainage_results_hc_<sex>.xlsx`` and returns a ``BrainAgeModel``.
    """
    cv = KFold(n_splits=cfg["cv_folds"], shuffle=True, random_state=cfg["cv_seed"])
    grid = GridSearchCV(estimator=make_svr_pipeline(cfg["scaler"]), param_grid=cfg["param_grid"],
                        cv=cv, scoring="neg_mean_absolute_error", n_jobs=cfg["n_jobs"], verbose=2)
    grid.fit(X, y)
    best_params = grid.best_params_
    best_svr = grid.best_estimator_.named_steps["svr"]
    svr_params = {"C": best_svr.C, "gamma": best_svr.gamma, "epsilon": best_svr.epsilon}

    # Out-of-fold predictions with the selected hyperparameters (same folds as the grid search)
    cv_pred_raw_age = np.zeros_like(y, dtype=float)
    for train_idx, test_idx in cv.split(X):
        fold_model = make_svr_pipeline(cfg["scaler"], **svr_params)
        fold_model.fit(X[train_idx], y[train_idx])
        cv_pred_raw_age[test_idx] = fold_model.predict(X[test_idx])

    bias_model, slope, intercept, cv_pred_from_age_model, cv_bag = fit_age_bias_model(y, cv_pred_raw_age)

    print("Model performance:")
    print(f"MAE = {mean_absolute_error(y, cv_pred_raw_age):.3f}")
    print(f"RMSE = {np.sqrt(mean_squared_error(y, cv_pred_raw_age)):.3f}")
    print(f"R² raw prediction = {r2_score(y, cv_pred_raw_age):.3f}")
    print(f"C = {svr_params['C']:.3f}")
    print(f"gamma (SVR kernel parameter) = {svr_params['gamma']}")
    print(f"epsilon = {svr_params['epsilon']:.3f}")
    print(f"Bias model slope = {slope:.6f}")
    print(f"Bias model intercept = {intercept:.6f}")
    print(f"Correlation(BAG, age) after residualization = {np.corrcoef(cv_bag, y)[0, 1]:.6f}")

    # Bias-corrected predicted age = chronological age + BAG (diagnostic plot only)
    cv_pred_age_bias_corrected = y + cv_bag
    plot_and_evaluate_brainage(y, cv_pred_raw_age, cv_pred_age_bias_corrected, title_prefix=sex,
                               save_path=os.path.join(figure_dir, f"brainage_hc_{sex}.png"),
                               show=show_plots)

    result_df = pd.DataFrame({
        "subject": subject_ids,
        "true_age": y,
        "pred_age_raw": cv_pred_raw_age,
        "pred_age_from_linear_bias_model": cv_pred_from_age_model,
        "pred_age_bias_corrected": cv_pred_age_bias_corrected,
        "brain_age_gap_residual": cv_bag,
        "gender_factor": [sex] * len(cv_bag),
    })
    result_df.to_excel(os.path.join(cfg["root"], "res", f"brainage_results_hc_{sex}.xlsx"), index=False)

    final_model = make_svr_pipeline(cfg["scaler"], **svr_params)
    final_model.fit(X, y)
    return BrainAgeModel(model=final_model, alpha=slope, beta=intercept, cv_pred=cv_pred_raw_age,
                         best_params=best_params, bias_model=bias_model)


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    parser.add_argument("--show-plots", action="store_true", help="open the diagnostic plots interactively")
    args = parser.parse_args()
    cfg = load_config(args.config)["brain_age"]
    root = cfg["root"]
    for folder in ("model", "res"):
        os.makedirs(os.path.join(root, folder), exist_ok=True)

    feature_names = pd.read_excel(os.path.join(root, cfg["feature_names_file"]), header=None)[0].tolist()
    feature_cols = feature_names[:cfg["n_features"]]

    cohort = pd.read_excel(os.path.join(root, cfg["cohort_file"]))
    controls = cohort[cohort["group"] == cfg["control_label"]]
    external = pd.read_excel(os.path.join(root, cfg["external_controls_file"]))
    train_data_all = pd.concat([controls, external], axis=0, ignore_index=True)
    check_sex_coding(train_data_all, cfg["sexes"], "the training controls")

    for sex in cfg["sexes"]:
        train_data = train_data_all[train_data_all["gender_factor"] == sex]
        X_train = train_data[feature_cols].values
        y_train = train_data["age"].values
        print("X_train shape:", X_train.shape)
        print("y_train shape:", y_train.shape)
        print("subject length:", len(train_data["subject"]))

        model = train_brainage_model(X_train, y_train, train_data["subject"], sex, cfg,
                                     figure_dir=os.path.join(root, "res", "figures"),
                                     show_plots=args.show_plots)
        joblib.dump(model, os.path.join(root, "model", f"brain_age_model_{sex}.pkl"))
    print("end")


if __name__ == "__main__":
    main()
