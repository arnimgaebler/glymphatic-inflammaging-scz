"""Brain-age model container and shared helpers (Section 4.9).

``BrainAgeModel`` is pickled with joblib by ``train_brain_age_model.py`` and loaded by
``predict_brain_age.py``. Class name, module name and field names are those used
for the published models, so the original ``.pkl`` files can still be loaded.
"""

import os
from dataclasses import dataclass, field
from typing import Any, Dict, Optional

import numpy as np


@dataclass
class BrainAgeModel:
    """Fitted brain-age model of one sex.

    Attributes
    ----------
    model : sklearn Pipeline
        Scaler + epsilon-SVR (RBF kernel) refitted on all training controls.
    alpha : float
        Slope of the age-bias model ``predicted_age = alpha * age + beta``.
    beta : float
        Intercept of the age-bias model.
    cv_pred : ndarray
        Out-of-fold raw predicted ages of the training controls.
    best_params : dict
        Hyperparameters selected by the grid search.
    bias_model : sklearn LinearRegression, optional
        The fitted age-bias model itself (same slope and intercept).
    """
    model: Any
    alpha: float
    beta: float
    cv_pred: np.ndarray
    best_params: Dict[str, Any] = field(default_factory=dict)
    bias_model: Optional[Any] = None


def plot_and_evaluate_brainage(y, pred_raw_age, pred_age_bias_corrected, title_prefix="",
                               save_path=None, show=False):
    """Scatter plots of raw and bias-corrected predictions against age; prints R².

    The R² of the bias-corrected prediction (age + BAG) is a diagnostic only and
    not a performance measure, because the correction uses chronological age.

    Parameters
    ----------
    save_path : str, optional
        PNG file for the figure.
    show : bool
        Open an interactive window (as in the original scripts).
    """
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.metrics import r2_score

    fig = plt.figure(figsize=(12, 5))
    for i, (pred, colour, label) in enumerate([(pred_raw_age, "blue", "Raw"),
                                               (pred_age_bias_corrected, "green", "Bias-Corrected")], 1):
        plt.subplot(1, 2, i)
        plt.scatter(y, pred, c=colour, alpha=0.6)
        plt.plot([y.min(), y.max()], [y.min(), y.max()], "r--", label="y = x")
        plt.xlabel("Chronological Age")
        plt.ylabel(f"Predicted Brain Age ({label})")
        plt.title(f"{title_prefix} {label} Prediction")
        plt.legend()
    plt.tight_layout()
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        fig.savefig(save_path, dpi=150)
    if show:
        plt.show()
    plt.close(fig)

    r2_raw = r2_score(y, pred_raw_age)
    r2_corrected = r2_score(y, pred_age_bias_corrected)
    print("===== R² Evaluation =====")
    print(f"R² Raw Prediction = {r2_raw:.3f}")
    print(f"R² Bias-Corrected Prediction (diagnostic only) = {r2_corrected:.3f}")
    print("=========================")
    return r2_raw, r2_corrected


def check_sex_coding(table, sexes, label):
    """Warn about rows whose ``gender_factor`` matches none of the modelled sexes (they are not used)."""
    unused = table[~table["gender_factor"].isin(sexes)]
    if len(unused):
        print(f"WARNING: {len(unused)} rows of {label} have gender_factor not in {sexes} "
              f"and are not used: {sorted(map(str, unused['gender_factor'].unique()))}")
