"""Compute tree-path-dependent Tree SHAP on the held-out rows of a fitted fold."""

import numpy as np


def attribute_held_out(estimator, held_out):
    from shap import TreeExplainer

    explainer = TreeExplainer(estimator, feature_perturbation="tree_path_dependent")
    phi = np.asarray(explainer.shap_values(held_out))
    expected = np.asarray(explainer.expected_value).item()
    return phi, np.full(len(held_out), expected)
