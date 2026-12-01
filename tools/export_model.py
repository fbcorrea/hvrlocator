"""The npz Random Forest model format used by HVRLocator.

`ecoli_rf_model.npz` stores the trees of the forest as plain numpy arrays, so
reading it needs numpy only: no scikit-learn, no joblib, and nothing that breaks
when scikit-learn changes its internal node dtype.

`rf_model_hvrlocator.py` writes a model with `export_arrays()`. Layout, one entry
per tree in a flat set of arrays:

    format_version  int64            1
    n_features      int64            number of features per sample
    feature_columns unicode[N]       feature order, checked against FEATURE_COLUMNS
    classes         int64[2]         model.classes_; proba is for classes[1]
    tree_offsets    int32[T+1]       node offset of every tree in the arrays below
    left, right     int32[sum_nodes] child node index, -1 for leaves (absolute)
    feature         int16[sum_nodes] split feature index, -2 in leaves
    threshold       float64[sum_nodes] split threshold, -2.0 in leaves
    proba           float64[sum_nodes] probability of classes[1] at that node
    sklearn_version unicode          version that trained the forest (provenance)

`hvrlocator.load_rf_model()` validates these keys, the version and the feature
order; `hvrlocator.predict_rf_proba()` averages the leaf probability of every
tree.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from hvrlocator import MODEL_FORMAT_VERSION  # noqa: E402


def export_arrays(model, feature_columns):
    """Return the arrays of the npz format for a fitted sklearn Random Forest."""
    import sklearn

    n_classes = len(model.classes_)
    if n_classes != 2:
        raise ValueError(f"expected a two-class model, {model.__class__.__name__} has {n_classes}")

    trees = model.estimators_
    offsets = np.cumsum([0] + [est.tree_.node_count for est in trees])
    left, right = [], []
    for base, est in zip(offsets[:-1], trees):
        for children, out in ((est.tree_.children_left, left), (est.tree_.children_right, right)):
            idx = children.astype(np.int64).copy()
            idx[idx >= 0] += base           # per-tree index -> absolute index
            out.append(idx)

    def join(parts, dtype):
        return np.concatenate(parts).astype(dtype)

    return {
        'format_version': np.int64(MODEL_FORMAT_VERSION),
        'n_features': np.int64(model.n_features_in_),
        'feature_columns': np.array([str(c) for c in feature_columns]),
        'classes': model.classes_.astype(np.int64),
        'tree_offsets': offsets.astype(np.int32),
        'left': join(left, np.int32),
        'right': join(right, np.int32),
        'feature': join([e.tree_.feature for e in trees], np.int16),
        'threshold': join([e.tree_.threshold for e in trees], np.float64),
        'proba': join(
            [e.tree_.value[:, 0, 1] / e.tree_.value[:, 0, :].sum(axis=1) for e in trees],
            np.float64,
        ),
        'sklearn_version': np.array(sklearn.__version__),
    }
