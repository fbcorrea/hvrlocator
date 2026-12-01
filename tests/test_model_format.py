"""Tests for the npz Random Forest model format.

The shipped model stores the trees as plain numpy arrays, so reading it needs
neither scikit-learn nor joblib and cannot break when scikit-learn changes its
internal node layout. These tests pin the format, the agreement with the forest
scikit-learn builds from the same arrays, and the error messages for files this
version cannot read.

They also keep the pickle the npz replaced (tests/data) as a reference:
test_npz_reproduces_the_pickle_it_replaced shows that both agree wherever the
pickle can still be loaded.
"""

import numpy as np
import pytest

import hvrlocator
from conftest import REPO_ROOT, RF_MODEL
from tools.export_model import export_arrays

#: Predictions of the shipped model for fixed feature vectors, recorded when the
#: npz was exported from the scikit-learn forest (both agreed bit for bit). They
#: guard against a model file being regenerated, truncated or subtly changed.
GOLDEN_PREDICTIONS = {
    "all_zero": 0.04,
    "no_reads": 0.04,
    "high_quality_pair": 0.03,
    "low_quality_pair": 0.04,
    "random_0": 0.04,
    "random_1": 0.14,
}

FORMAT_KEYS = set(hvrlocator.MODEL_KEYS) | {"sklearn_version"}


def test_shipped_model_is_an_npz():
    assert hvrlocator.MODEL_FILE == "ecoli_rf_model.npz"
    assert RF_MODEL.exists()


def test_shipped_model_layout(model_loadable):
    model = hvrlocator.load_rf_model(str(RF_MODEL))
    assert set(model) == FORMAT_KEYS
    assert int(model['format_version']) == hvrlocator.MODEL_FORMAT_VERSION
    assert int(model['n_features']) == len(hvrlocator.FEATURE_COLUMNS)
    assert [str(c) for c in model['feature_columns']] == hvrlocator.FEATURE_COLUMNS
    assert model['classes'].tolist() == [0, 1]

    offsets = model['tree_offsets']
    n_nodes = len(model['left'])
    assert len(offsets) - 1 == 100                      # one entry per tree
    assert offsets[0] == 0 and offsets[-1] == n_nodes
    assert np.all(np.diff(offsets) > 0)
    for key in ('left', 'right', 'feature', 'threshold', 'proba'):
        assert len(model[key]) == n_nodes
    assert (model['left'] == -1).sum() == (model['right'] == -1).sum()
    assert np.all((model['proba'] >= 0) & (model['proba'] <= 1))


def test_traversal_follows_the_split_rule():
    """Hand-built two-leaf tree: the walk must pick the leaf the thresholds imply."""
    model = {
        'format_version': np.int64(1),
        'n_features': np.int64(1),
        'feature_columns': np.array(['only']),
        'classes': np.array([0, 1]),
        'tree_offsets': np.array([0, 3], dtype=np.int32),
        'left': np.array([1, -1, -1], dtype=np.int32),
        'right': np.array([2, -1, -1], dtype=np.int32),
        'feature': np.array([0, -2, -2], dtype=np.int16),
        'threshold': np.array([2.5, -2.0, -2.0]),
        'proba': np.array([0.5, 0.2, 0.9]),
    }
    assert hvrlocator.predict_rf_proba(model, [1.0]) == pytest.approx(0.2)
    assert hvrlocator.predict_rf_proba(model, [2.5]) == pytest.approx(0.2)   # <= goes left
    assert hvrlocator.predict_rf_proba(model, [2.5001]) == pytest.approx(0.9)


def test_traversal_rejects_the_wrong_number_of_features():
    model = hvrlocator.load_rf_model(str(RF_MODEL))
    with pytest.raises(ValueError, match="expected 16 features"):
        hvrlocator.predict_rf_proba(model, [1.0, 2.0])


def test_shipped_model_keeps_its_predictions(model_loadable):
    model = hvrlocator.load_rf_model(str(RF_MODEL))
    rng = np.random.default_rng(2024)
    random_vectors = [np.round(rng.uniform(0, 40, 16), 6).tolist() for _ in range(2)]
    features = {
        'all_zero': [0.0] * 16,
        'no_reads': [0] * 16,
        'high_quality_pair': [0, 0, 0, 0, 0, 0, 0, 0, 300, 38.2, 38, 1.4, 35, 40, 38, 39],
        'low_quality_pair': [300, 12.1, 12, 3.9, 3, 25, 9, 15, 0, 0, 0, 0, 0, 0, 0, 0],
        'random_0': random_vectors[0],
        'random_1': random_vectors[1],
    }
    for name, vector in features.items():
        assert hvrlocator.predict_rf_proba(model, vector) == GOLDEN_PREDICTIONS[name], name


def test_npz_reproduces_the_pickle_it_replaced(legacy_estimator, model_loadable):
    """The npz must predict exactly what the scikit-learn forest it replaced predicted.

    tests/data/ecoli_rf_model_sklearn_1.1.3.pkl is the pickle the shipped npz was
    exported from; this is what the export format is checked against.
    """
    model = hvrlocator.load_rf_model(str(RF_MODEL))
    assert len(model["tree_offsets"]) - 1 == legacy_estimator.n_estimators
    assert legacy_estimator.classes_.tolist() == model["classes"].tolist()

    rng = np.random.default_rng(7)
    vectors = rng.uniform(0, 40, size=(500, len(hvrlocator.FEATURE_COLUMNS)))
    vectors = np.vstack([vectors, np.zeros((1, len(hvrlocator.FEATURE_COLUMNS)))])
    expected = legacy_estimator.predict_proba(vectors)[:, 1]
    predicted = np.array([hvrlocator.predict_rf_proba(model, row.tolist()) for row in vectors])
    assert np.abs(predicted - expected).max() == 0.0


def test_export_reproduces_the_estimator_exactly(sklearn_available, tmp_path):
    """Exported trees must give the same probabilities as scikit-learn itself."""
    RandomForestClassifier = pytest.importorskip("sklearn.ensemble").RandomForestClassifier

    rng = np.random.default_rng(0)
    samples = rng.uniform(0, 40, size=(200, len(hvrlocator.FEATURE_COLUMNS)))
    labels = (samples[:, 0] + samples[:, 8] > 20).astype(int)
    estimator = RandomForestClassifier(n_estimators=15, random_state=0).fit(samples, labels)

    path = tmp_path / "model.npz"
    np.savez_compressed(path, **export_arrays(estimator, hvrlocator.FEATURE_COLUMNS))
    model = hvrlocator.load_rf_model(str(path))

    expected = estimator.predict_proba(samples)[:, 1]
    predicted = np.array([hvrlocator.predict_rf_proba(model, row) for row in samples])
    assert np.abs(predicted - expected).max() == 0.0


def test_other_model_formats_are_reported(tmp_path):
    path = tmp_path / "model.h5"
    path.write_bytes(b"x")
    with pytest.raises(ValueError, match="is not a model: expected the .npz format"):
        hvrlocator.load_rf_model(str(path))


def test_npz_without_the_format_keys_is_rejected(tmp_path):
    path = tmp_path / "other.npz"
    np.savez(path, left=np.array([1]), right=np.array([1]))
    with pytest.raises(ValueError, match="is not an HVRLocator model, it lacks"):
        hvrlocator.load_rf_model(str(path))


def test_npz_with_another_format_version_is_rejected(tmp_path, model_loadable):
    model = dict(hvrlocator.load_rf_model(str(RF_MODEL)))
    model['format_version'] = np.int64(99)
    path = tmp_path / "v99.npz"
    np.savez(path, **model)
    with pytest.raises(ValueError, match="format version 99"):
        hvrlocator.load_rf_model(str(path))


def test_npz_trained_on_other_features_is_rejected(tmp_path, model_loadable):
    model = dict(hvrlocator.load_rf_model(str(RF_MODEL)))
    model['feature_columns'] = np.array(['left'] + hvrlocator.FEATURE_COLUMNS[1:])
    path = tmp_path / "columns.npz"
    np.savez(path, **model)
    with pytest.raises(ValueError, match="trained on other features"):
        hvrlocator.load_rf_model(str(path))


def test_models_are_read_once(model_loadable):
    """load_rf_model is cached: repeated samples must not re-read the file."""
    first = hvrlocator.load_rf_model(str(RF_MODEL))
    second = hvrlocator.load_rf_model(str(RF_MODEL))
    assert first is second


def test_the_shipped_model_needs_no_scikit_learn(tmp_path):
    """A run must work with sklearn and joblib unimportable."""
    import os
    import subprocess
    import sys

    (tmp_path / "block_sklearn.py").write_text(
        "import sys\n"
        "\n"
        "\n"
        "class _Blocker:\n"
        "    def find_spec(self, name, path=None, target=None):\n"
        "        if name.split('.')[0] in ('sklearn', 'joblib'):\n"
        "            raise ImportError(f'{name} is blocked by the test')\n"
        "\n"
        "\n"
        "sys.meta_path.insert(0, _Blocker())\n"
    )
    script = tmp_path / "use_model.py"
    script.write_text(
        "import block_sklearn  # noqa: F401  (must be imported first)\n"
        "import hvrlocator\n"
        "model = hvrlocator.load_rf_model(hvrlocator.DEFAULT_MODEL_PATH)\n"
        "print('PROBA', round(hvrlocator.predict_rf_proba(model, [5, 6, 6, 0.45, 5, 7, 5, 6] * 2), 6))\n"
    )
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(tmp_path), str(REPO_ROOT)]))
    result = subprocess.run(
        [sys.executable, str(script)], capture_output=True, text=True, env=env, timeout=120
    )
    assert result.returncode == 0, result.stderr
    assert "PROBA" in result.stdout
