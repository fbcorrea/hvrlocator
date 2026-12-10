"""Tests for the Random Forest model selection (``--model`` / ``--no-model``).

The model shipped with HVRLocator is the default for the ``sra`` and ``fastq``
modes; ``--no-model`` switches primer prediction off and ``-m/--model`` picks
another file. A model that cannot be loaded must not stop the run.
"""

import os

import hvrlocator
from conftest import RF_MODEL


def test_shipped_model_is_found_next_to_the_module():
    assert hvrlocator.DEFAULT_MODEL_PATH is not None
    assert os.path.samefile(hvrlocator.DEFAULT_MODEL_PATH, RF_MODEL)


def test_shipped_model_is_the_default(capsys, model_loadable):
    assert hvrlocator.resolve_model_path() == hvrlocator.DEFAULT_MODEL_PATH
    assert capsys.readouterr().out == ""


def test_no_model_switches_prediction_off(capsys):
    assert hvrlocator.resolve_model_path(no_model=True) is None
    assert "disabled" in capsys.readouterr().out


def test_explicit_model_wins_over_the_default(tmp_path):
    custom = tmp_path / "custom_model.npz"
    custom.write_bytes(RF_MODEL.read_bytes())
    assert hvrlocator.resolve_model_path(model=str(custom)) == str(custom)


def test_unloadable_explicit_model_is_reported_once(capsys, tmp_path):
    """A model given with -m that cannot be read disables prediction, once."""
    broken = tmp_path / "broken.npz"
    broken.write_bytes(b"not an npz either")
    assert hvrlocator.resolve_model_path(model=str(broken)) is None
    out = capsys.readouterr().out
    assert out.count("cannot be loaded") == 1
    assert "broken.npz" in out


def test_default_is_not_used_by_modes_without_quality_scores():
    """fasta mode passes use_default=False, so no model is loaded."""
    assert hvrlocator.resolve_model_path(use_default=False) is None


def test_missing_shipped_model_skips_prediction(capsys, monkeypatch):
    monkeypatch.setattr(hvrlocator, "DEFAULT_MODEL_PATH", None)
    assert hvrlocator.resolve_model_path() is None
    assert "was not found" in capsys.readouterr().out


def test_unloadable_model_is_reported_once(capsys, monkeypatch, tmp_path):
    broken = tmp_path / "broken.npz"
    broken.write_bytes(b"not an npz")
    monkeypatch.setattr(hvrlocator, "DEFAULT_MODEL_PATH", str(broken))

    assert hvrlocator.resolve_model_path() is None
    out = capsys.readouterr().out
    assert "cannot be loaded" in out
    assert "--no-model" in out
