"""Canonical order, missing components and stoichiometry in benchmark scores."""

import json
import sys
from pathlib import Path
from unittest.mock import Mock, patch

import pandas as pd
import pytest
from benchmarks.evaluate import (
    actual_eval,
    get_results_in_file,
    new_eval,
    merge_results,
)


def test_incomplete_predictions_never_receive_full_credit() -> None:
    empty, _, _ = get_results_in_file({"steps": []})
    frame = pd.DataFrame(
        {
            "output": ["CCO.O.O"] * 4,
            "reactants": [empty, ["CCO"], ["O", "OCC", "O"], ["CCO", "O"]],
        }
    )
    exact, partial, scores = actual_eval(frame)
    assert (exact, partial) == (25, 75)
    assert scores.missed.iloc[3] == ["O"]
    assert scores.all_correct.tolist() == [False, False, True, False]


def test_csv_scores_allow_reordered_reactants_but_reject_extras() -> None:
    rows = pd.DataFrame({"input": ["CCO.O", "CCO"], "output": ["O.OCC", "CCO.O"]})
    assert new_eval(rows)[:2] == (50, 100)


def test_benchmark_preserves_csv_indices_for_empty_routes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from benchmarks.az_benchmark import main

    csv = tmp_path / "targets.csv"
    csv.write_text("input\nCC\nCCO\nCCC\n")
    args = "--start 1 --stop 2".split()
    monkeypatch.setattr(sys, "argv", ["az", str(csv), *args, "--output", str(tmp_path)])
    az = Mock()
    az.run_az.return_value = False, []
    with patch.dict(sys.modules, {"src.utils.az": az, "src.utils.parse": Mock()}):
        main()
    assert [call.kwargs["smiles"] for call in az.run_az.call_args_list] == [
        "CCO",
        "CCO",
    ]
    assert json.loads((tmp_path / "USPTO/1.json").read_text()) == {"steps": []}
    assert {p.relative_to(tmp_path).as_posix() for p in tmp_path.glob("*/*.json")} == {
        "USPTO/1.json",
        "Pistachio_100+/1.json",
    }


def test_missing_prediction_stays_in_denominator() -> None:
    targets = pd.DataFrame({"input": ["CO", "CC"], "output": ["C.O", "C.C"]})
    results = pd.DataFrame({"input": ["CO"], "reactants": [["O", "C"]]})
    scores = actual_eval(merge_results(targets, results))
    assert scores[:2] == (50, 50)
