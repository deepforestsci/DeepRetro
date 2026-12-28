"""Compare canonical reactant multisets without losing repeated components."""

from collections import Counter
from typing import Iterable

import pandas as pd
from rdkit import Chem


def get_results_in_file(file: dict) -> tuple[list[str], list[str], list[str]]:
    """Read the first reaction, treating a missing route as an empty prediction."""
    if not file["steps"]:
        return [], [], []
    step = file["steps"][0]
    return (
        [r["smiles"] for r in step["reactants"]],
        [r["smiles"] for r in step["reagents"]],
        [p["smiles"] for p in step["products"]],
    )


def _components(smiles: str) -> Counter[str]:
    return Counter(Chem.CanonSmiles(s) for s in smiles.split(".") if s.strip())


def all_correct(input: str, output: str) -> bool:
    """Require an exact nonempty match, allowing components in any order."""
    expected = _components(input)
    return bool(expected) and expected == _components(output)


def any_correct(input: str, output: str) -> bool:
    """Check whether the prediction contains at least one reference reactant."""
    return bool(_components(input) & _components(output))


def _score(
    frame: pd.DataFrame, references: Iterable[str], predictions: Iterable[str]
) -> tuple[float, float, pd.DataFrame]:
    exact, partial, missed, extra = [], [], [], []
    for reference, prediction in zip(references, predictions):
        expected = _components(reference)
        predicted = _components(prediction)
        exact.append(bool(expected) and expected == predicted)
        partial.append(bool(expected & predicted))
        missed.append(list((expected - predicted).elements()))
        extra.append(list((predicted - expected).elements()))
    frame["all_correct"], frame["any_correct"] = exact, partial
    frame["missed"], frame["not_common"] = missed, extra
    return 100 * frame.all_correct.mean(), 100 * frame.any_correct.mean(), frame


def new_eval(df_results: pd.DataFrame) -> tuple[float, float, pd.DataFrame]:
    """Score dot-separated reference and predicted strings in input and output."""
    return _score(df_results, df_results.input, df_results.output.fillna(""))


def actual_eval(df_results: pd.DataFrame) -> tuple[float, float, pd.DataFrame]:
    """Score predicted reactant lists against dot-separated reference outputs."""
    predictions = df_results.reactants.str.join(".").fillna("")
    return _score(df_results, df_results.output, predictions)


def get_dataset(path: str, canonicalize: bool = True) -> pd.DataFrame:
    df = pd.read_csv(path)
    if canonicalize:
        df["input"] = df["input"].apply(Chem.CanonSmiles)
    return df


def get_results_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


def merge_results(df: pd.DataFrame, results_df: pd.DataFrame) -> pd.DataFrame:
    return df.merge(results_df, on="input", how="left")
