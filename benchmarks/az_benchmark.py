"""Run both AZ models on a slice of a target CSV from the repository root."""

import argparse
import json
import logging
from pathlib import Path

import pandas as pd


def main() -> None:
    """Write one JSON file per model and original CSV row number."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int)
    parser.add_argument(
        "--output", type=Path, default=Path("results/benchmarking/AZ_paper")
    )
    args = parser.parse_args()

    from src.utils.az import run_az
    from src.utils.job_context import logger
    from src.utils.parse import format_output

    logger.set(logging.getLogger(__name__))
    targets = pd.read_csv(args.csv)["input"].iloc[args.start : args.stop]
    for model in ("Pistachio_100+", "USPTO"):
        directory = args.output / model
        directory.mkdir(parents=True, exist_ok=True)
        for index, smiles in targets.items():
            _, routes = run_az(smiles=smiles, az_model=model)
            result = format_output(routes[0]) if routes else {"steps": []}
            (directory / f"{index}.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
