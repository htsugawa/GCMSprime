"""Prepare the simulated truth and invoke the GCMSbenchmark reciprocal scorer."""

import argparse
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def score(results, key):
    validation = results / "scoring"
    validation.mkdir(exist_ok=True)
    truth = np.load(key / "generating.npz")
    spectra = truth["P"]
    spectra.astype("<f8").tofile(validation / "reference.f64")
    reference_ri = 650 + 34 * truth["centers"] * 0.3 / 60
    pd.DataFrame({"id": np.arange(1, len(spectra) + 1), "ri": reference_ri}).to_csv(
        validation / "references.csv", index=False
    )
    occurrences, calibrations = [], []
    for sample in range(len(truth["present"])):
        scan = np.load(key / f"{sample:03d}.npz")
        compounds = scan["id"]
        np.testing.assert_array_equal(np.flatnonzero(truth["present"][sample]), compounds)
        occurrences.append(
            pd.DataFrame(
                {
                    "sample": sample + 1,
                    "id": compounds + 1,
                    "area": truth["areas"][sample, compounds],
                    "acid": truth["acid"][compounds],
                    "apex": scan["time"][scan["apex"]],
                }
            )
        )
        knots = np.rint(np.linspace(1, len(scan["time"]), 101)).astype(int) - 1
        calibrations.append(
            pd.DataFrame(
                {
                    "sample": sample + 1,
                    "time": scan["time"][knots],
                    "ri": 650 + 34 * scan["reference_time"][knots],
                }
            )
        )
    pd.concat(occurrences, ignore_index=True).to_csv(validation / "occurrences.csv", index=False)
    pd.concat(calibrations, ignore_index=True).to_csv(validation / "calibrations.csv", index=False)
    subprocess.run(
        [
            os.environ.get("RSCRIPT", "Rscript"),
            "--vanilla",
            str(Path(__file__).with_name("score.R")),
            str(results),
        ],
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit_directory", type=Path)
    parser.add_argument("scoring_key_directory", type=Path)
    args = parser.parse_args()
    score(args.fit_directory.resolve(), args.scoring_key_directory.resolve())
