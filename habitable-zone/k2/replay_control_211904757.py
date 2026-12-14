"""Replay the control experiment without replacing frozen calibration inputs."""
import gzip
import io
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import cadence_211904757 as survey
from export_211904757 import freeze, digest


def read(path):
    if path.suffix == ".gz":
        return pd.read_csv(io.BytesIO(gzip.decompress(path.read_bytes())))
    return pd.read_csv(path)


def main():
    freeze()
    original = survey.OUT
    with TemporaryDirectory() as raw:
        survey.OUT = Path(raw)
        survey.survey()
        for name in ("window_performance.csv", "window_controls.csv.gz", "noise_model.csv"):
            reference, fresh = original / name, survey.OUT / name
            exact = digest(reference) == digest(fresh)
            if not exact:
                # Platform-dependent floating point and compression can change
                # hashes. Never overwrite the registered digest or source file.
                pd.testing.assert_frame_equal(read(reference), read(fresh), check_exact=False,
                                              atol=1.e-5, rtol=1.e-7)
            print(name, "exact" if exact else "within declared rounding", digest(fresh))


if __name__ == "__main__":
    main()
