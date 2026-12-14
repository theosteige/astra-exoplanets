# Reproduce the EPIC 211904757 candidate

Run from the habitable-zone directory in an isolated Python 3.12 environment.

```sh
uv venv --python 3.12
uv pip install -r reports/epic211904757/sources/requirements.txt
.venv/bin/python -B src/epic211_endtoend.py --record my_run.json
```

Use an unused path for the record. Allow several GB of temporary storage and access to MAST. The script rebuilds the K2 discovery selection, protected-campaign recovery and pixel diagnostics from archive data, verifies the four derived series and compares the resulting candidate files byte for byte. It then replays the physical fit, host and follow-up diagnostics from 36 preserved supporting inputs, requiring the expected hashes. The output includes the names and digests. The reference run is in [verified.json](verified.json).

Use `--audit` to check custody and tabulated recovery offline without rerunning the photometry. Use `--fresh-followup` to request live copies of supporting data. Public services can change their responses and even a formatting change may break exact matching. The frozen run preserves the original observations and query results. A hash verifies byte identity. It cannot establish that a transit occurred on a particular component of an unresolved system.

These checks reproduce the evidence for a **candidate**. See [the validation assessment](../validation/INTERPRETATION.md) for separate false-positive experiments, including the failed sensitivity tests. This script does not rerun the complete survey or the supplemental population and TRICERATOPS experiments.

