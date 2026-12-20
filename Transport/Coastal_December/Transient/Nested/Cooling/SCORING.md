# Release checks and score reproduction

The [design](DESIGN.md), [solver choices](SOLVER.md) and [wind evaluation](EVALUATION.md) fix this comparison. The exporter accepts the complete set of three episodes and three integrations per episode. The fourth series is the unmodified WRF comparison shared by the three arms. The historical pressure-constrained chains are a separate analysis.

## Reproduce the scores

From the Cooling directory, with Python 3.11 or newer, run the following command after the completed set is available.

```sh
python3 -B -S scripts/score_experiment.py
```

This uses only the Python standard library, [score_experiment.py](scripts/score_experiment.py), [evaluation.py](scripts/evaluation.py), the JSON inputs and results in `data/`, and the [earlier WRF receipts](../../Continuous/data/atmosphere.json). Preserve the relative directory structure. It runs offline and writes nothing. It checks the source identities, clocks, site sample geometry, budgets, state links and paired refinements, rebuilds every comparison and checks the recorded aggregates. Digests and counts must agree exactly. Calculated floating-point quantities allow absolute or relative differences up to 10⁻¹².

The nine files under `data/runs/` preserve the complete hourly ledgers in the format of the [driver](scripts/evolve_cases.py). Each file has a `setup` and an ordered `rows` list, including spin-up. A row contains the four station samples, the WRF comparison, background conditions at both endpoints, numerical diagnostics and end-of-hour profiles. The seventh and nineteenth rows also contain an independent 10 s integration. Only the 20 s results advance the main sequence.

The file `data/evaluation.json` contains three sections.

- `episodes` contains the output of the fixed evaluation function. For the primary contrast use `episodes["later"]["stations"]["1043"]["all"]["active_minus_passive"]`. Bergalli appears in `point_stations`. Inspect the separate night blocks and clock offsets before interpreting changes.
- `numerics` contains per-episode, per-arm extrema and thermal integrals over **all** integration hours. Each `refinements` entry contains changes in mean speed and potential temperature, calculated as 10 s minus 20 s, and Euclidean differences of the two vector estimates. The fine step never replaces a primary hour.
- `provenance` records SHA-256 identities for the observation and weather files, numerical controls, complete ledgers, locked evaluation code and solver source manifest. The manifest digest uses the [driver's sorted JSON representation](scripts/evolve_cases.py).

## Create the initial release from completed integrations

Use the original numerical environment and the same paths supplied to `evolve_cases.py`. The source check uses the native mesh, stored WRF crops and final binary checkpoints. It neither launches the flow solver nor fetches data. The local progress directory must contain all nine completed runs with no active writer.

```sh
python3 -B scripts/score_experiment.py \
  --progress "$WORK/progress" --project "$PROJECT" \
  --reference "$REFERENCE" --study "$STUDY" \
  --regional "$REGIONAL" --later "$LATER" --write
```

Omit `--write` for the same source checks without creating files. With `--write`, the exporter checks all inputs before writing, refuses conflicting files, saves the evaluation last and verifies the public replay. It provides no option to choose hours, sites, arms or clock offsets.

The source check reassembles the forcing byte stream from the registered mesh, receptor addresses, relaxation and drag rates and the two archived weather endpoints of every hour. It checks the WRF station samples by remapping the archived data and separately reproduces the one-second quadrature. Each final binary checkpoint is checked against its size and digest. Its surface wind samples and vertical diagnostics must agree with the ledger.

The driver retains only the latest binary state of each run. Earlier states are linked by their digests, continuity of endpoint winds and the initial state of each refinement. The public JSON release supports auditing these links and recalculating the station scores. An independent check of every intermediate volume or every time step requires rerunning the integrations. A successful replay establishes numerical consistency only.

## Synthetic checks

```sh
python3 -B -S -m unittest discover -s scripts -p 'test_score_experiment.py'
python3 -B -S -m unittest discover -s scripts -p 'test_evaluation.py'
```

The [export tests](scripts/test_score_experiment.py) create and remove a temporary synthetic directory. They exercise incomplete, changed, locked and conflicting runs, a substitute forcing stream, checkpoint identity, all paired refinements and public score replay. They never open a live progress directory.
