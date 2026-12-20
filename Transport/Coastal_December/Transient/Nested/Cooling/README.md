# Surface cooling and valley winds

Can a local calculation driven by regional weather recognise calm near the valley floor? We keep the weather and geometry fixed and run three matched cases on the 250 m grid. In the first, the air responds to temperature differences. In the second, the same heat moves through the domain without affecting momentum. In the third we keep buoyancy and remove the imposed surface heat flux. These comparisons separate two mechanisms within a simplified dry model.

The [experiment](DESIGN.md), [solver checks](SOLVER.md), [evaluation rules](EVALUATION.md), [numerical specification](NUMERICS.md), [scoring procedure](SCORING.md) and [original coastal controls](COASTAL.md) accompany the source. **This experiment closed at the methods stage.** The nine-run comparison was not completed. The archive contains the method, inputs and numerical controls. No partial thermal scores were used in the published wind or plume results. The commands below document how to reproduce the experiment from its inputs.

[Observed winds](data/masts.json) · [Weather receipts](data/forcing.json) · [Temperature check on the driver](../../Continuous/Thermometry/) · [Parent mesh](../)

## Check the inputs and comparisons

The meteorological station values enter the evaluation. The flow solver receives only the sampling locations. The test scripts below use small manufactured examples. A hydrostatic equilibrium and time-step tests are documented separately in [the solver record](SOLVER.md).

```sh
python3 -B -S scripts/test_evaluation.py
python3 -B -S scripts/test_score_experiment.py
python3 -B -S scripts/test_coastal_controls.py
```

## Run the experiment

Use the Python dependencies of the [nested mesh calculation](../) and an OpenFOAM v2512 shell. The portable solver uses C++ without an extra numerical library. Optional BLAS acceleration is controlled by COOLING_FLAGS and COOLING_LIBS. Build in a writable checkout and put the resulting user application directory on PATH.

Set PROJECT to the repository root, REFERENCE to the prepared native coastal reference, STUDY to the [nested study](../) including grid C, WORK to a new scratch directory, REGIONAL to the [continuous weather cache](../../Continuous/) and LATER to the additional December weather cache. Keep original downloads outside the repository. Add `--fetch` to the weather check if later files are missing. The driver requires the archived grid and weather to agree.

```sh
set -e
(cd solver && wmake)
python3 scripts/episodes.py "$PROJECT" "$REGIONAL" "$LATER"
python3 scripts/mast_data.py "$PROJECT"
for episode in first second later
do
  for arm in active passive insulated
  do
    python3 scripts/evolve_cases.py "$PROJECT" "$REFERENCE" "$STUDY" "$WORK" "$REGIONAL" "$LATER" \
      --episode "$episode" --arm "$arm" --step 20 --correctors 2 --passes 1
  done
done
python3 scripts/score_experiment.py --progress "$WORK/progress" --project "$PROJECT" \
  --reference "$REFERENCE" --study "$STUDY" --regional "$REGIONAL" --later "$LATER" --write
python3 -B -S scripts/score_experiment.py
python3 -B -S scripts/coastal_controls.py --write
python3 -B -S scripts/coastal_controls.py
```

The driver restarts at a completed hour only if its input manifest and saved state match. It also integrates selected hours a second time with half the time step. A reproduced station table is a numerical check. Comparison against independently observed calm hours is a separate test.
