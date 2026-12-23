# Replay the SAR experiments

Can radar scores pick a known underground route out of nearby alternatives? Run the comparisons, inspect the failures and rotate the measured score fields alongside approximate reference cells.

[Results and limitations](../../research/sar-replay.md) · [Data dictionary](../../data/sar-replay/) · [Earlier pilot](../../research/radar-pilot.md)

## Run locally

From the root of a checkout, use Python 3.12. No satellite credentials or external data downloads are needed. Once NumPy and SciPy are installed, the analysis and viewer work offline.

```sh
cd solutions/sar-replay
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests
mkdir -p scratch
python -m sar_replay --refit --json scratch/report.json --viewer scratch/explorer.html
```

Open **scratch/explorer.html** in a browser. Pick a field, rotate with the mouse or arrow keys and switch the gold reference cells off and on. For the full fits, compare high and low scores at the same cutoff, then check individual days. The vertical axis shows model settings. Reading it as excavated depth would require independent calibration.

The command checks the [manifest](../../data/manifest.csv), reproduces both pilot tables and verifies 4,284 stored decisions. Expect 3 outright wins on 9 held-out lines and 1 on 7 open-ground lines for the selected method. The JSON includes the losing alternatives, shifts, individual dates, injection tests and both tails. The validation criterion is recorded as `selection.passed = false`. That is an experimental outcome. A failed software check raises an error.

For a faster pass, run `python -m sar_replay`. This scores stored fields. Adding `--refit` also recomputes the reference moving-window scores and all eight full-fit grids from tracked offsets, with absolute tolerance 1e-7 and an exact reference support check. The summaries use the archived precision after the check. Other experiments begin at the saved intermediate step listed in the data dictionary. The package cannot independently recover scene registration, raw-image tracking, labels or injection generation from these files.

An optional browser check exercises the exported file at desktop and mobile widths. With Node.js, Playwright 1.62.1 and its Chromium installed, run `node tests/browser.cjs scratch/explorer.html`.

## Where to work

| Question | Modules under [sar_replay](sar_replay/) |
|---|---|
| How were offsets measured? | `tracking.py` contains the sub-aperture and subpixel routines. `bursts.py` covers the separate TOPS preprocessing experiments. Synthetic tests exercise both. The replay starts downstream of these steps. |
| What counts as a hit? | `p10.py` implements the moving-window wave fit, ellipse screening, consecutive-station filtering and decision rule. `windows.py` implements the small classifier and candidate rankings. |
| Do scores transfer? | `doppler.py` computes harmonic fits and alternating-block prediction gain. `repeat.py` compares dates and scores synthetic perturbations. |
| Does a shape align? | `sampling.py`, `alignment.py` and `contrast.py` check interpolation, alternate placements and both score tails. |
| How is the evidence assembled? | `experiment.py` handles all comparisons. `viewer.py` embeds numerical arrays in the HTML and JavaScript viewer. |

Use the [tests](tests/) to check new implementations against fixed measurements. The published answers make these cases development material for future work. Reserve new sites and acquisitions before making claims about generalization.

## Credit

Matt Warren, with AI assistance for code, tests and documentation. Software follows the [project MIT license](../../LICENSE). The P10 implementation adapts [Pietro Canini's open method](https://github.com/pietro3d/giza-sar-open-check/tree/c65f934a10ac0788edc089f82c8e1d5cbc915248). Keep the [upstream MIT notice](CANINI-LICENSE.txt). See the [data credits](../../data/sar-replay/README.md#sources-and-assumptions) for ICEYE, OpenStreetMap, survey sources and licenses.
