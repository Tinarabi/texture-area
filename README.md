**Surface metrology** · [Article](article.md) · [PDF](report/article.pdf) · [Figure data](report/data/) · [Download ZIP](https://github.com/Tinarabi/texture-area/archive/refs/heads/main.zip)

# The surface area between scan points

A scan measures heights at discrete points. Two surfaces can agree at every one of those points and still have different areas.

![Error of the area for seven kinds of surface. Six lie near zero, the seventh is about twelve and a half per cent too small and was accepted](report/figures/a06-errors.svg)

> **Try it yourself** · Extract the [ZIP](https://github.com/Tinarabi/texture-area/archive/refs/heads/main.zip) and open `report/experiment.html` in a browser. Compare the heights at the sample points, then look between them. Which slopes disappear from the scan?

[Check the results](#check-the-results) · [Full report](report/report.pdf)

## What the experiment shows

Surface area depends on the slopes between samples.

- On 64 simulated surfaces with a ripple finer than the fit allowed, the fit accepted every scan. **Every area was 12.3% to 12.8% too small.**
- A second scan, finer or shifted, made the same rule refuse all 64. It gave no corrected areas.
- Where no wave was finer than the limit, 320 of 320 resolved areas were within 2%, the worst 0.41% off. These surfaces were built from the waves the fit assumes.
- The rule also refused 64 areas that were within 0.3%.
- Everything is simulated. No surface was scanned.

[![The live experiment: a simulated patch with a cut through the fitted and the true surface](report/figures/experiment.jpg)](report/experiment.html)

**[Play with it](report/experiment.html)** · [read the article](article.md) · [technical report (PDF)](report/report.pdf) · [one-page summary (PDF)](report/summary.pdf) · [slides (PDF)](report/slides.pdf) · [all figures and data](report/README.md)

*Download `experiment.html` and open it. It needs no server and no network.*

## The idea

![Two waves of very different speed cross at every scan point. One has nearly twice the area of its footprint](report/figures/a03-pair.svg)

A fast wave can make one extra turn between two points and arrive at the same height. A scan cannot tell it from the slow one. A fit has to be told how fine the finest wave may be.

## Why the wrong area passes

![A ripple of 13 cycles and a wave of 3 cycles agree at every scan point](report/figures/a09-fold.svg)

The hidden ripple has 13 cycles where the scan has 16 points. At those points it looks like 3 cycles running the other way. The fit accepts the gentle wave, the mismatch stays below the limit, and the steep slopes are lost.

## Check the results

Use Python 3.13 from the repository root. Install Node.js 24 for the browser calculation tests. Create a separate environment for the [pinned packages](requirements.txt). The interactive experiment runs without Python.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python report/quoted.py --check
python -m unittest -q
```

<details>
<summary>Windows Command Prompt</summary>

```bat
python -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
set OPENBLAS_NUM_THREADS=1
set PYTHONUTF8=1
python report/quoted.py --check
python -m unittest -q
```

</details>

On Windows with Python 3.13, the reported values matched the saved results. **81 of 81 tests passed.**

## Reproduce the analysis

Run these commands in a fresh copy to keep the saved outputs intact.

```sh
python report/figures.py           # all charts
```

`python3 blind.py` repeats the whole test, `verify.py` the second program and `followup.py` the exploratory limits. They write results, so use a copy.

## Repository guide

| Path | Content |
|---|---|
| [`BLIND.md`](BLIND.md), [`blind-settings.json`](blind-settings.json) | the plan and the sealed settings |
| [`alias.py`](alias.py), [`methods.md`](methods.md) | the rule and its derivation |
| `blind/` | saved surfaces, fits and counts |
| `verify.py` | the second program |
| `report/` | documents, figures, tables, live experiment |
| [`NOTES.md`](NOTES.md) | the earlier studies in full |

## Limits

The surfaces are periodic, the positions exact and the tip has no shape. The hidden ripple was built to be missed, so its result says nothing about how often this happens. Geometric area is not the area a liquid reaches.
