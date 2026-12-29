# Same samples, different area

**Simulated surfaces only. Geometric area only.** A fit told that nothing is finer than a given wave can pass its own checks and still be wrong: on 64 blinded surfaces with one ripple above the limit, it resolved all 64 and every area was 12.3% to 12.8% too small.

![Error of the reported area for seven blinded conditions, with the condition's scans and with one more scan](figures/errors.svg)

In five conditions whose surface waves lie inside the limit, 320 of 320 resolved areas were within 2%, the worst 0.41% off; one of them had noise correlated along scan lines, which the test does not model. These surfaces were built from the model the fit assumes, periodic sums of waves inside the limit, so the count does not show that a limit holds for other surfaces. One condition with a steep tail above the limit was refused 64 of 64 times, although the refused values were within 0.3%. An extra, denser scan turned the 64 false values into 64 refusals, not into correct areas. No independently characterized physical surface was available, so no statement about a measured surface follows.

[Article](article.md) · [Shift or refine the scan](demo/index.html) (open the file in a browser) · [Design of the blinded test](BLIND.md) · [Results](blind/results.json)

```sh
python blind.py && python verify.py && python followup.py
python figures.py && python demo_page.py
```

## The pair and the recoverability test

Can two surfaces give a height scan exactly the same numbers and still have different areas?

![Top: the samples of two waves lie on each other. Below, the two waves drawn separately on the same axes: a slow one with an 8 μm period and a fast one with 18 cycles over the same 16 μm. The area is 1.019 or 1.944 times the footprint.](alias/pair.svg)

Yes. Two simulated waves of 250 nm RMS height, 0.125 and 1.125 cycles/μm, agree in all 17 samples taken every 1 μm to within 10⁻¹² μm. One has 1.019 times the area of its footprint, the other 1.944. No processing of those samples can tell which was scanned. Fourier interpolation gives 1.019 for both, straight lines 1.018.

**[Open the interactive pair](alias/index.html)** in a browser. It needs no server or network.

### When can the area be recovered?

Only with something the samples do not contain: a highest spatial frequency of the surface. Given one, the test in [the protocol](ALIAS.md) fits every wave up to it and refuses when the scans are too coarse, when the samples contradict the limit, or when noise would add more than 1% of area. It was run on 192 random surfaces of 250 nm RMS height not used to build it, 48 in each of four bands up to 0.875 cycles/μm, with point, averaged and blurred samples, three kinds of scan and noise up to 80 nm.

| Simulations | Resolved | Within 2% of the true area | False resolutions |
|---|---:|---:|---:|
| The assumed limit covers the surface | 12,772 of 21,600 | 12,771 | 1 |
| The surface breaks the assumed limit | 0 of 12,960 | none | 0 |

The pass rule, at least 95% of resolved values within 2% in every setting that covers the surface, was met in 267 of 267 settings that resolved anything. The lowest was 47 of 48. This is a rule on counts: with 48 surfaces per setting, even 48 of 48 leaves a lower 95% limit of 92.6%. One setting that passed resolved only 4 of its 48. The worst resolved error was 2.2%, a pixel average with 80 nm noise.

| Assumed limit (cycles/μm) | One scan every 1 μm | plus 0.5 μm scan | plus a 1 μm scan shifted 0.25 μm |
|---|---|---|---|
| 0.25 | 720 of 720 | 720 of 720 | 720 of 720 |
| 0.4375 | 1,440 of 1,440 | 1,440 of 1,440 | 1,440 of 1,440 |
| 0.5625 | never: too coarse | 2,160 of 2,160 | 1,828 of 2,160 |
| 0.875 | never: too coarse | 2,304 of 2,880 | never: too coarse |

Counts are resolved simulations among surfaces inside the limit.

- **The assumption carries the result, and nothing checks it in the worst case.** The fast wave of the pair, analyzed as if nothing were above 0.25 cycles/μm, is reported as 1.019 while its area is 1.944. It leaves no residual. A second scan is no protection: with an assumed limit of 0.875 cycles/μm and the 0.5 μm scan added, the same wave is reported as 1.649. The 0 false resolutions among random surfaces that break their limit do not protect against this.
- **A second scan separates this pair and does not end the ambiguity.** At 0.5 μm the two waves differ by up to 674 nm, but a wave of 1.875 cycles/μm still copies the slow one, with area 2.904. Shifting a 1 μm scan by 0.25 μm leaves 3.875 cycles/μm, area 5.629.
- **Turning the pair against the grid** by 30° or 45° makes its samples differ. Another pair coincides instead: wave vectors (3/16, 4/16) and (19/16, 4/16) cycles/μm have areas 1.111 and 2.053.
- **Averaging and blur** change the samples of the two waves differently. A fast wave of 2,250 nm RMS (pixel) or 470 nm RMS (160 nm blur) still copies the slow wave on one scan. Pixel averages read as points resolved values up to 7.9% wrong.
- **Interpolation without a test** of the same 1 μm scan is within 2% for all surfaces up to 0.4375 cycles/μm, 29 of 48 up to 0.5625 and 0 of 48 up to 0.875.
- **A vanishing scan is not rescaled.** A wave of 1 cycle/μm sampled every 1 μm at its zeros looks flat. Its true height stays 250 nm and its area 1.794.

Limits. All surfaces are simulated, periodic on 16 μm, with a flat spectrum and a hard upper limit, which real surfaces do not have. Noise is independent from sample to sample, and its size, the blur and the pixel width are taken as known. There is no drift, tip shape or position error. 2% of area is as much as the whole texture of the slow wave adds. The area is geometric: it says nothing about electrical access.

[Protocol](ALIAS.md) · [Method](methods.md) · [All results](alias/results.json) · [Each surface](alias/surfaces.csv) · [Each scan](alias/scans.csv)

## Run it

Python 3.14 on Linux. Only the published view also needs Node 24.

```sh
python3.14 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -q     # 74 tests, about 1 minute
python alias.py           # alias/, about 9 minutes on shared low-power cores, resumes
python phase.py           # everything in phase/, about 15 s
python texture.py         # published tables and bundle, under 1 s
node render.cjs           # published view
```

To get the three ratios of the figure, or any other starting point, change the phase:

```sh
python -c "
from texture import *
for degrees in (0, 45, 90):
    print(degrees, metrics(wave(16, 8, phase=np.radians(degrees)))['ratio'])"
```

`wave(16, 8)` puts 16 cells across the 16 μm footprint and 8 periods of the wave.

## Earlier: where does the scan start?

How much of a surface's area can a height scan miss only because of where its first sample falls?

![One simulated wave sampled at the same pitch from three starting points. The scan reports 1.000, 1.118 or 1.225 times the footprint. Below, the range over all starting points for every pitch is widest at 1 μm, two samples per period.](phase/starts.svg)

At two samples per period, between 13% and all of the extra area that the texture adds. A wave with a 2 μm period and 250 nm RMS height has 1.260 times the area of its footprint. Sample it every 1 μm. Start at a zero crossing and the surface looks flat, 1.000. Start 500 nm further on and the scan reports 1.225. The surface did not change.

**[Open the interactive experiment](phase/index.html)** in a browser. It needs no server or network. Move the starting point and the pitch and watch the reported area change while the surface stays put.

Every surface here is simulated.

### What the scans show

2 μm wave, all starting points along one period equally likely. The true ratio is 1.2596.

| Pitch | Samples per period | Least | Mean | Greatest | Mean area missed |
|---:|---:|---:|---:|---:|---:|
| 2000 nm | 1 | 1.0000 | 1.0000 | 1.0000 | 66.45 μm² |
| 1000 nm | 2 | 1.0000 | 1.1152 | 1.2247 | 36.95 μm² |
| 888.9 nm | 2.25 | 1.1392 | 1.1392 | 1.1392 | 30.82 μm² |
| 500 nm | 4 | 1.2071 | 1.2160 | 1.2247 | 11.15 μm² |
| 250 nm | 8 | 1.2480 | 1.2482 | 1.2483 | 2.92 μm² |
| 31.25 nm | 64 | 1.2594 | 1.2594 | 1.2594 | 0.05 μm² |

- **The ranking of two surfaces can flip.** An 8 μm wave of equal RMS height has less area, 1.019. At 1 μm pitch, about 17% of independent starting points give the 2 μm wave the smaller area. At 2 μm pitch all of them do.
- **Little scatter does not mean little error.** At 888.9 nm, 18 samples cover exactly 8 periods and spread evenly over the wave. Every start gives nearly the same answer, and it still misses almost half of the extra area.
- **Interpolating afterwards helps only if the samples were dense enough.** When the scan holds a whole number of periods, smooth Fourier interpolation recovers the true ratio within 0.0006 at every pitch tested above two samples per period. With a 2.1 μm period, which does not close on 16 μm, it is wrong by up to 0.089 at 31.25 nm pitch, where straight lines stay within 0.004. At two samples or fewer it draws a smooth but wrong surface. Joining the samples by straight lines changes nothing.
- **Averaging before sampling does not restore area.** Averaging over one pitch cuts the range at 1 μm pitch by more than half, from 0.225 to 0.097. The mean falls too, from 1.115 to 1.049.
- **Matching the RMS of two scans hides the problem.** The surface always has 250 nm RMS, the scan anything from 0 to 354 nm. Rescale each scan to 250 nm and 718 of 720 starts at 1 μm pitch agree on 1.118, which is wrong. The other two are flat and cannot be rescaled.

**The shape of the wave matters.** The table above is for a sine. Range over all starts for other profiles with the same period and RMS height:

| Pitch | Sine | Triangle | Groove, edges a tenth of the period |
|---:|---:|---:|---:|
| 1000 nm | 0.225 | 0.323 | 0.135 |
| 500 nm | 0.018 | 0.161 | 0.099 |
| 250 nm | 0.0003 | 0.081 | 0.109 |
| 125 nm | below 0.0001 | 0.040 | 0.041 |

Corners keep the starting point important long after a sine has settled.

**Rotating the scan** can remove the scatter, but not reliably. For a 1.6 μm wave at 800 nm pitch the range is 0.335 along the grid, 0.270 at 1°, 0.123 at 2°, 0.021 at 10° and below 0.0001 at 53°. At 45° with a pitch of 1131 nm, two samples per period along both axes, the full 0.335 returns. Rotated scans also depend on how each cell is cut into triangles, by 0.0065 at 800 nm and 53° and by 0.015 at 533 nm.

**Random surfaces.** Each of 48 random maps per texture was refined while staying the same surface. The published mean of 1.3701 for the rougher texture is 0.0096 below its value without a mesh, 1.3798. For the smoother one the difference is 0.0001. At 1 μm pitch, moving the start on one rough map (SD 0.0088) matters as much as drawing a new map and scanning it once (0.0083). Averaged over 64 starts, the maps differ by only 0.0016. At 500 nm the values are 0.0036, 0.0063 and 0.0057.

### The first study

It compared the two waves at one starting point. Its [view](index.html), [figure](comparison.svg), [numbers](results.json) and [exported ratio](bundle/surface.json) are unchanged.

| Wave | Continuum | Mesh at 31.25 nm | Mesh at 2 μm |
|---|---:|---:|---:|
| 8 μm | 1.019006 | 1.019006 | 1.015505 |
| 2 μm | 1.259565 | 1.259384 | 1.000000 |

### Limits

- For a sine, the large scatter needs a regular pattern and a pitch close to half its period. With a period of 2.1 instead of 2 μm the range on a 16 μm scan falls from 0.225 to 0.064. On a 4 μm scan it is still 0.211.
- Real scans have height noise, and noise adds area. 5 nm of independent noise at every sample leaves the result at 1 μm pitch alone but lifts 1.259 to 1.294 at 31.25 nm, above the true value. A finer pitch is not always better.
- The ranges describe the starting point only. They hold no tip shape, drift or calibration error.
- This is geometric area, the sum of the triangles. It does not tell how much of the surface a liquid reaches. The access slider in the first view is an assumption, not a result, and no impedance follows from any number here.

### Read further

[Protocol, tolerances and deviations](DESIGN.md) · [Geometry and random fields](methods.md) · [All results and checks](phase/results.json) · [Sweep over pitch and start](phase/sweep.csv)

[Ivanovskaya et al. (2019)](https://pubmed.ncbi.nlm.nih.gov/31305526/) characterize roughened platinum electrochemically.
