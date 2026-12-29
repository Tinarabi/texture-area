# When heights fit and area is wrong

A blinded test of geometric area, on simulated scans of rough surfaces

## Summary

![Drawing of the whole story. A scanner touches a few points of a rough surface, a computer joins them, a reader trusts the area. Below, where this fails, where it holds and what stays open](figures/01-story.svg)

*Figure 1. The whole story.*

A scan records heights at points. The area of a surface depends on the slopes between the points. A computer can fill the gaps with a fitted surface and then ask whether the fit agrees with the scan. This report asks whether that agreement makes the area trustworthy.

Taken alone, it does not. On 64 simulated surfaces with a ripple above the frequency limit that the fit assumed, the fit accepted every scan. **The reported areas were 12.3% to 12.8% too small.** Adding any second scan turned the 64 acceptances into 64 refusals. It gave no corrected areas.

Where the limit was true, the method worked. On surfaces built from the periodic waves the fit assumes, 320 of 320 resolved areas were within 2%, the worst 0.41% off. This checks the calculation for a limit that somebody supplies. It does not show how to find the limit. No physical surface was tested.

## A scene and a trap

Somebody wants to know the area of a rough electrode, because more area usually means more contact. A fine tip visits the surface on a square grid and writes down one height per point. A program fits a smooth surface through the heights and adds up its area.

A careful person checks the fit. The typical distance between fit and scan is as small as the noise of the instrument. Nothing looks strange, so the area goes into the paper.

The trap is in the check. It compares the fit with the scan at the points of the scan. The area lies between them.

## The idea

![Drawing of two threads over the same pins. One loops once between two pins and is long, the other takes the easy way and is short](figures/02-idea.svg)

*Figure 2. The idea. The pins are the scan. Each thread is a surface that agrees with it.*

Lay a folded sheet on a table. Its outline seen from above is the footprint. A coating that follows every fold would have to cover more than the footprint. If the folds run parallel, one cut across them gives the answer: the length along the cut divided by the width it crosses.

For a surface that varies in both directions, each small rectangle of the footprint becomes a tilted patch. Averaging the stretch of all patches gives

$$
G=\frac{1}{L^2}\int_0^L\int_0^L
\sqrt{1+(\partial_x z)^2+(\partial_y z)^2}\,dx\,dy.
$$

Here $G$ is the area divided by the footprint, $L$ the side of the square and $z$ the height at the position $(x,y)$. The two partial derivatives are the slopes along the sides. A level plane has $G=1$. Lifting the whole surface changes nothing.

There are two ways to raise the area. One is higher folds. The other is more folds in the same width. A sine of peak height $A$ and frequency $f$ has a peak slope of $2\pi fA$, so two surfaces with equal spreads of height can have very different areas.

### Two sheets that no scan can tell apart

Take a line of 16 µm and read a height every 1 µm, both ends included. That gives 17 readings. The [plan for this pair](../ALIAS.md) names two waves with the same starting angle and the same root mean square height of 250 nm. The slow one has 0.125 cycles/µm, the fast one 1.125 cycles/µm.

![Two sine waves of very different speed cross at every marked point](figures/03-pair.svg)

*Figure 3. The first half of the line. Black dots mark a scan with a step of 1 µm. Simulated, made for this report. Data: [03-pair.csv](data/03-pair.csv).*

The fast wave makes one complete extra turn in every step. After each step it is back at the height of the slow one. For a scan that starts at $s$ with step $p$,

$$
2\pi(f+m/p)(s+np)+\phi-2\pi ms/p
=2\pi f(s+np)+\phi+2\pi mn.
$$

Here $n$ counts the points, $m$ is any whole number and $\phi$ is the angle of the slow wave at the origin. The two sides differ from the slow wave by whole turns, and a sine does not notice whole turns. A wave that is mistaken for another in this way is called an alias.

With a start at zero the two sets of readings agree within the planned $10^{-12}$ µm. The area ratios are 1.019 and 1.944. Direct integration and an elliptic integral agree on them within the planned $10^{-6}$. Any rule that looks at the readings alone must give both sheets the same area, so it must be wrong for at least one.

## The test

The pair also suggests a way out. Bring one piece of knowledge from outside the scan: the finest wave that the surface can contain. Fit all waves up to that limit. Then ask whether they suffice.

![Flow drawing. A made-up patch gives the true area on one path. On the other it is scanned, fitted and accepted or refused. Only then are the areas compared](figures/04-test.svg)

*Figure 4. How the test works. The fit works without the true area. Refused values are kept for diagnosis.*

### What was fixed

The [plan](../BLIND.md) followed a pilot on other seeds and kept the decision rule of the [earlier study](../ALIAS.md). A separate automated process chose the settings and the seeds. The plan records that the settings stayed sealed until the plan and the rule had been identified by their hashes. The program that turns the settings into surfaces was written after opening them. So the rule was chosen without knowing the examples.

Seven kinds of surface, C1 to C7, used the same list of 64 seeds. A kind counts towards the accuracy claim if it has no added ripple and all its waves lie inside the supplied limit. This is decided from the settings alone.

**What would have refuted the claim.** In each of these kinds at least 95% of the accepted areas had to lie within 2% of the true area. One kind below that would have been enough. A kind without accepted areas gives no result about accuracy. For the other kinds, each accepted area outside 2% counts as a false acceptance.

The error quoted below is $100(\widehat G/G-1)$ in per cent, where $\widehat G$ is the fitted ratio. It is a share of the whole area. The same error is a much larger share of the extra area that the texture adds.

### The seven kinds of surface

Every surface repeats on a square of 16 µm. Each wave has a whole number of cycles along both sides, and these two numbers form its vector. The length of the vector says how fine the wave is, in cycles per footprint. "Generated" is the finest wave on the surface before any added ripple. "Allowed" is the limit that the fit was given.

| Set | Generated | Allowed | Noise (nm) | What is special |
|---|---:|---:|---:|---|
| C1 | 5 | 6 | 2.5 | one coarse grid |
| C2 | 8 | 8 | 7.5 | shifted grid, pixel averages |
| C3 | 12 | 12 | 11 | two unequal grids |
| C4 | 10 | 11 | 37 | pixel averages, strong noise |
| C5 | 15 | 8 | 3.5 | weak waves above the limit |
| C6 | 7 | 9 | 14 | noise shared along lines |
| C7 | 4 | 6 | 1.7 | one steep ripple above the limit |

Noise is the standard deviation of one reading. For each seed the generator draws normal amplitudes for every wave, applies the weights of its kind and scales the sum to the planned height. C7 then receives its ripple, with a root mean square height of 120 nm and a starting angle that depends on the seed.

All kinds begin with a scan of step 1 µm. C2 and C6 add a grid that is shifted along both sides. C3 adds a grid of 23 points per side. C4 and C5 add a scan of step 0.5 µm. In C2 and C4 a reading is the mean height over a square pixel, elsewhere the height at a point. The [settings](../blind-settings.json) hold all weights and offsets.

### The rule that accepts or refuses

![Drawing of three questions: can the scan tell the allowed waves apart, is the mismatch only noise, does the noise add area](figures/05-rule.svg)

*Figure 5. The rule. All three answers must be yes.*

The fit is a least squares problem over all scans of a surface. Its unknowns are one constant and a sine and cosine amplitude for each allowed wave. For pixel averages the columns hold averaged waves.

**Can the scans separate the allowed waves?** There must be at least as many readings as unknowns. The smallest singular value of the matrix must be at least $10^{-6}$ of the largest. Below that, some mixture of waves hardly changes the readings.

**Is the mismatch only noise?** The mismatch is the residual standard error

$$
r=\sqrt{\frac{\sum_i(h_i-\widehat h_i)^2}{N-d}},
$$

with $h_i$ and $\widehat h_i$ the read and fitted heights, $N$ the number of readings and $d$ the number of unknowns. The rule refuses when $r$ is more than 1.5 times the noise plus 1 nm. This is one number for the whole scan. It does not limit a single large deviation.

**Does the noise add area?** Noise makes a flat sheet look rough. The rule carries independent noise through the fit to the slopes, averages the stretch over the resulting spread with 5 nodes per direction, and refuses if the expected gain exceeds 1% of the area. Nothing is subtracted from the estimate.

The fitted slopes are evaluated on 64 points per side. The true area comes from the slopes of all waves at 512 points per side.

## Results

![Errors of the area for seven kinds of surface. Six lie near zero, the seventh near minus twelve and a half per cent](figures/06-errors.svg)

*Figure 6. The main result. All 448 fits of the original scans, 64 in each row, spread vertically so that they can be seen. Circles were accepted, crosses refused. Data: [06-errors.csv](data/06-errors.csv).*

| Set | Accepted | Within 2% | Refused | Worst accepted error |
|---|---:|---:|---:|---:|
| C1 | 64 | 64 | 0 | 0.02% |
| C2 | 64 | 64 | 0 | 0.07% |
| C3 | 64 | 64 | 0 | 0.25% |
| C4 | 64 | 64 | 0 | 0.41% |
| C5 | 0 | 0 | 64 | none |
| C6 | 64 | 64 | 0 | 0.18% |
| C7 | 64 | 0 | 0 | 12.8% |

In the five kinds that count, all 320 areas are within the limit. These surfaces are made of the very waves that the fit assumes. The result shows that the calculation works when its assumption is true.

C6 counts because its waves lie inside the limit, although its noise breaks the noise model: readings on one scan line share an offset. One such pattern says little about others. The third question of the rule never led to a refusal in any run, so this safeguard was not tested here.

C5 and C7 were built to break the limit, and the rule treats them in opposite ways. It refuses all of C5, whose areas are close. It accepts all of C7, whose areas are wrong.

### What 64 of 64 supports

![Score intervals of the five kinds that count. Each reaches from just below 95% to 100%](figures/07-intervals.svg)

*Figure 7. The share of accepted areas within 2%, with a 95% score interval for each kind. Data: [07-intervals.csv](data/07-intervals.csv).*

The plan asked for a count of at least 95%, and the count is perfect. The true rate for new seeds is less certain. With 64 draws the interval starts at 94.34%. A stricter plan that asked for the lower end to pass 95% would have failed.

The interval speaks about the share of good answers. It is no error bar for one surface. The kinds share their seeds and differ in their assumptions, so their counts are not pooled into one rate.

## Why a wrong area passes

![Area error against mismatch for C5 and C7. In C5 the mismatch is large and the error small. In C7 it is the other way round](figures/08-residual.svg)

*Figure 8. The mismatch does not measure the error of the area. Left: C5. Right: C7. The axes differ. Data: [08-residual.csv](data/08-residual.csv).*

### C7: a steep ripple with no alarm

The ripple of C7 has the vector $(13,3)$: 13 cycles along one side of the patch and 3 along the other. The scan has 16 points per side.

![Height along one side of the patch. A wave of 13 cycles and a wave of 3 cycles agree at every scan point](figures/09-fold.svg)

*Figure 9. The ripple along one side, for a starting angle of zero, and the wave that the fit takes it for. Drawn for this report from the settings. Data: [09-fold.csv](data/09-fold.csv).*

![Drawing of a wheel photographed at five points. It turns 13/16 of a turn forwards each time and seems to turn 3/16 backwards](figures/10-wheel.svg)

*Figure 10. The mechanism.*

From one point to the next the ripple advances by 13/16 of a turn. A wave that goes back by 3/16 of a turn arrives at the same angle. The vector $(-3,3)$ lies inside the allowed radius of 6. So the fit has a place to put the ripple, at a gentler slope, and the readings do not object.

The mismatch on the 64 surfaces is 1.4 to 1.8 nm. The rule would refuse above 3.55 nm. Every area is too small by 12.3% to 12.8%.

This case was constructed to be missed. It shows that a miss is possible and that it repeats for every seed. It does not say how often a real material has such a ripple.

### C5: a small loss with an alarm

The surfaces of C5 have waves up to 15 cycles and the fit stops at 8. The waves above the limit are weak. They hold at most 0.49% of the squared amplitude. The finer of the two scans sees them. The mismatch is 7 to 20 nm, the limit 6.25 nm, and every fit is refused.

The refused areas would have been close. The largest error is 0.253%. Whether the refusal was needless depends on the use. The surfaces add only 0.7 to 2.2% to the footprint, so for somebody who studies the added area the loss is not small. The rule judges the heights, and the heights were wrong.

## A second scan

The plan also named second scans. Each is added to the original set alone: half the step, a quarter of the step, or the original step shifted by a quarter along both sides.

![Mismatch of the 64 surfaces of C7 for four sets of scans. It lies below the line for the original scan and far above it for the others](figures/11-scans.svg)

*Figure 11. The same 64 surfaces of C7 with each set of scans. The vertical scale is logarithmic. Data: [11-scans.csv](data/11-scans.csv).*

At the new points the ripple and its slow double no longer agree. No single surface inside the limit passes through both scans. All 64 surfaces of C7 are refused with each of the three additions. C5 stays refused with each addition that applies to it.

### What can still hide

For each set of scans the study searched all whole-number vectors above the limit and up to 40 cycles per footprint. A vector counts as hidden if, at some starting angle, the wave leaves less than $10^{-6}$ of its size after the fit has done its best. The search takes the smallest eigenvalue of the two residual columns of that wave.

![Four maps of hidden waves. The original scan leaves large round patches, the finest second scan leaves two dots](figures/12-hidden.svg)

*Figure 12. Every orange dot is a wave that could hide in the scans of C1. Opposite directions count once. The titles give the number. C7 has the same scans and the same limit. Data: [12-hidden.csv](data/12-hidden.csv).*

The original scan leaves 1126 hidden waves. Its half step leaves 240, the shifted grid 132 and the quarter step 2. In C2 the shifted addition removes none of the 428. In C3 it leaves none, within the searched range. What a second scan buys depends on the scans that are already there.

The maps count what could hide. They do not say what a surface contains.

### An alarm is no repair

![Drawing in three steps. One scan: accepted and wrong. A second scan: refused, no area. A finer limit: accepted and right, but the limit was chosen with the answer in hand](figures/13-second-scan.svg)

*Figure 13. What a second scan does, and what it leaves to the user.*

After the results were known, an [exploratory run](../blind/followup.json) raised the limit so that it covered every wave that is present.

![Largest area error of C7 for five combinations of limit and scans](figures/14-wider.svg)

*Figure 14. C7 with the planned limit of 6 and with a limit of 14 that was chosen afterwards. Only the first row was planned. Data: [14-wider.csv](data/14-wider.csv), which also holds C5.*

With a limit of 14 the original scan cannot separate the allowed waves, and all 64 surfaces are refused. The shifted grid does not help. With points in between, all 64 areas are within the limit, the worst 0.029% off for the half step and 0.012% for the quarter step. In C5 a limit of 15 is enough with the original scans, with a worst error of 0.014%.

So the readings can carry the answer. The right limit came from looking at the surfaces, and an instrument has no such view.

## Checks

### Area by triangles

The true areas come from slopes. As a check, the exact heights on a mesh of 512 cells per side were joined by flat triangles, cut along one diagonal and then along the other.

![Difference between triangle areas and slope areas against the area ratio](figures/15-mesh.svg)

*Figure 15. Triangles against slopes for all 448 surfaces. The two sets of marks nearly coincide. Data: [15-mesh.csv](data/15-mesh.csv).*

The largest difference is 0.026%. The loss in C7 is no fault of the integration. Both routes use the same simulated surface, so their agreement says nothing about a real one.

### A second program

A [second program](../verify.py) builds the surfaces from complex amplitudes, takes the slopes with a discrete transform and solves the fits by orthogonal factorization. It shares the noise draws with the first. The two agree on all 448 decisions and reasons, within $10^{-9}$ on the fitted ratios and $10^{-6}$ on the true ones. This covers the original scans. It does not cover the search for hidden waves or the exploratory run.

### Where the scan starts

An [earlier part of the study](../DESIGN.md) joined the readings by straight lines and moved the first point. The surface is a sine with a period of 2 µm and a height of 250 nm.

![Area found against the number of points per wave, with bars for the range over starting points](figures/16-start.svg)

*Figure 16. Each dot averages 720 starting points, each bar runs from the smallest to the largest value. Simulated. Data: [16-start.csv](data/16-start.csv).*

With one point per wave every reading is the same and the surface looks flat. With two, the area found runs from 1.000 to 1.225, depending on the first point. The true value is 1.260. At some coarse steps the bars are short and the value is still too low. Repeating a scan from another start and finding the same area is then no proof.

## What to do with a scan

![Closing map of the study. A scan cannot tell its own area alone, it can with a true limit, a second scan raises the alarm, and a real tip stays open](figures/17-closing.svg)

*Figure 17. The study on one page.*

Keep the first scan and take a second one at a finer or shifted step. Ask whether one surface within the limit explains both. If the rule refuses, the limit is wrong or the noise is not what was assumed. If it accepts, the limit still needs its own reason: a known process, a sharper tip, another instrument.

Quote the limit together with the area. An area from a scan is a statement about waves down to that length and no finer.

## What this does not show

- Every surface repeats at the edges of the patch, and every wave has a whole number of cycles. Real surfaces do not.
- The positions of the points are known exactly. A real stage drifts.
- A reading is a point or a flat average. A real tip bridges narrow valleys.
- The noise size is known to the rule. In practice it must be found first.
- The target is geometric area. Whether a liquid enters a fold, or how much of a surface is active, depends on more than geometry.

A surface of independently known area, with a limit chosen before the fit, would be the next test. A failure there would refute the use of this rule on real scans.

## Reproduce it

Python with the packages in [requirements.txt](../requirements.txt). From the repository root:

```sh
python3 -m unittest -q              # all tests
python3 report/quoted.py --check    # every quoted number
python3 report/figures.py           # all charts
```

In a copy, because results are overwritten, `blind.py` repeats the planned test, `verify.py` the second program and `followup.py` the exploratory limits. The [offline experiment](experiment.html) shows a cut through a patch while points are added. The [data dictionary](data/DATA.md) explains every table, and the [earlier notes](../NOTES.md) cover starting points and pixel sizes.
