# The ripple between the dots

A microscope that scans a surface point by point returns a table of heights. The area of the surface is a different quantity. It depends on the slopes, and the slopes lie between the points, where nothing was recorded. Every area taken from a scan therefore contains an assumption about what happens in the gaps.

This article describes a simulated study of that assumption. It asks whether a good agreement between a fitted surface and a scan is a reason to trust the area. In one carefully built case the agreement was as good as the noise allowed, on all 64 surfaces, and every area was between 12.3% and 12.8% too small.

![A slow wave and a fast wave. They cross at every one of the marked points](report/figures/a03-pair.svg)

*Two simulated profiles and the nine points at which a scan would read them. The numbers at the right give the length of each profile divided by its width.*

## Two profiles, one scan

The two profiles in the figure have the same height, a root mean square of 250 nm. The slow one completes a cycle in 8 µm. The fast one makes one additional full turn between each pair of points and returns to the same height each time. This is called *aliasing*.

For a height profile

$$
z(x)=A\sin(2\pi f x+\phi)
$$

the readings at the spacing $p$, starting from zero, do not change when the frequency $f$ is raised by $1/p$. The surface does change. A small step $dx$ along the footprint covers the length $\sqrt{1+(dz/dx)^2}\,dx$ along the profile, and its average is the ratio of area to footprint. It is 1.019 for the slow wave and 1.944 for the fast one. A rule that sees only the readings must assign the same value to both.

A finer scan moves the difficulty without removing it. At a spacing of 0.5 µm a wave of 2.125 cycles/µm imitates the slow one, with a ratio of 3.236. At 0.25 µm the partner has 4.125 cycles/µm and a ratio of 5.976.

Two scans are harder to satisfy than one. If the whole scan is shifted by 0.25 µm and both waves stay in place, their readings differ by up to 497 nm. Averaging over a pixel of 1 µm multiplies the slow wave by 0.974 and the fast one by −0.108. A taller fast wave of the opposite sign can still imitate the slow one.

## Knowledge from outside

The ambiguity ends if something is known about the surface beforehand. Suppose that no wave is finer than some limit. On a periodic square the remaining waves form a finite list, and their amplitudes can be fitted to the scan.

The [rule](ALIAS.md) examined here then asks three questions. Can the readings tell the listed waves apart? Is the mismatch of the heights, expressed as a residual standard error, no more than 1.5 times the noise plus 1 nm? And would noise alone add no more than 1% to the area? If all answers are yes, the area is accepted, or *resolved*. Otherwise none is given.

![Scheme of the test. A simulated surface leads to its true area on one path and to a scan and a fit on the other](report/figures/a04-test.svg)

*The arrangement of the test. The true area follows from the slopes of all waves and meets the fitted one only at the end.*

The rule was fixed before the examples were known. A separate automated process chose seven kinds of surface and 64 seeds, and by the record of the [plan](BLIND.md) these settings stayed sealed until the rule had been written down. Where the limit was true, at least 95% of the resolved areas had to lie within 2% of the true area.

## What the fit got right and wrong

![Error of the area for seven kinds of surface. Six lie near zero and one near minus twelve and a half per cent](report/figures/a06-errors.svg)

*Every dot is one simulated surface. Open circles are areas that the rule refused to give.*

| Set | Feature | Resolved | Within 2% | Worst error |
|---|---|---:|---:|---:|
| C1 | low band | 64 of 64 | 64 | 0.02% |
| C2 | shifted pixels | 64 of 64 | 64 | 0.07% |
| C3 | unequal grids | 64 of 64 | 64 | 0.25% |
| C4 | noisy pixels | 64 of 64 | 64 | 0.41% |
| C5 | weak fine tail | 0 of 64 | none | none |
| C6 | line noise | 64 of 64 | 64 | 0.18% |
| C7 | hidden ripple | 64 of 64 | 0 | 12.8% |

In the five kinds of surface that respect the limit, 320 of 320 resolved areas were within 2%, the worst 0.41% off. These surfaces were built from the periodic waves that the fit assumes, so the result confirms the calculation and no more. Among them is C6, whose noise is shared along scan lines and departs from the noise model. One such pattern gives little guidance about others.

The two remaining kinds break the limit, and here the rule fails in both directions.

## The hidden ripple

The surfaces of C7 carry one ripple with 13 cycles along one side of the patch. The scan has 16 points on that side. From point to point the ripple advances by 13/16 of a turn, which cannot be told from a step of 3/16 in the other direction.

![Height along one side of the patch. A fast wave and a slow wave agree at every scan point](report/figures/a09-fold.svg)

*The ripple along half of one side and the wave that the fit puts in its place, for a starting angle of zero.*

The fit finds a gentle wave of 3 cycles inside its limit and is content. The mismatch is 1.4 to 1.8 nm, and the rule would object only above 3.55 nm. The heights at the points are right. The slopes between them are not, and with them a part of the area disappears.

![Area lost against mismatch of the heights for the two kinds of surface that break the limit](report/figures/a08-residual.svg)

*The two failures on equal axes. The mismatch of the heights is no measure of the error in the area.*

C5 shows the opposite. Its fine waves are weak, and a finer grid in the original set detects them. The mismatch is 7 to 20 nm against a limit of 6.25 nm, and all 64 fits are refused. Their areas would have been within 0.3% of the truth. Even this needs care. The surfaces add only 0.7 to 2.2% to the flat footprint, so a small error in the total can be a large part of what the texture adds.

## What a second scan can do

Three second scans were tried, each added to the original ones: half the spacing, a quarter of it, and the same spacing with a shifted start. For C7 each of them turned all 64 acceptances into refusals. No surface inside the limit passes through both sets of points.

The refusal is an alarm. It is not a correction, and it does not name the wave that causes it.

How much a second scan excludes can be counted. The study searched all waves above the limit, up to 40 cycles per footprint, for those that could hide in the readings at some starting angle.

![Maps of the waves that can hide. One scan leaves large round patches, the finest second scan leaves two points](report/figures/a12-hidden.svg)

*Waves that could hide in the scans of C1. Blue: the waves that the fit allows. The headings give the number of hidden waves.*

| Set | Original | Half | Shifted | Quarter |
|---|---:|---:|---:|---:|
| C1 | 1126 | 240 | 132 | 2 |
| C2 | 428 | 122 | 428 | 2 |
| C3 | 10 | 2 | 0 | 0 |
| C4 | 234 | already in the set | 234 | 2 |
| C5 | 446 | already in the set | 56 | 2 |
| C6 | 427 | 50 | 306 | 0 |
| C7 | 1126 | 240 | 132 | 2 |

In C2 the shifted scan excludes nothing new. A zero holds for the searched waves only. The [saved results](blind/results.json) contain every count.

After the results were known, an [exploratory calculation](blind/followup.json) raised the limit until it covered every wave present. With a limit of 14 cycles and a second scan at half the spacing, all 64 areas of C7 were within 2%. The readings had been sufficient. What had been missing was the limit, and it was chosen by looking at the surface, which no operator of an instrument can do.

## What follows

A small mismatch says that a surface agrees with a scan. It does not say that it is the only one. A second scan should be taken at a finer or shifted spacing. The limit assumed for the finest wave deserves its own evidence and belongs beside the area in any report.

## What this does not show

Everything is simulated. The surfaces repeat at their edges, the positions of the points are exact, and the tip has no shape. The hidden ripple was constructed, and its frequency in real materials is unknown. Even a correct geometric area leaves open how much of a surface a liquid can reach.

The [technical report](report/report.md) gives every step, and the [live experiment](report/experiment.html) lets the reader add a second scan by hand.
