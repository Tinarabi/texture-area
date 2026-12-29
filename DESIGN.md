# Starting point protocol

Written after reproducing the published tables and the three phase ratios that prompted this work (1.000, 1.118 and 1.225 at two samples per period), and before the sweep below was computed.

**Question.** How much of a surface's area can a scan miss only because of where its first sample falls?

## Quantities

- True height z = A sin(2πx/λ), A = √2 · 250 nm. This **physical RMS** of 250 nm belongs to the surface and never changes.
- **Sampled RMS** is the standard deviation of the heights the scan returns, in nm. It depends on the starting point.
- Origin x₀, the position of the first sample along the wave, in nm. The same thing as a phase 2πx₀/λ. It need not be a multiple of the pitch.
- Geometric area ratio, area of the triangulated samples over the 16 μm × 16 μm footprint, no unit. **Missed area** = (true ratio − scanned ratio) × 256 μm².

Geometric area is what a triangulation measures. It says nothing about how much of it an electrolyte or a cell can reach.

## Distribution of the starting point

Uniform over one period, which describes a tip put down without reference to the pattern. It is evaluated on 720 equally spaced origins, so there is no sampling error and no seed. Report the smallest, mean and largest ratio and the central 95% of this distribution. It describes the starting point only. It is not a measurement uncertainty and holds no noise, drift or tip shape.

## Conditions

- Waves of 8 μm and 2 μm, both with 250 nm physical RMS.
- 8 to 512 cells across the footprint, pitch 2000 to 31.25 nm, including pitches that do not divide the period.
- Four treatments of the short and long wave. Point samples. Average over one pitch before sampling. Gaussian blur of half a pitch before sampling. Point samples followed by periodic Fourier interpolation onto 16 times as many points.
- Rescaling each scan to a sampled RMS of 250 nm, as if two maps had been matched in software. Undefined when the sampled RMS is zero.
- Rotation at one wavelength. 10 cycles along an axis, and the wave vector (6, 8), which has the same length. Both close on the square. Also 8 cycles turned by 30°, which does not close. There all boundary nodes are evaluated, and wrapping the edge instead is the wrong treatment used as a control.
- Random maps with the published filters of 250 and 800 nm. Seeds 0–23 as before, and new seeds 4100–4123. Each realisation is a fixed sum of Fourier modes, so it can be evaluated at any pitch and origin without being redrawn. 64 origins in an 8 × 8 grid inside one pitch cell.

## Main contrast and what would falsify it

1. At one sample per period every origin gives a ratio of 1. False if any differs by more than 10⁻¹².
2. At two samples per period the 2 μm wave runs from 1 to a value above its phase mean, on an unchanged surface. False if the range is below 1% of the true excess area.
3. The order of the two waves can invert. Report the fraction of independent origins for which the 2 μm wave appears smaller. The claim is false if that fraction is zero at every pitch above one sample per period.
4. Above some sampling density the starting point stops mattering. Report the first pitch from which the full range stays below 1% of the true excess area.
5. Interpolating after sampling restores the area only above two samples per period. False if it reaches the true ratio within 10⁻³ for all origins at or below two.
6. Rotating the scan narrows the range at two samples per period. Direction not certain.
7. For random maps, compare the standard deviation over origins inside one map with the standard deviation between maps. No expected direction.

## References and tolerances

- **Continuum.** √(1 + u² cos²) averaged over a period is (2/π) E(−u²), the complete elliptic integral, u = 2πA/λ. Evaluate it by the arithmetic–geometric mean. It must agree with 200-point Gauss–Legendre quadrature and the published trapezoidal sum to 10⁻¹².
- **Phase mean.** Neighbouring samples differ by 2A sin(πp/λ) cos(…), so the mean over all origins is the same integral with u = 2A sin(πp/λ)/p. This fixes the mean of every row in the sweep to 10⁻¹² without any mesh.
- **Two samples per period.** √(1 + (2A sin φ/p)²) for every origin, to 10⁻¹².
- **Random maps.** The gradient of the Fourier sum gives √(1 + |∇z|²) directly. Mesh error must fall by a factor between 3.5 and 4.5 per halved pitch once the pitch is at most a quarter of the filter width, as for a second-order facet error.
- **Negative control.** A plane, tilted or not, must not depend on origin or pitch (10⁻¹²).
- **Positive control.** At 512 cells both waves must come within 3 × 10⁻⁴ of the continuum for every origin.

The published files, the exported bundle and all default arguments stay as they were. New results go to `phase/`.

## Deviations

- The first version of the arithmetic–geometric mean stopped on a tolerance that rounding could keep it from reaching, and did not end. It now takes eight steps, enough for convergence at this precision.
- The random maps stop at 1024 cells. The gradient reference is evaluated on 512 × 512 points.
- The highest Fourier mode of each published 128 × 128 map has no partner at another pitch and is dropped. Its relative size is below 10⁻⁸. The mean mesh ratio at 125 nm stays at the published 1.370149 and 1.048063.
- Added after the sweep, and exploratory: wavelengths that do not fit the grid, and 5 nm height noise (seeds 4200–4207).
- Added after an independent check, as `beyond` in the results: triangle and groove profiles, the 1.6 μm wave at eight directions, and Fourier interpolation of a 2.1 μm wave that does not close on the scan. The first text had taken several properties of the closed sine for general ones.

## Outcome against the protocol

1. Holds exactly.
2. Holds. The ratio runs from 1 to 1.2247. That is 87% of the true excess area.
3. Holds. At 1 μm pitch 17.5% of the 720 independent starting points invert the order. The closed form gives 17.4%. At 1.6 μm the 2 μm wave is sampled as a copy of the 8 μm wave. There the two differ by about 10⁻⁵ and the reported 48% only means that they cannot be told apart.
4. For the sine, below 1% of the excess from 5 samples per period on, among the pitches tried. A triangle and a groove still scatter at 16. The range does not shrink steadily. It is large at 2 samples per period, smaller at 4, and almost zero at pitches such as 889 nm, whose samples spread evenly over the period.
5. Holds when the scan holds a whole number of periods. Every pitch above two samples per period returns the true ratio within 6 × 10⁻⁴, and none at or below two does so for all origins.
6. Range at two samples per period 0.3346 along the axis and 8 × 10⁻⁶ in the one rotated direction planned, 53°. The choice of diagonal then matters by 0.0065 at 800 nm and at most 0.015, at 533 nm. Small angles keep most of the scatter, see the added directions.
7. Rough maps (250 nm filter): the origin dominates at 1000 nm pitch, SD 0.0088 against 0.0016 between maps averaged over 64 starts. A new map scanned once varies by 0.0083, so the start matters as much as the map. From 500 nm on the difference between maps is larger. Smooth maps: the origin never matters.
