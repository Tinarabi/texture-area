# Where the extra area comes from

The graph of height z over a square of side 16 μm has local area factor √(1 + |∇z|²) from the cross product of its two tangent vectors. Set z = √2 R sin(2πx/λ). The mean squared sine over complete cycles is 1/2, so the continuum RMS height is R = 250 nm. The RMS slope is 2πR/λ. Holding R fixed allows the slope to grow with spatial frequency.

For the continuum reference, average √(1 + 2(2πR/λ)² cos²φ) over 65,536 equally spaced phases. The periodic integrand is smooth. On the mesh, each cell has two triangular facets. Either diagonal gives the same answer for a profile extruded along y. Include the repeated boundary when measuring area and omit it for mean-subtracted height RMS and the RMS magnitude of forward differences divided by pitch. Area errors at 512 cells per side are 9.41 × 10⁻⁷ and 1.81 × 10⁻⁴ for long and short waves. From 64 cells onward, halving pitch must reduce error below 30% of its previous value, allowing a margin around the quadratic chord error.

Every coarse scan samples the same continuous wave without prefiltering, equivalent to taking every kth fine node. At 2 μm pitch the short wave is sampled only at zeros. A phase shift can move this apparent plane vertically. A separate sensitivity calculation convolves the continuous profile with a Gaussian of standard deviation 160 nm before sampling, multiplying amplitude by exp(−(2πσ/λ)²/2). At 31.25 nm pitch this reduces the two ratios to 1.01871 and 1.20786. This linear blur models resolution loss only. A physical AFM tip can bridge valleys nonlinearly.

## Random textures

Use periodic 128² independent normal samples per realization and multiply Fourier amplitudes by exp(−σ²|k|²/2) for angular wave vector k in rad/m. Center and rescale each map to R, then wrap its seams. Estimate length by linear interpolation at the first 1/e crossing of the normalized periodic autocorrelation averaged along x and y. Infinite-domain white noise would give length 2σ by Gaussian convolution. A finite square and removal of the mean can shift this estimate.

| Filter σ | Length (μm) | RMS slope | Area / footprint |
|---|---:|---:|---:|
| 250 nm | 0.501 ± 0.003 | 0.986 ± 0.004 | 1.3701 ± 0.0024 |
| 800 nm | 1.580 ± 0.033 | 0.316 ± 0.005 | 1.0481 ± 0.0013 |

Means ± sample standard deviation divided by √24 across independent NumPy default generator seeds 0–23. Both filters use the same draws per seed. All maps retained. At 125 nm pitch changing the diagonal shifts a ratio by at most 0.000152. Neither the seed errors nor the diagonal check bounds unresolved texture.

The accessibility scenario assumes complete exposure of the baseline footprint and uniform access to a fraction f of excess area. For geometric ratio G, the proxy 1 + f(G − 1) ranges from 1 to G as f varies over [0,1]. This is a sensitivity interval without a probability model. The geometric export omits this assumption and omits correlation length for the periodic sine, whose autocorrelation oscillates indefinitely.

## Identical samples

Sampling z = a sin(2πfx + φ) at x = x₀ + np cannot tell f from f + m/p at the same phase at x₀ = 0, nor from m/p − f at phase π − φ, for any integer m. So 0.125 and 1.125 cycles/μm agree at p = 1 μm, and no processing of those samples separates them. A second scan removes some partners. If its pitch and shift are in rational ratio to the first, as here, it never removes all: 1.875 cycles/μm still copies the slow wave on a 0.5 μm scan, and 3.875 does on both 1 μm scans 0.25 μm apart. A pixel average multiplies the amplitude by sinc(fp) and a Gaussian blur by exp(−2π²σ²f²). Both make equal amplitudes look different, and both can be undone by another amplitude, which the samples alone cannot exclude.

On a square grid the same rule holds for wave vectors: (fx, fy) and (fx + l/p, fy + m/p) agree. Turning both surfaces of the pair by 30° or 45° against the grid breaks their agreement, and another partner takes its place.

A bandwidth limit is an assumption about the surface. With it, the surface is a finite Fourier sum, the samples are linear in its amplitudes, and least squares recovers them when the sample matrix has full column rank. This is Fourier interpolation when one scan is fine enough. The interpolation adds no observation; the limit does. When the limit is wrong, waves above it can sit exactly on waves below it and leave no residual.

Noise adds area because the slope enters squared. The test takes the covariance of the two fitted slopes at each of 64 × 64 points, adds errors with that covariance to the fitted slopes (5 × 5 Gauss–Hermite) and reads the increase. It is a prediction of the mean increase, not a bound for one scan, and it subtracts nothing.
