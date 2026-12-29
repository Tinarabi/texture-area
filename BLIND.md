# Blinded synthetic textures: design

Fixed on 25 December 2026, after a pilot with the earlier flat spectrum on separate seeds (83000 to 83005) and before the blinded settings were read.

**Question.** Does the recoverability test of [ALIAS.md](ALIAS.md) keep its limit on surfaces it was not written for, where does the ambiguity remain, and where does one more scan remove it?

**No physical surface.** No independently characterized surface was available. The alternative is synthetic texture: another automated worker chose surfaces, scans and noise, and the settings stayed sealed until the hashes of this file and the code were saved. Blinding separates the choice of cases from the choice of rule. It does not turn a simulation into a measurement.

## Kept fixed

The estimator is `alias.recover`, unchanged: the assumed highest frequency, the rank limit 10⁻⁶, the residual limit of 1.5 noise SDs plus 1 nm and the 1% noise share. The footprint side comes from the settings. `construct.py` is written after the settings are opened, because it transcribes their formulas for surfaces and noise. It holds no decision rule.

## Reference area

The mean of √(1 + |∇z|²) over 512 × 512 midpoints, with the gradient taken from the waves themselves. Triangles on 512 cells with both diagonals are saved next to it.

## Rule

A condition is **inside its assumption** when the settings give no added component and no surface wave above the assumed limit. That is decided from the settings, not from results. There, at least 95% of the resolved values must be within 2% of the reference area. This is a count over the seeds of one condition, not a confidence statement; the Wilson interval is saved beside it. A condition that resolves nothing gives no accuracy claim and is reported as such. Outside the assumption no accuracy is claimed: resolved values beyond 2% are counted as false resolutions. Every seed and condition stays in the counts. If the settings state a stricter rule, it is applied as well.

## Extra scans

Each surface is tested with the condition's scans and again with one more: a scan at half the first pitch, a second scan at the first pitch shifted by a quarter of it, or a scan at a quarter of the pitch. Acquisition and noise size are unchanged, and each physical scan keeps one noise draw. These runs are secondary. An extra scan that the condition already holds is not repeated.

## Where ambiguity remains

For each condition and set of scans, every wave with integer cycles above the assumed limit, up to 40 cycles per footprint, is compared with what the fitted band can produce. A wave is **hidden** when some phase and amplitude of it leave less than 10⁻⁶ of its samples unexplained. The lowest hidden frequency and the area of a sine of the condition's RMS height at that frequency are reported. Waves between integers and above 40 cycles are not searched.

## The named pair

The 0.125 and 1.125 cycles/μm pair is checked again, with area by Gauss–Legendre quadrature, shifted origins, pixel averages and pitches down to 0.125 μm. This part is not blinded.

## What would falsify

- A condition inside its assumption with fewer than 95% of its resolved values within 2%: the limit does not transfer.
- The pair differing by more than 10⁻¹² μm at 1 μm pitch, or its areas disagreeing by more than 10⁻⁶.

A failure is reported. No condition, seed or limit is changed afterwards.

## Deviations

None. No condition, seed, limit or code of the rule was changed after the settings were opened.

## Added after the settings were opened

- `construct.py` transcribes the settings' formulas for surfaces and noise. It was written before the first run.
- `verify.py` recalculates the primary runs by a second route.
- `followup.py` is exploratory. After the results were seen, it raised the limit of the two conditions outside their assumption to cover every wave present.
- Condition C6 has noise correlated along scan lines. By the definition above it is inside its assumption, since that definition concerns the waves only.
