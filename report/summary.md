# A good fit can hide a wrong area

Simulated study. Can a scan of heights be trusted to give the area of a rough surface?

**The setting.** A scan reads heights on a grid. A fit joins them with waves up to a limit that the user supplies. The fit is accepted when its mismatch with the heights is about as small as the noise.

**The finding.** The rule was fixed before seven kinds of surface were opened, 64 of each, on a square of 16 µm with a step of 1 µm. In one kind a ripple was finer than the limit. The fit accepted all 64 of these scans, and every area was 12.3% to 12.8% too small. In the five kinds that respect the limit, 320 of 320 resolved areas were within 2%, the worst 0.41% off.

![](figures/a06-errors.svg)

*Error of the area for each simulated surface. Open circles: refused by the rule. Grey field: the allowed error.*

**Why it passes.** Between two points the ripple makes most of a turn. At the points it looks like a gentle wave that the fit allows. The heights agree and the slopes are lost.

**What helps.** Any second scan, finer or shifted, turned the 64 false acceptances into refusals. None gave the right area. That needed a finer limit, chosen after the surfaces had been seen.

**The other error.** The rule refused 64 areas that were within 0.3%, because it judges heights and not areas.

**Limits.** The accurate surfaces were built from the waves the fit assumes. A perfect count of 64 supports a true rate above 94.34% and not above 95%. No surface was scanned, and geometric area is not the area a liquid reaches.
