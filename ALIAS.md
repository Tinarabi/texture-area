# Identical samples: protocol

Fixed on 24 December 2026, after development runs on separate seeds and before any evaluation surface was drawn.

**Question.** Can two surfaces leave the same samples and have different areas, and when can a scan's area be recovered at all?

**The pair.** Sines of 0.125 and 1.125 cycles/μm, phase 0.7 rad, 250 nm RMS, 17 samples at 1 μm. The samples must agree within 10⁻¹² μm and the two area ratios must agree between quadrature and the elliptic integral within 10⁻⁶.

**The test.** A scan is reported as unresolved unless someone supplies a highest frequency from outside the data. Given one, fit every wave up to it (with the known pixel width or blur) and refuse when (1) the scans cannot separate those waves, smallest over largest singular value below 10⁻⁶, (2) the fit leaves more than 1.5 noise SDs plus 1 nm, or (3) the predicted noise would add more than 1% to the area. Noise SD, blur SD and pixel width are taken as known.

**Held-out surfaces.** 48 random surfaces in each of four bands, up to 0.25, 0.4375, 0.5625 and 0.875 cycles/μm, seeds 8210000 + 1000 × band + 0…47, noise seed 8230000. Each is analysed under all four assumed limits, three kinds of sample (point, pixel average, 160 nm Gaussian blur), three scans (1 μm, plus 0.5 μm, plus a second 1 μm scan shifted by 0.25 μm along x and y) and noise of 0, 1, 5, 20 and 80 nm.

**Pass rule.** In every setting whose assumed limit covers the surface, at least 95% of the resolved values are within 2% of the true area. Resolved values outside 2% are false resolutions and are counted, also where the assumption is wrong.

**Why these numbers.** 2% of the footprint is about 5 μm², far below the difference between the pair (a ratio of 0.93). It is as large as the whole extra area of the slow wave, so a resolved value cannot tell that wave from a plane. The 1% noise share is half of the 2%. The 1 nm floor changes a ratio by about 10⁻⁴. An exact alias leaves a singular value at rounding level, far below 10⁻⁶.

**Deviations.** None after the evaluation seeds were used.
