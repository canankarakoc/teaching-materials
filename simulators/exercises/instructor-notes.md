# Instructor notes for the exercises

These go with `student-exercises.md`. Keep this file away from students: it says what each exercise should show.

## Before class

- Students need the version of the simulators with the **Download the data** section (PR 3). In that version the true values and on-screen statistics are **hidden by default**, so a plain link to `index.html` is the right link for the exercises.
- To check against the truth, students reopen the page with `?answers=show`, re-enter their settings and seed, and take the same number of new samples. The population and sample come from the seed, so they get the same draw back. If you would rather keep the truth yourself, fix one seed for the class and give out the true values afterwards, or open the page with `?answers=show&population=show` and download the whole population.
- The built-in "Things to try" cards on each page read coverage and bias off the screen, so they need the `?answers=show` link. They make a good live demo after students have done the exercise by hand.
- Each exercise takes roughly 15–25 minutes. Part A is about two lab sessions, Part B about one and a half. A1–A3 and B4 are the core if time is short.

## What each exercise should show

Numbers in *italics* come from the two example exports (seed 2026, default settings); a student's own numbers will differ, but the pattern will not.

**A1 · Sample size.** The SD stays about the same; the SE and CI width fall with √n. 16 times the plants gives an interval about 4 times narrower. The point of Q4: n changes how well you know the mean, not how much plants vary.

**A2 · Distributions.** Heights are roughly normal. The trait rises toward the stream (default +12 cm across the field), so a regression on `x_m` finds a clear positive slope. This sets up A4: a trend across space means a spatially lopsided sample is biased.

**A3 · Coverage.** The SD of the 100 means should be close to a single sample's SE. Coverage should land near 95% (roughly 90–99 of 100 by chance alone). Simple random sampling is the benchmark for everything after it.

**A4 · Footpath bias.** Footpath samples stay on the dry west side, so they underestimate height. Coverage falls well below 95%, and going to n = 200 makes it *worse*: the interval narrows around the wrong value. This is the key "more data is not better data" result.

**A5 · Quadrats.** In the example quadrat file only 3 of the quadrats caught any plants (*42 plants in quadrats 2, 3 and 5*). The naive interval was *36.0 to 40.7 cm*; using quadrat means as the unit it was *27.9 to 49.5 cm*, more than four times wider. Students should conclude that the naive interval is overconfident because plants in one clump are alike. For density, empty quadrats go in the denominator.

**A6 · Rare disease.** At n = 30 and 3% prevalence, about 40% of samples (0.97³⁰ ≈ 0.40) find no infected plant, and the simple Wald interval is then 0 to 0. `binom.test(0, 30)` gives 0 to about 0.12. Coverage of the Wald interval is far below 95%. The n for 90% detection is about 76 (1 − 0.97ⁿ ≥ 0.9).

**B1 · Sputum.** Sputum draws only on the conductive airways, weighted toward lobes that drain well, so the lower lobes and the respiratory airways are under-represented. If those regions differ in resistance, the estimate is biased and coverage falls as n rises, the same lesson as A4 in a clinical setting.

**B2 · Size bias.** Colonies are picked in proportion to aggregate size, so the colony-level mean of `aggregate_cells` overestimates the mean aggregate. In the example dissection file the plain mean was *443 cells* and the size-corrected estimate n / Σ(1/size) was *130 cells*; *1,200 colonies came from 487 distinct aggregates*. The correction is only approximately right because the culture plate also under-recovers hypoxic aggregates.

**B3 · One region or six.** Regions hold different subpopulations (the example file found *9 to 13 per region, 20 in all*), so spreading the same colonies over six regions finds more of the lung's diversity than one lavage. Region-level resistance can differ a lot (*38.5% to 85.0% in the example*).

**B4 · Pseudoreplication.** In the example dissection file the naive binomial interval for the share resistant was *0.52 to 0.58*; the interval from six region means was *0.36 to 0.73*, about 6.5 times wider. The squared ratio is about 42. The ANOVA-based design effect for that file is *about 24*, giving an effective sample size of *about 49 colonies out of 1,200*. The squared width ratio is rougher than the ANOVA design effect (it also folds in the t-distribution with 5 df), but it makes the same point. With mixing = 1 the design effect falls to about 1. Students who know the formula can compute it: design effect = 1 + (m − 1) × ICC, with m = 200 colonies per region.

**B5 · The plate.** With most of the lung hypoxic, the plate recovers a quarter of hypoxia-adapted aggregates, so the culture sample comes disproportionately from the better-oxygenated conductive airways. Sequencing removes that filter. Bigger n does not fix detection bias. This links to the published disagreement between culture and sequencing of CF sputum.

## Easy changes

- To make the sheet shorter, drop A2, A6, B3 and B5; the rest still runs in order.
- For students without R, every exercise works in a spreadsheet except B4.6. Replace `t.test()` with the hand formula and `binom.test()` with the Wilson or Wald interval.
- The organism in Part A can be switched to beetles or frogs: only the trait column name and the disease name change.
