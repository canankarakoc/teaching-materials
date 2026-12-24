# Sampling a population you can't count: exercises

You can't measure every plant in a meadow or every bacterium in a lung, so biologists sample and estimate. In these exercises you build a population on screen, take samples from it the way a field biologist or a clinician would, download what you collected, and do the statistics yourself in R.

Each exercise follows the same pattern:

1. **Set up** the simulator as described.
2. **Sample and download** the file (the "Download the data" section, below the sampling controls).
3. **Analyse** the file in R. The R panel on each page shows how to read a downloaded file.
4. **Answer** the questions. Write your answers in full sentences, with numbers.

Your sample is not the same as your classmates' samples. That is the point: answer from your own data, then compare with the people around you.

**Write down your seed and settings** for every file you download. The file name already holds the seed (`pop2026`), the sampling method and the sample number (`sample1`).

### Checking against the truth

The page hides the true values. When an exercise asks you to check, open the same page with `?answers=show` at the end of its address (for example `index.html?answers=show`), put back the same settings and seed, and take the same number of new samples. You get the same population and the same sample, now with the true values shown.

### R you will need

`read.csv()`, `nrow()`, `mean()`, `sd()`, `sqrt()`, `qt()`, `t.test()`, `binom.test()`, `table()`, `tapply()`, `hist()`, `plot()`, `lm()`. Compute a confidence interval by hand at least once before you let `t.test()` do it for you.

---

## Part A · Field sampling

Open `simulators/field-sampling/index.html`. Choose **Meadow wildflowers**. Leave the population at its defaults unless the exercise says otherwise. Your trait column is `height_cm`. (With beetles it is `length_mm`, with frogs `svl_mm`.)

### A1 · How many plants is enough?

**Set up:** Simple random sampling, n = 10.
**Download:** "This sample". Then set n = 40 and download again, then n = 160.

1. For each file, compute the mean height, the standard deviation, the standard error and a 95% confidence interval by hand: mean ± t × SD / √n, with t from `qt(0.975, n - 1)`. Check one of them with `t.test()`.
2. Make a small table: n, mean, SD, SE, CI lower, CI upper, CI width.
3. How did the SD change as n went up? How did the CI width change? Going from n = 10 to n = 160 is 16 times the effort. How many times narrower is the interval? Explain why with the formula.
4. A colleague says "with a bigger sample the plants vary less". What is wrong with that sentence?

### A2 · What does the population look like?

**Use** your n = 160 file from A1.

1. Draw a histogram of `height_cm`. Describe its shape in one sentence: centre, spread, symmetry, any outliers.
2. Make a table of `species`. Which species is commonest in your sample? Would you expect a classmate's sample to give the same order? Why or why not?
3. The stream runs along the east edge of the field (`x_m` = 90). Plot `height_cm` against `x_m`. Fit `lm(height_cm ~ x_m)`. By how many centimetres does height change per 10 m toward the stream, with a 95% CI (`confint()`)?
4. Why does a trend across the field matter for *where* you sample, even if you only want the overall mean?

### A3 · Would your interval have caught the truth?

**Set up:** Simple random, n = 20, 100 repeats.
**Download:** "All repeats". It has a `rep` column: 100 separate samples of 20 plants, one after the other.

1. For every repeat, compute the mean and a 95% CI. (Hint: `tapply()` or a `for` loop over `unique(dat$rep)`.)
2. Draw a histogram of the 100 means. This is the *sampling distribution*. What is its SD? Compare it with the SE you would compute from a single sample of 20.
3. Check against the truth (see the top of this sheet). What share of your 100 intervals contain the true mean? What share should, and why isn't it exactly that?

### A4 · The convenient footpath

**Set up:** Near the footpath, n = 50, wander distance 5 m, 100 repeats. Then simple random, n = 50, 100 repeats.
**Download:** "All repeats" for both.

1. For each method, compute the average of the 100 sample means. Check against the truth, and compute the **bias**: average estimate minus true mean.
2. What share of the footpath intervals contain the truth? What share of the random ones?
3. Repeat the footpath sampling with n = 200. Does bias go down? Does coverage go up? Explain the difference between a *precise* estimate and an *accurate* one, using your numbers.
4. Name a real survey that is done "near the footpath" (along roads, at feeders, in hospitals, online). What would the bias be?

### A5 · Quadrats in a clumped meadow

**Set up:** Spatial pattern **Clumped** (8 clumps, spread 4 m). Quadrats: 6 quadrats, 8 m sides.
**Download:** "This sample". It has a `quadrat` column.

1. Compute a 95% CI for mean height treating every plant as independent (`t.test(dat$height_cm)`).
2. Now treat the **quadrat** as the unit: compute the mean height in each quadrat and a CI from those quadrat means (`t.test(tapply(...))`). How many quadrats had any plants in them?
3. Compare the two interval widths. Which one is honest, and why? Plants in the same clump are alike. What does that do to the amount of information each plant carries?
4. Estimate plant **density** (plants per m²) from your quadrats. Remember the quadrats that caught nothing: they are data too.

### A6 · Hunting a rare disease

**Set up:** Share infected 0.03, anywhere. Simple random, n = 30, 100 repeats. Colour the map by infection.
**Download:** "All repeats". The `infected` column is 1 for a sick plant.

1. In how many of the 100 samples did you find **no** infected plants at all?
2. For a sample with zero infected, what does the simple interval p ± 1.96 √(p(1 − p)/n) give? What does `binom.test(0, 30)$conf.int` give? Which would you report, and why?
3. Compute the simple interval for every repeat. Check against the truth: what is its coverage?
4. Increase n until at least 90 of 100 samples find an infected plant. What n did you need? Compare with 1 − (1 − 0.03)ⁿ.

---

## Part B · The cystic fibrosis lung

People with cystic fibrosis carry *Pseudomonas aeruginosa* in their lungs for decades. It lives as aggregates (clumps of cells) in thick mucus, and different parts of the lung hold different subpopulations, some resistant to antibiotics and some not. Clinicians usually see the lung only through **sputum**. Here you can also wash out one region (**lavage**) or, as researchers did with lungs removed at transplant, sample six regions (**dissection**).

Open `simulators/cf-lung/index.html`. Leave the patient at its defaults unless the exercise says otherwise. The read-out is the **culture plate** unless stated. The columns are `colony`, `region`, `zone`, `aggregate`, `subpopulation`, `resistant` (1 = resistant) and `aggregate_cells`.

### B1 · Precise, and wrong

**Set up:** Sputum, n = 100, 100 repeats.
**Download:** "This sample" and "All repeats".

1. From your single sample: what share of colonies is resistant? Give a 95% CI with `binom.test()`.
2. `table(dat$region, dat$zone)`: which regions and zones did your colonies come from? Which parts of the lung did sputum never reach?
3. From the repeats: compute the bias and coverage of the share resistant (check against the truth).
4. Raise n to 400. What happens to the width of the interval, and to its coverage? A patient's lab report says "38% resistant (95% CI 33–43%)". What would you want to know before believing it?

### B2 · Big aggregates shout loudest

**Use** your sputum file from B1, or take a lavage sample of 200 colonies.

1. Compute the mean of `aggregate_cells` and its 95% CI. Check against the truth for mean aggregate size.
2. How many distinct aggregates did your colonies come from (`length(unique(dat$aggregate))`)? Were some aggregates picked more than once?
3. A colony is more likely to come from a big aggregate, because a big aggregate has more cells to pick. Explain why that makes the plain mean too high, and why a bigger n does not help.
4. If every aggregate's chance of being picked is proportional to its size, then n / sum(1 / size) is a fair estimate of the mean size. Compute it for your sample. Is it closer to the truth? (It will not be perfect: the culture plate also misses some aggregates. See B5.)

### B3 · One region or six

**Set up:** Lavage of one region, n = 300 colonies. Then dissection, 6 regions × 50 colonies: the same 300 colonies, spread out.
**Download:** "This sample" for both.

1. How many of the lung's subpopulations did each method find (`length(unique(dat$subpopulation))`)? Check how many there are in total.
2. From the dissection file, count subpopulations per region (`tapply()`). Do the regions hold the same ones?
3. Compute the share resistant in each region. How different are they? What does this mean for a lavage of one region?

### B4 · Why 1,200 colonies are not 1,200 observations

**Set up:** Dissection, 6 regions × 200 colonies (the default).
**Download:** "This sample".

1. Compute a 95% CI for the share resistant from all colonies as if they were independent (`binom.test()`).
2. Compute the share resistant in each region, then a 95% CI from the six region values (`t.test()` on the six numbers).
3. How many times wider is the second interval? Square that ratio: this is roughly the **design effect**, how many colonies it takes to give the information of one independent colony.
4. Divide 1,200 by the design effect to get the **effective sample size**. In one or two sentences, explain **pseudoreplication** using this example.
5. Set mixing between regions to 1, sample and download again, and repeat 1–3. What changed, and why?
6. *(Optional, if `lme4` is installed)* fit `lme4::glmer(resistant ~ 1 + (1 | region), family = binomial, data = dat)`. What does the random-effect variance tell you?

### B5 · What the plate misses

**Set up:** Mucus plugging and neutrophil density both at 0.9. Dissection, default settings. Download once with the **culture plate**, and once with **sequencing**.

1. Compare the share resistant, the mean `aggregate_cells` and the number of colonies from respiratory airways in the two files.
2. Hypoxia-adapted aggregates grow poorly on a culture plate. Which way does that push your estimates, and could a bigger sample fix it?
3. Name one other measurement in biology where the way you detect something decides what you find.

---

## Part C · Putting it together

Write a short paragraph (about 150 words) for a field ecologist or a clinician who is about to design a study. Use one number from Part A and one from Part B to explain the difference between **more data** and **better data**: sample size shrinks random error, but it does nothing for bias or clustering.
