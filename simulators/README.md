# Simulators

Interactive browser simulations for teaching statistics through biology. Each one is a single self-contained `index.html` with no installation: open it in any modern browser. Each simulator shows R code beside the visuals that reproduces the current settings, so students connect what they see to the code they will write.

R's random numbers differ from the browser's, so the R code reproduces the same model and the same patterns, not the exact same values.

## Downloading data

Both simulators let students download what they sampled as a CSV file, one row per sampled unit, and analyse it themselves in R or any other tool. There are three files:

- **This sample**: the sample on screen, with the columns an analysis needs (for example the quadrat each plant was in, or the lung region and aggregate each colony came from)
- **All repeats**: every repeated sample in one long file, with a `rep` column, so students can build the sampling distribution and check interval coverage themselves
- **The whole population**: hidden by default, because it gives away the true values

The R code on each page ends with a section that reads the downloaded file.

### Teacher settings

By default the pages hide the true values and every on-screen estimate, interval and repeat summary, so students have to work them out from the file. Add these to the end of the page's address to change that:

- `?answers=show` shows the results on screen. The "Things to try" exercises need this, because they ask students to read coverage and bias off the page
- `?population=show` adds the button that downloads the whole population
- Both: `index.html?answers=show&population=show`

The defaults sit at the top of each page's script (`TEACH`) if you would rather change them there.

## Field sampling · `field-sampling/`

A stand-in for large-scale fieldwork. Students build a population of meadow wildflowers, ground beetles or frogs on a 90 × 100 m field with a footpath and a stream, then sample it and compare their estimates with the true values.

- Population: size, spatial pattern (scattered, clumped, denser near the stream), number of species and evenness, a trait that can change toward the stream, and disease prevalence (anywhere or concentrated near the stream)
- Sampling: simple random, a convenience sample near the footpath, or quadrats
- Results: estimates with 95% confidence intervals against the truth, trait distributions, species composition, density from quadrats
- Repeated sampling: interval coverage, bias and the sampling distribution over 20, 100 or 500 repeats
- Four built-in exercises: sample size, footpath bias, quadrats in a clumped population, and a rare disease
- Downloads: the sample, all repeats, or (if you allow it) the whole population as CSV
- `field_sampling.R`: the R code for the default settings, in base R

## CF lung · `cf-lung/`

A chronically infected cystic fibrosis lung, sampled three ways. Students build the patient, then take a sample and compare their estimates with the true values. The biology is modelled rather than drawn on: bacteria grow as aggregates of tens to thousands of cells, mucus and neutrophils drive regions hypoxic, and each airway region carries its own mixture of subpopulations, so no one region speaks for the lung.

- The patient: number and size of aggregates, number of subpopulations, how much the regions mix, mucus plugging, neutrophil density, antibiotic pressure
- Sampling: sputum (conductive airways of the well-draining lobes only), bronchoalveolar lavage (one region), explant dissection (colonies from each of six regions), read by culture plate or by sequencing
- Results: share resistant and mean aggregate size with 95% confidence intervals against the truth, subpopulations found, and where in the lung the sample actually came from
- Repeated sampling of the same patient: interval coverage, bias and the sampling distribution over 20, 100 or 500 samples
- Five built-in exercises: sputum bias, size-biased sampling, one region against six, the design effect from clustering, and what a culture plate misses
- Downloads: the colonies picked, all repeats, or (if you allow it) every aggregate in the lung as CSV
- `cf_lung.R`: the R code for the default settings, in base R

The page lists the papers each piece of the model comes from.

## Planned

- Bacteria in a bottle
