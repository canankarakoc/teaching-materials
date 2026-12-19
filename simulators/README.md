# Simulators

Interactive browser simulations for teaching statistics through biology. Each one is a single self-contained `index.html` with no installation: open it in any modern browser. Each simulator shows R code beside the visuals that reproduces the current settings, so students connect what they see to the code they will write.

R's random numbers differ from the browser's, so the R code reproduces the same model and the same patterns, not the exact same values.

## Field sampling · `field-sampling/`

A stand-in for large-scale fieldwork. Students build a population of meadow wildflowers, ground beetles or frogs on a 90 × 100 m field with a footpath and a stream, then sample it and compare their estimates with the true values.

- Population: size, spatial pattern (scattered, clumped, denser near the stream), number of species and evenness, a trait that can change toward the stream, and disease prevalence (anywhere or concentrated near the stream)
- Sampling: simple random, a convenience sample near the footpath, or quadrats
- Results: estimates with 95% confidence intervals against the truth, trait distributions, species composition, density from quadrats
- Repeated sampling: interval coverage, bias and the sampling distribution over 20, 100 or 500 repeats
- Four built-in exercises: sample size, footpath bias, quadrats in a clumped population, and a rare disease
- `field_sampling.R`: the R code for the default settings, in base R

## Planned

- Bacteria in a bottle
- Lungs
