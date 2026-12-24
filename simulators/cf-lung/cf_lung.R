# CF lung sampling simulator
# One chronically infected cystic fibrosis lung, sampled three ways.
#
# The model follows the biology:
#   - Bacteria live as micrometre-scale aggregates, not as a lawn, with sizes
#     spanning roughly 10-1000 cells (Darch et al. 2017, doi:10.1128/mBio.00240-17).
#   - Thick mucus and oxygen-consuming neutrophils make airway regions hypoxic
#     (Worlitzsch et al. 2002, doi:10.1172/JCI13870;
#      Kolpen et al. 2010, doi:10.1136/thx.2009.114512).
#   - Bacteria in different lung regions are partly isolated and diverge, so each
#     region holds its own mixture of subpopulations and the mixture in any one
#     region differs from the lung as a whole
#     (Jorth et al. 2015, doi:10.1016/j.chom.2015.07.006).
#   - After intensive therapy the conductive airways are the reservoir that
#     sputum comes from (Bjarnsholt et al. 2009, doi:10.1002/ppul.21011).

## 1. Build the lung ---------------------------------------
set.seed(2026)

regions  <- c("Right upper", "Right middle", "Right lower",
              "Left upper", "Lingula", "Left lower")
n_agg    <- 1200     # aggregates in the whole lung
K        <- 20       # subpopulations present in the lung
mixing   <- 0.10     # 0 = regions fully isolated, 1 = one well-mixed lung
mucus    <- 0.60     # mucus plugging, 0-1
pmn      <- 0.60     # neutrophil density, 0-1
abx      <- 0.50     # antibiotic pressure, 0-1
size_med <- 40       # median aggregate size, cells
size_sd  <- 1.10     # spread of log aggregate size

# Each region has its own mucus load, and oxygen falls as mucus and
# neutrophils rise. Drainage says how well a region clears into sputum.
mucus_r    <- pmin(1, pmax(0, mucus + rnorm(6, 0, 0.18)))
oxygen     <- pmin(1, pmax(0.02, (1 - mucus_r) * (1 - 0.6 * pmn)))
drainage   <- c(1.0, 0.7, 0.45, 1.0, 0.7, 0.45)   # upper lobes drain best
penetration <- oxygen                              # drug reaches oxic tissue

# Each subpopulation is a heritable phenotype: some are resistant.
res_k <- rbinom(K, 1, 0.35)

# Regional mixtures. A few subpopulations dominate each region (Jorth 2015);
# `mixing` pulls every region toward the lung-wide average.
w <- matrix(rgamma(6 * K, shape = 0.30), nrow = 6)
w <- w * exp(matrix(rep(2 * abx * res_k, each = 6), nrow = 6) *
             (1 - penetration))          # resistant types win where drug is weak
w <- w / rowSums(w)
w <- (1 - mixing) * w + mixing * rep(colMeans(w), each = 6)

# Aggregates: which region, which subpopulation, how big, which zone.
region  <- sample(6, n_agg, replace = TRUE, prob = mucus_r / sum(mucus_r))
subpop  <- vapply(region, function(r) sample(K, 1, prob = w[r, ]), integer(1))
cells   <- pmax(2, round(rlnorm(n_agg, log(size_med) + log(1 + mucus_r[region]),
                                size_sd)))
resistant <- res_k[subpop] == 1

# Conductive airways hold the reservoir; the respiratory zone holds the rest.
conductive <- runif(n_agg) < 0.35 + 0.5 * mucus_r[region]

# Hypoxia-adapted aggregates grow poorly on a routine aerobic plate.
anaerobic  <- runif(n_agg) < 0.8 * (1 - oxygen[region])

lung <- data.frame(region = regions[region], subpop, cells,
                   resistant, conductive, anaerobic)
str(lung)

# The truth we are trying to estimate
truth <- c(resistance = mean(lung$resistant),
           subpops    = length(unique(lung$subpop)),
           mean_size  = mean(lung$cells))
truth

# Resistance differs region by region, which is the whole point
round(tapply(lung$resistant, lung$region, mean), 3)

## 2. Go sampling ------------------------------------------
# A colony comes from an aggregate, and big aggregates shed more cells, so
# picks are weighted by aggregate size. That is size-biased sampling.
n <- 50

# Sputum: conductive zone only, and the lobes that drain well are over-represented
sputum_w <- with(lung, cells * conductive * drainage[match(region, regions)])

# Bronchoalveolar lavage: one region, both zones
bal_region <- "Right upper"
bal_w <- with(lung, cells * (region == bal_region))

# Explant dissection: every region, a fixed number of colonies from each
dissect <- function(per_region = 200) {
  unlist(lapply(regions, function(rg) {
    i <- which(lung$region == rg)
    if (!length(i)) return(integer(0))
    sample(i, per_region, replace = TRUE, prob = lung$cells[i])
  }))
}

# A routine culture plate misses most of the hypoxia-adapted aggregates;
# sequencing sees them all.
readout <- "culture"
recover <- if (readout == "culture") ifelse(lung$anaerobic, 0.25, 1) else 1

draw_sample <- function() sample(nrow(lung), n, replace = TRUE,
                                 prob = sputum_w * recover)

set.seed(1)
samp <- lung[draw_sample(), ]

## 3. Estimate, and compare with the truth -----------------
p_hat <- mean(samp$resistant)
p_hat + c(-1, 1) * 1.96 * sqrt(p_hat * (1 - p_hat) / nrow(samp))
truth["resistance"]                       # true share resistant

length(unique(samp$subpop))               # subpopulations found
truth["subpops"]                          # subpopulations present

mean(samp$cells)                          # mean aggregate size in the sample
truth["mean_size"]                        # true mean aggregate size
# The sample mean runs high: a colony is more likely to come from a big
# aggregate, so big aggregates are over-represented.

brks <- pretty(log10(lung$cells), 30)
hist(log10(lung$cells), breaks = brks, freq = FALSE, col = "grey85",
     border = "white", main = "", xlab = "log10 cells per aggregate")
hist(log10(samp$cells), breaks = brks, freq = FALSE, add = TRUE,
     col = adjustcolor("firebrick", 0.5), border = "white")
abline(v = log10(mean(lung$cells)), lwd = 3)
abline(v = log10(mean(samp$cells)), lwd = 3, col = "firebrick")

## 4. Sample the same patient 100 times --------------------
target <- truth["resistance"]
reps <- replicate(100, {
  s <- lung[draw_sample(), ]
  m <- mean(s$resistant)
  h <- 1.96 * sqrt(m * (1 - m) / nrow(s))
  c(estimate = m, lower = m - h, upper = m + h)
})
covered <- reps["lower", ] <= target & reps["upper", ] >= target
mean(covered, na.rm = TRUE)        # share of intervals that caught the truth
mean(reps["estimate", ]) - target  # bias

k <- min(100, ncol(reps))
plot(NA, xlim = range(reps[2:3, 1:k], na.rm = TRUE), ylim = c(1, k),
     xlab = "95% confidence interval", ylab = "sample")
segments(reps["lower", 1:k], 1:k, reps["upper", 1:k], 1:k,
         col = ifelse(covered[1:k], "darkgreen", "red"))
abline(v = target, lwd = 2)
hist(reps["estimate", ], main = "Sampling distribution", xlab = "estimate")

## 5. Why dissection intervals are too narrow --------------
# Colonies picked from one region are not independent observations of the
# lung. How much that costs depends on the intraclass correlation: how much
# of the variation in resistance sits between regions rather than within
# them. A one-way ANOVA over the regions gives it, and subtracting the
# within-region term keeps the noise of finite regions out of the answer.
per_region <- 200
n_g  <- table(lung$region)
p_g  <- tapply(lung$resistant, lung$region, mean)
k    <- length(n_g); Ntot <- sum(n_g)
pbar <- sum(n_g * p_g) / Ntot
msb  <- sum(n_g * (p_g - pbar)^2) / (k - 1)
msw  <- sum(n_g * p_g * (1 - p_g)) / (Ntot - k)
n0   <- (Ntot - sum(n_g^2) / Ntot) / (k - 1)
rho  <- max(0, (msb - msw) / (msb + (n0 - 1) * msw))
deff <- max(1, 1 + (per_region - 1) * rho)
c(icc = rho, design_effect = deff,
  nominal_n = k * per_region,
  effective_n = k * per_region / deff)
# Set mixing to 1 at the top, run again, and the ICC falls to about zero.

## 6. Analyse the file you downloaded -------------------
# Each "Download" button on the page saves a CSV with one row per colony:
# colony, region, zone, aggregate, subpopulation, resistant, aggregate_cells.
# Put the file in your working folder, or use read.csv(file.choose()).
mine <- read.csv("cf_patient2026_sputum_culture_sample1.csv")
str(mine)
n <- nrow(mine)
binom.test(sum(mine$resistant), n)$conf.int  # 95% CI for the share resistant
t.test(mine$aggregate_cells)$conf.int        # 95% CI for mean aggregate size
hist(log10(mine$aggregate_cells), main = "", xlab = "log10 cells per aggregate")
table(mine$region, mine$zone)                # where the colonies came from
length(unique(mine$aggregate))               # distinct aggregates picked
length(unique(mine$subpopulation))           # subpopulations found

# With a dissection file, colonies from one region are clustered.
# Treat the region as the unit:
# p_region <- tapply(mine$resistant, mine$region, mean)
# t.test(p_region)$conf.int
# or a mixed model, if lme4 is installed:
# lme4::glmer(resistant ~ 1 + (1 | region), family = binomial, data = mine)

# The repeats file: one sample per value of rep
all_reps <- read.csv("cf_patient2026_sputum_culture_repeats100.csv")
ests <- tapply(all_reps$resistant, all_reps$rep, mean)
hist(ests, main = "Sampling distribution", xlab = "share resistant")
