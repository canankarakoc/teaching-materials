# Field sampling simulator: Meadow wildflowers
# A 90 m x 100 m field. A footpath runs north-south near the west edge;
# a stream runs along the east edge.

## 1. Build the population --------------------------------
set.seed(2026)
N <- 1500

# Where each individual lives (metres)
x <- runif(N, 0, 90)          # 0 = west edge, 90 = stream
y <- runif(N, 0, 100)

# Which species
species_pool <- c("Yarrow", "Red clover", "Buttercup", "Oxeye daisy")
abundance <- 0.7^(0:3)      # relative abundance of each species
species <- sample(species_pool, N, replace = TRUE, prob = abundance)

# Plant height (cm), changing by 12 cm from west edge to stream
height <- rnorm(N, mean = 40 + 12 * (x / 90 - 0.5), sd = 8)

# Infection with rust fungus
p_sick <- 0.15
sick <- runif(N) < p_sick

field <- data.frame(x, y, species, height, sick)
head(field)
plot(field$x, field$y, col = factor(field$species), pch = 19, cex = 0.5,
     xlab = "metres east", ylab = "metres north", asp = 1)

## 2. Go sampling ------------------------------------------
# Simple random sample: everyone has the same chance
draw_sample <- function() sample(N, 50)
set.seed(1)
samp <- field[draw_sample(), ]
n <- nrow(samp)
points(samp$x, samp$y, cex = 1.4, lwd = 2)

## 3. Estimate, and compare with the truth -----------------
est <- mean(samp$height)
se  <- sd(samp$height) / sqrt(n)
ci  <- est + c(-1, 1) * qt(0.975, df = n - 1) * se
c(true = mean(field$height), estimate = est, lower = ci[1], upper = ci[2])

p_hat <- mean(samp$sick)                       # share infected
p_hat + c(-1, 1) * 1.96 * sqrt(p_hat * (1 - p_hat) / n)
mean(field$sick)                               # true share

round(table(samp$species) / n, 3)              # sample composition
round(table(field$species) / N, 3)             # true composition

brks <- pretty(field$height, 30)
hist(field$height, breaks = brks, freq = FALSE, col = "grey85",
     border = "white", main = "", xlab = "Plant height (cm)")
hist(samp$height, breaks = brks, freq = FALSE, add = TRUE,
     col = adjustcolor("firebrick", 0.5), border = "white")
abline(v = mean(field$height), lwd = 3)
abline(v = est, lwd = 3, col = "firebrick")

## 4. Repeat the fieldwork 100 times --------------------
truth <- mean(field$height)
reps <- replicate(100, {
  s <- field[draw_sample(), ]
  m <- mean(s$height)
  h <- qt(0.975, nrow(s) - 1) * sd(s$height) / sqrt(nrow(s))
  c(estimate = m, lower = m - h, upper = m + h)
})
covered <- reps["lower", ] <= truth & reps["upper", ] >= truth
mean(covered, na.rm = TRUE)       # share of intervals that caught the truth
mean(reps["estimate", ]) - truth  # bias

k <- min(100, ncol(reps))
plot(NA, xlim = range(reps[2:3, 1:k], na.rm = TRUE), ylim = c(1, k),
     xlab = "95% confidence interval", ylab = "sample")
segments(reps["lower", 1:k], 1:k, reps["upper", 1:k], 1:k,
         col = ifelse(covered[1:k], "darkgreen", "red"))
abline(v = truth, lwd = 2)
hist(reps["estimate", ], main = "Sampling distribution", xlab = "estimate")

## 5. Analyse the file you downloaded -------------------
# Put the CSV in your working folder, or use read.csv(file.choose())
mine <- read.csv("field_meadow_pop2026_random_sample1.csv")
str(mine)
n <- nrow(mine)
mean(mine$height_cm)
t.test(mine$height_cm)$conf.int  # 95% CI for the mean
binom.test(sum(mine$infected), n)$conf.int  # 95% CI for the share infected
table(mine$species)
hist(mine$height_cm, main = "", xlab = "Plant height (cm)")
plot(mine$x_m, mine$height_cm, xlab = "metres east", ylab = "Plant height (cm)")

# The repeats file: one sample per value of rep
all_reps <- read.csv("field_meadow_pop2026_random_repeats100.csv")
ests <- tapply(all_reps$height_cm, all_reps$rep, mean)
hist(ests, main = "Sampling distribution", xlab = "mean plant height (cm)")
