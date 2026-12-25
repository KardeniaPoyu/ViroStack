# Made reference.json with mgcv and sandwich (both GPL): Rscript reference.R EXAMPLE_FOLDER > reference.json
# Not part of the tests. The two-lines test is written here from Simonsohn 2018, apart from shape.py.
suppressMessages({library(mgcv); library(sandwich)})
folder <- commandArgs(TRUE)[1]
read <- function(name) read.table(file.path(folder, name), sep = "\t", header = TRUE, row.names = 1)
counts <- read("abundance.tsv"); e <- read("groups.tsv")[colnames(counts), ]
y <- colSums(counts > 0); x <- (rank(e$ph) - 0.5) / length(y)
lines_at <- function(at, ...) {
  one <- function(before) {
    d <- data.frame(y, low = ifelse(before, x - at, 0), high = ifelse(before, 0, x - at), jump = as.numeric(!before), ...)
    fit <- lm(y ~ ., d); c(coef(fit) / sqrt(diag(vcovHC(fit, type = "HC3"))), left = df.residual(fit))
  }
  a <- one(x <= at); b <- one(x < at)
  c(a["low"], b["high"], a["left"])
}
middle <- sort(x)[length(x) %/% 2 + 1]
fit <- gam(y ~ s(x, bs = "cr")); hat <- predict(fit, se.fit = TRUE)
inside <- x > quantile(x, .1) & x < quantile(x, .9)
flat <- x[inside & hat$fit + hat$se.fit >= max(hat$fit[inside])]
m <- abs(lines_at(median(flat)))
at <- quantile(flat, m[2] / (m[1] + m[2]), type = 1)
peak <- lines_at(at)
curve <- summary(lm(y ~ x + I((x - 0.5)^2)))
num <- function(...) paste(format(c(...), digits = 12), collapse = ", ")
cat("{\n",
    '"curve": [', num(curve$adj.r.squared, curve$fstatistic[1]), "],\n",
    '"slopes": [', num(lines_at(middle)), "],\n",
    '"slopes_beyond_place": [', num(lines_at(middle, lat = e$lat, lon = e$lon)), "],\n",
    '"peak": [', num(at, 2 * pt(-abs(peak[1:2]), peak[3]), range(e$ph[x %in% flat])), "]\n}\n", sep = "")
