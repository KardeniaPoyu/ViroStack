# linda() with the covariances of fit.R against linda() as it is: prints the largest differences in the results
# and in the covariances.
suppressPackageStartupMessages(library(MicrobiomeStat))
set.seed(1)
counts <- matrix(rnbinom(480, mu = 30, size = 1), 20, dimnames = list(paste0("f", 1:20), paste0("s", 1:24)))
design <- data.frame(group = rep(c("a", "b", "c"), 8), x0 = factor(rep(1:8, each = 3)), row.names = colnames(counts))
fit <- function() suppressMessages(linda(counts, design, "~ group + x0", feature.dat.type = "count",
                                         is.winsor = TRUE, adaptive = FALSE, verbose = FALSE,
                                         zero.handling = "pseudo-count"))
theirs <- fit()
lines <- readLines(commandArgs(TRUE)[1])
from <- grep("^covariances <-", lines)
to <- grep("^registerS3method", lines)
eval(parse(text = lines[from:to]))
stopifnot(inherits(vcov(lm(matrix(rnorm(20), 10) ~ rnorm(10))), "blocks"))  # it is in place
ours <- fit()
far <- function(a, b) max(abs(as.matrix(a) - as.matrix(b)))
cat(far(theirs$output$groupb[1:6], ours$output$groupb[1:6]),
    far(theirs$covariance$groupb, ours$covariance$groupb), "\n")
