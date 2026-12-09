# Does a linear combination of two "clean-control" GWAS recover the population-control GWAS?
#   A = target disease (e.g. atrial fibrillation), E = exclusion endpoint (any disease in A's chapter, A included)
#   reported:  b_A = log-OR(A cases vs clean controls C),  b_E = log-OR(E cases vs C)
#   wanted:    b_pop = log-OR(A cases vs everyone without A)
#   first-order identity:  b_pop ~ b_A * (1 + w*p/(1-p)) - b_E * w/(1-p),
#     p = n_A / n_E,  w = n_X / (n_X + n_C),  X = E cases without A
set.seed(20261208)
N <- 400000L; M <- 400L
maf <- runif(M, 0.05, 0.5)
G <- matrix(rbinom(N * M, 2L, rep(maf, each = N)), N, M)
bA <- rnorm(M, 0, 0.05); bO <- 0.5 * bA + rnorm(M, 0, 0.05)        # effects on two correlated liabilities
gA <- as.numeric(G %*% bA); gO <- as.numeric(G %*% bO)
e1 <- rnorm(N); e2 <- 0.3 * e1 + sqrt(1 - 0.09) * rnorm(N)
A <- (gA - mean(gA) + e1) > qnorm(1 - 0.127)                         # 12.7% prevalence (FinnGen AF)
O <- (gO - mean(gO) + e2) > qnorm(1 - 0.45)                          # other disease in the chapter
E <- A | O; C <- !E; X <- E & !A
cat(sprintf("n_A=%d n_E=%d n_X=%d n_C=%d | share of non-cases removed w=%.3f\n", sum(A), sum(E), sum(X), sum(C), sum(X) / sum(!A)))
lor <- function(case, ctrl) { fc <- colMeans(G[case, , drop = FALSE]) / 2; f0 <- colMeans(G[ctrl, , drop = FALSE]) / 2; qlogis(fc) - qlogis(f0) }
b_pop <- lor(A, !A); b_A <- lor(A, C); b_E <- lor(E, C)
p <- sum(A) / sum(E); w <- sum(X) / (sum(X) + sum(C))
b_corr <- b_A * (1 + w * p / (1 - p)) - b_E * w / (1 - p)
rep1 <- function(lbl, x) { f <- lm(x ~ b_pop); cat(sprintf("%-38s slope %.3f  intercept %+.4f  r %.4f  RMSE %.4f\n", lbl, coef(f)[2], coef(f)[1], cor(x, b_pop), sqrt(mean((x - b_pop)^2)))) }
rep1("clean-control estimate vs population:", b_A)
rep1("corrected estimate vs population:", b_corr)
# what the exclusion does to a genetic correlation: correlate effects on A with effects on a second disease in the chapter
b_O_pop <- lor(O, !O)
cat(sprintf("cor(effects on A, effects on other disease): population controls %.3f | A with clean controls %.3f | corrected %.3f\n",
            cor(b_pop, b_O_pop), cor(b_A, b_O_pop), cor(b_corr, b_O_pop)))
