library(Rssa)
library(microbenchmark)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(RSpectra)
library(PRIMME)
library(irlba)

T <- 12
nT <- 130
N.list <- T * c(5:nT)
N.max <- T * nT
omega <- 1 / T
cos.ts <- ts(cos(2 * pi * omega * 1:N.max), frequency = T)

plot(cos.ts)

decomp <- ssa(cos.ts, kind = "1d-ssa", svd.method = "propack", 
              opts = list(kmax = (N.max + 1) %/% 2), neig = 12)
decomp
plot(decomp, type = "vectors")

#L <- (N.max + 1) %/% 2

bench <- function(ts, signal, N.list, 
                  L = function(N) (N + 1) %/% 2, 
                  neig = function(N) 12, 
                  signal.group = 1:2) {
  N.max <- tail(N.list, n = 1)
  
  propack.eig.max <- c()
  nutrlan.eig.max <- c()
  svd.eig.max <- c()
  propack.time <- list()
  nutrlan.time <- list()
  svd.time <- list()
  nutrlan.recons.rmse <- c()
  propack.recons.rmse <- c()
  svd.recons.rmse <- c()
  
  pb <- txtProgressBar(min = 0, max = N.max, style = 3)
  for (N in N.list)
  {
    #L <- (N + 1) %/% 2
    #neig = 12
    
    svd.time <- append(svd.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "svd", neig = neig(N), 
          L = L(N), force.decompose = TRUE), times = 100)$time))
    propack.time <- append(propack.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "propack", neig = neig(N),
          L = L(N), opts = list(kmax = L(N), maxiter = 1), force.decompose = TRUE), times = 100)$time))
    nutrlan.time <- append(nutrlan.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "nutrlan", neig = neig(N),
          L = L(N), opts = list(kmax = L(N)), force.decompose = TRUE), times = 100)$time))
    
    ts.decomp.svd <- ssa(ts[1:N], 
                             kind = "1d-ssa", 
                             svd.method = "svd", 
                             neig = neig(N), L = L(N))
    ts.decomp.nutrlan <- ssa(ts[1:N], 
                                 kind = "1d-ssa", 
                                 svd.method = "nutrlan",
                                 neig = neig(N), L = L(N),
                             opts = list())
    ts.decomp.propack <- ssa(ts[1:N],
                                 kind = "1d-ssa",
                                 svd.method = "propack",
                                 neig = neig(N), L = L(N),
                             opts = list())
    svd.eig.max <- append(
      svd.eig.max, 
      max(ts.decomp.svd$sigma[-signal.group])
      )
    nutrlan.eig.max <- append(
      nutrlan.eig.max,
      max(ts.decomp.nutrlan$sigma[-signal.group])
      )
    propack.eig.max <- append(
      propack.eig.max,
      max(ts.decomp.propack$sigma[-signal.group])
    )
    
    propack.recons.rmse <- append(
      propack.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.propack, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    nutrlan.recons.rmse <- append(
      nutrlan.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.nutrlan, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    svd.recons.rmse <- append(
      svd.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.svd, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    setTxtProgressBar(pb, N)
  }
  close(pb)
  
  list(svd.time = svd.time, nutrlan.time = nutrlan.time, 
       propack.time = propack.time,
       svd.recons.rmse = svd.recons.rmse, 
       nutrlan.recons.rmse = nutrlan.recons.rmse, 
       propack.recons.rmse = propack.recons.rmse,
       svd.eig.max = svd.eig.max, nutrlan.eig.max = nutrlan.eig.max, 
       propack.eig.max = propack.eig.max)
}

result <- bench(cos.ts, cos.ts, N.list)

#svd.time <- result[[1]]
#nutrlan.time <- result[[2]]
#propack.time <- result[[3]]
#svd.recons.rmse <- result[[4]]
#nutrlan.recons.rmse <- result[[5]]
#propack.recons.rmse <- result[[6]]
#svd.eig.max <- result[[7]]
#nutrlan.eig.max <- result[[8]]

svd.time <- result$svd.time
nutrlan.time <- result$nutrlan.time
propack.time <- result$propack.time
svd.recons.rmse <- result$svd.recons.rmse
nutrlan.recons.rmse <- result$nutrlan.recons.rmse
propack.recons.rmse <- result$propack.recons.rmse
svd.eig.max <- result$svd.eig.max
nutrlan.eig.max <- result$nutrlan.eig.max
propack.eig.max <- result$propack.eig.max

mean(nutrlan.eig.max)

pdf(file = "mediantime_nokmax.pdf")
plot(N.list, unlist(lapply(svd.time, median)) / 1000000, type = "l", 
     col = "red", ylab = "time, ms", xlab = "N", 
     main = "Decomposition execution time (median)")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "blue")
lines(N.list, unlist(lapply(propack.time, median)) / 1000000, col = "orange")
legend(x = "topleft", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "meantime_nokmax.pdf")
plot(N.list, unlist(lapply(svd.time, mean)) / 1000000, type = "l", 
     col = "red", ylab = "time, ms", xlab = "N", 
     main = "Decomposition execution time (mean)")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "blue")
lines(N.list, unlist(lapply(propack.time, median)) / 1000000, col = "orange")
legend(x = "topleft", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "rmse_nokmax.pdf")
plot(N.list, svd.recons.rmse, type = "p", log = "y", 
     ylim = c(min(c(svd.recons.rmse, nutrlan.recons.rmse, propack.recons.rmse)), 
              max(c(svd.recons.rmse, nutrlan.recons.rmse, propack.recons.rmse))),
     col = "red", ylab = "recons.rmse", xlab = "N", 
     main = "RMSE of reconstructed series"
     )
points(N.list, nutrlan.recons.rmse, col = "blue")
points(N.list, propack.recons.rmse, col = "orange")
legend(x = "bottomright", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "eigmax_nokmax.pdf")
plot(N.list, svd.eig.max, type = "p", log = "y", 
     ylim = c(min(c(svd.eig.max, nutrlan.eig.max)), 
              max(c(svd.eig.max, nutrlan.eig.max))),
     col = "red", ylab = "eig.max", xlab = "N", 
     main = "Maximum non-zero eigenvalue"
     )
points(N.list, nutrlan.eig.max, col = "blue")
points(N.list, propack.eig.max, col = "orange")
legend(x = "bottomright", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

T <- 12
nT <- 130
nT.long <- 1300
N.list <- T * c(5:nT)
N.long.list <- T * c(nT:nT.long)
N.max <- T * nT
N.long.max <- T * nT.long
omega <- 1 / T
cos.ts.long <- ts(cos(2 * pi * omega * 1:N.long.max), frequency = T)
cos.noised.ts.long <- cos.ts.long + rnorm(n = N.long.max, sd = 1 / nT.long)
cos.ts <- cos.ts.long[1:N.max]
cos.noised.ts <- cos.ts + rnorm(n = N.max, sd = 1 / nT)

plot(cos.noised.ts, type = "l")

result <- bench(cos.noised.ts, cos.ts, N.list)

svd.time <- result$svd.time
nutrlan.time <- result$nutrlan.time
propack.time <- result$propack.time
svd.recons.rmse <- result$svd.recons.rmse
nutrlan.recons.rmse <- result$nutrlan.recons.rmse
propack.recons.rmse <- result$propack.recons.rmse
#svd.eig.max <- result$svd.eig.max
#nutrlan.eig.max <- result$nutrlan.eig.max
#propack.eig.max <- result$propack.eig.max

decomp <- 
  ssa(cos.ts, kind = "1d-ssa", svd.method = "propack", 
      opts = list(p = 1, maxiter = (N.max + 1) %/% 2), neig = 12)
#decomp$V <- calc.v(decomp, idx = 1:24)
#decomp$nv <- ncol(decomp$V)

plot(decomp, type = "vectors")
plot(decomp, type = "series")
plot(decomp, type = "paired")

nutrlan.time <- microbenchmark(
  (function() {
    decomp <- 
      ssa(cos.noised.ts, kind = "1d-ssa", svd.method = "propack", 
          opts = list(maxiter = (N.max + 1) %/% 2, p = 1), neig = 12)
    #decomp$V <- calc.v(decomp, idx = 1:24)
  })(), times = 100)
print(nutrlan.time, unit = "ms")

pdf(file = "time_cos_noised_1130.pdf")
plot(N.list, unlist(lapply(svd.time, median)) / 1000000, type = "l", 
     col = "red", ylab = "time, ms", xlab = "N", 
     main = "Decomposition execution time (median)")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "blue")
lines(N.list, unlist(lapply(propack.time, median)) / 1000000, col = "orange")
legend(x = "topleft", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "time_cos_noised_1130_lanczos.pdf")
plot(N.list, unlist(lapply(propack.time, median)) / 1000000, type = "l", 
     col = "orange", ylab = "time, ms", xlab = "N", 
     main = "Decomposition execution time (median)")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "blue")
legend(x = "topleft", legend = c("nutrlan", "propack"),
       fill = c("blue", "orange"))
dev.off()

pdf(file = "rmse_cos_noised_1130.pdf")
plot(N.list, svd.recons.rmse, type = "p", log = "y",
     col = "red", ylab = "recons.rmse", xlab = "N", 
     main = "RMSE of reconstructed series"
     )
points(N.list, nutrlan.recons.rmse, col = "blue")
points(N.list, propack.recons.rmse, col = "orange")
legend(x = "topright", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

######
T <- 12
nT <- 130
alpha = 1.5
N.list <- T * c(5:nT)
N.max <- T * nT
omega <- 1 / T
cos.ts <- ts(1 / 500 * cos(2 * pi * omega * 1:N.max), 
             frequency = T)
cos.ts <- ts(cos(2 * pi * omega * 1:N.max) * exp(-alpha * 1:N.max), 
             frequency = 12)

plot(cos.ts)

spec.pgram(cos.ts, detrend = FALSE, taper = 0, log = "no")

decomp <- ssa(cos.ts, neig = 12, kind = "1d-ssa", svd.method = "rspectra", tol = 1e-14)
decomp.time <- microbenchmark(ssa(cos.ts, neig = 12, kind = "1d-ssa", 
                                  svd.method = "nutrlan",
                                  opts = list(p = 1, maxiter = (N.max + 1) %/% 2, tol = 1e-14)), times = 100)
decomp.time <- microbenchmark(ssa(cos.ts, neig = 12, kind = "1d-ssa", svd.method = "primme",
                   tol = 1e-14), times = 100)
decomp.svd.time <- microbenchmark(ssa(cos.ts, neig = 12, kind = "1d-ssa", 
                                      svd.method = "svd"), times = 20)
print(decomp.time, unit = "ms")
print(decomp.svd.time, unit = "ms")
decomp$sigma
plot(decomp, type = "vectors")

bench2 <- function(ts, signal, N.list, 
                  L = function(N) (N + 1) %/% 2, 
                  neig = function(N) 12, 
                  signal.group = 1:2) {
  N.max <- tail(N.list, n = 1)
  
  nutrlan.eig.max <- c()
  primme.eig.max <- c()
  rspectra.eig.max <- c()
  irlba.eig.max <- c()
  
  nutrlan.time <- list()
  primme.time <- list()
  rspectra.time <- list()
  irlba.time <- list()
  
  nutrlan.recons.rmse <- c()
  primme.recons.rmse <- c()
  rspectra.recons.rmse <- c()
  irlba.recons.rmse <- c()
  
  pb <- txtProgressBar(min = 0, max = N.max, style = 3)
  for (N in N.list)
  {
    #L <- (N + 1) %/% 2
    #neig = 12
    
    nutrlan.time <- append(nutrlan.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "nutrlan", neig = neig(N),
          L = L(N), opts = list(tol = 1e-14), force.decompose = TRUE), times = 100)$time))
    #primme.time <- append(primme.time, list(microbenchmark(
    #  ssa(ts[1:N], kind = "1d-ssa", svd.method = "primme", neig = neig(N),
    #      L = L(N), force.decompose = TRUE, tol = 1e-14), times = 100)$time))
    rspectra.time <- append(rspectra.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "rspectra", neig = neig(N),
          L = L(N), force.decompose = TRUE, opts = list(tol = 1e-14)), times = 100)$time))
    irlba.time <- append(irlba.time, list(microbenchmark(
      ssa(ts[1:N], kind = "1d-ssa", svd.method = "irlba", neig = neig(N),
          L = L(N), force.decompose = TRUE, tol = 1e-14), times = 100)$time))
    
    ts.decomp.nutrlan <- ssa(ts[1:N], 
                                 kind = "1d-ssa", 
                                 svd.method = "nutrlan",
                                 neig = neig(N), L = L(N),
                             opts = list(tol = 1e-14))
    #ts.decomp.primme <- ssa(ts[1:N], 
    #                        kind = "1d-ssa",
    #                        svd.method = "primme",
    #                        neig = neig(N), L = L(N),
    #                        tol = 1e-14)
    ts.decomp.rspectra <- ssa(ts[1:N], 
                            kind = "1d-ssa",
                            svd.method = "rspectra",
                            neig = neig(N), L = L(N),
                            opts = list(tol = 1e-14))
    ts.decomp.irlba <- ssa(ts[1:N], 
                            kind = "1d-ssa",
                            svd.method = "irlba",
                            neig = neig(N), L = L(N),
                            tol = 1e-14)
    
    nutrlan.eig.max <- append(
      nutrlan.eig.max,
      max(ts.decomp.nutrlan$sigma[-signal.group])
      )
    #primme.eig.max <- append(
    #  primme.eig.max,
    #  max(ts.decomp.primme$sigma[-signal.group])
    #  )
    rspectra.eig.max <- append(
      rspectra.eig.max,
      max(ts.decomp.rspectra$sigma[-signal.group])
      )
    irlba.eig.max <- append(
      irlba.eig.max,
      max(ts.decomp.irlba$sigma[-signal.group])
      )
    
    nutrlan.recons.rmse <- append(
      nutrlan.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.nutrlan, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    #primme.recons.rmse <- append(
    #  primme.recons.rmse, 
    #  sqrt(mean(
    #    (reconstruct(ts.decomp.primme, 
    #                 groups = list(Signal = signal.group))$Signal -
    #      signal[1:N])^2))
    #  )
    rspectra.recons.rmse <- append(
      rspectra.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.rspectra, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    irlba.recons.rmse <- append(
      irlba.recons.rmse, 
      sqrt(mean(
        (reconstruct(ts.decomp.irlba, 
                     groups = list(Signal = signal.group))$Signal -
          signal[1:N])^2))
      )
    setTxtProgressBar(pb, N)
  }
  close(pb)
  
  list(nutrlan.time = nutrlan.time, primme.time = primme.time, 
       rspectra.time = rspectra.time, irlba.time = irlba.time,
       nutrlan.recons.rmse = nutrlan.recons.rmse, 
       primme.recons.rmse = primme.recons.rmse, 
       rspectra.recons.rmse = rspectra.recons.rmse,
       irlba.recons.rmse = irlba.recons.rmse,
       nutrlan.eig.max = nutrlan.eig.max, primme.eig.max = primme.eig.max, 
       rspectra.eig.max = rspectra.eig.max, irlba.eig.max = irlba.eig.max)
}

result <- bench2(cos.ts, cos.ts, N.list)

nutrlan.time <- result$nutrlan.time
primme.time <- result$primme.time
rspectra.time <- result$rspectra.time
irlba.time <- result$irlba.time

nutrlan.recons.rmse <- result$nutrlan.recons.rmse
primme.recons.rmse <- result$primme.recons.rmse
rspectra.recons.rmse <- result$rspectra.recons.rmse
irlba.recons.rmse <- result$irlba.recons.rmse

nutrlan.eig.max <- result$nutrlan.eig.max
primme.eig.max <- result$primme.eig.max
rspectra.eig.max <- result$rspectra.eig.max
irlba.eig.max <- result$irlba.eig.max

pdf(file = "mediantime_fast.pdf")
plot(N.list, unlist(lapply(rspectra.time, median)) / 1000000, type = "l", 
     col = "blue", ylab = "time, ms", ylim = c(1, 270), xlab = "N", 
     main = "Decomposition execution time (median)", log = "y")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "red")
#lines(N.list, unlist(lapply(rspectra.time, median)) / 1000000, col = "orange")
lines(N.list, unlist(lapply(irlba.time, median)) / 1000000, col = "orange")
legend(x = "topleft", legend = c("rspectra", "nutrlan", "irlba"), 
       fill = c("blue", "red", "orange"))
dev.off()

pdf(file = "meantime_nokmax.pdf")
plot(N.list, unlist(lapply(svd.time, mean)) / 1000000, type = "l", 
     col = "red", ylab = "time, ms", xlab = "N", 
     main = "Decomposition execution time (mean)")
lines(N.list, unlist(lapply(nutrlan.time, median)) / 1000000, col = "blue")
lines(N.list, unlist(lapply(propack.time, median)) / 1000000, col = "orange")
legend(x = "topleft", legend = c("svd", "nutrlan", "propack"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "rmse_fast.pdf")
plot(N.list, nutrlan.recons.rmse, type = "p", log = "y", 
     ylim = c(min(c(nutrlan.recons.rmse, #primme.recons.rmse, 
                    rspectra.recons.rmse, irlba.recons.rmse)), 
              max(c(nutrlan.recons.rmse, #primme.recons.rmse, 
                    rspectra.recons.rmse, irlba.recons.rmse))),
     col = "red", ylab = "recons.rmse", xlab = "N", 
     main = "RMSE of reconstructed series"
     )
points(N.list, rspectra.recons.rmse, col = "blue")
#points(N.list, rspectra.recons.rmse, col = "orange")
points(N.list, irlba.recons.rmse, col = "orange")
legend(x = "bottomright", legend = c("nutrlan", "rspectra", "irlba"), 
       fill = c("red", "blue", "orange"))
dev.off()

pdf(file = "eigmax_fast.pdf")
plot(N.list, nutrlan.eig.max, type = "p", log = "y",
     ylim = c(1e-16, 1e-05),
     #ylim = c(min(c(nutrlan.eig.max, primme.eig.max,
     #               rspectra.eig.max, irlba.eig.max)), 
     #         max(c(nutrlan.eig.max, primme.eig.max,
     #               rspectra.eig.max, irlba.eig.max))),
     col = "red", ylab = "eig.max", xlab = "N", 
     main = "Maximum non-zero eigenvalue"
     )
points(N.list, rspectra.eig.max, col = "blue")
#points(N.list, rspectra.eig.max, col = "orange")
points(N.list, irlba.eig.max, col = "orange")
legend(x = "bottomright", legend = c("nutrlan", "rspectra", "irlba"), 
       fill = c("red", "blue", "orange"))
dev.off()
