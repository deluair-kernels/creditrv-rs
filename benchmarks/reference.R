mode <- "scores" %in% commandArgs(trailingOnly=TRUE)
path <- if (mode) "target/quotes.bin" else "target/discounts.bin"
bytes <- file.size(path)
data <- readBin(path, "double", bytes/8, endian="little")
m <- length(data)/if (mode) 360 else 120
plane <- function(i) do.call(rbind, lapply(0:3, function(j) {
    index <- (j*(1+2*mode)+i)*m*30+seq_len(m*30)
    matrix(data[index], m)
}))
x <- plane(0)
if (mode) { fitted <- plane(1); w <- plane(2) }
scores <- function(x) {
    e <- x-fitted
    s <- rowSums(w)
    z <- e-rowSums(e*w)/s
    z/sqrt(rowSums(w*z*z)/s)
}
ladder <- function(x) {
    p <- u <- v <- matrix(0, nrow(x), ncol(x))
    a <- b <- c <- numeric(nrow(x))
    for (i in seq_len(ncol(x))) {
        d <- x[,i]
        td <- i*d
        ttd <- i*td
        a <- a+d
        b <- b+td
        c <- c+ttd
        rate <- (1-d)/a
        p[,i] <- rate
        u[,i] <- rate*b+td
        v[,i] <- rate*c+ttd
    }
    list(p,u,v)
}
kernel <- if (mode) scores else ladder
for (run in 1:11) {
    start <- proc.time()[["elapsed"]]
    for (iter in 1:256) out <- kernel(x)
    elapsed <- proc.time()[["elapsed"]]-start
    if (run>2) cat(elapsed,"\n")
}
writeBin(as.vector(unlist(out)), "target/r.bin", endian="little")
