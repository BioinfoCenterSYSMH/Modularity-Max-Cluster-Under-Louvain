library(MML)

ten_log <- capture.output(ten <- VerifyLouvainExample("ten_cells"), type = "message")
stopifnot(nrow(MMLResults(ten)$scores) == 12L,
          !any(grepl("ARI|adjusted Rand", ten_log)))

hesc_log <- capture.output(result <- withVisible(VerifyLouvainExample("hesc")),
                           type = "message")
fit <- MMLResults(result$value)
stopifnot(!result$visible, nrow(fit$scores) == 975L, nrow(fit$intervals) == 992L,
          identical(fit$recommendation$representative_partition, "P6"))

# Independently count pairs of cells with matching labels to check each message.
shared_pairs <- function(labels) {
    same <- outer(labels, labels, "==")
    same[lower.tri(same)]
}
reference <- shared_pairs(result$value$reference_annotation)
ari <- function(id) {
    same <- shared_pairs(fit$partitions[[id]])
    chance <- sum(reference) * sum(same) / length(same)
    (sum(reference & same) - chance) / ((sum(reference) + sum(same)) / 2 - chance)
}
stopifnot(ari("P8") > ari("P6"),
          any(grepl(sprintf("modularity winner P6 has an adjusted Rand index (ARI) of %.9f",
                            ari("P6")), hesc_log, fixed = TRUE)),
          any(grepl(sprintf("Highest reference ARI = %.9f (P8)", ari("P8")),
                    hesc_log, fixed = TRUE)))
