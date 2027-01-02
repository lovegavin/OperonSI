stopifnot(as.character(getRversion()) == "4.3.3", as.character(packageVersion("ape")) == "5.8.1")
mats <- list(eurodist = as.matrix(datasets::eurodist), USArrests = as.matrix(stats::dist(datasets::USArrests)),
             mtcars = as.matrix(stats::dist(datasets::mtcars)), swiss = as.matrix(stats::dist(datasets::swiss)),
             states = as.matrix(stats::dist(datasets::state.x77)))
modes <- c("average", "complete", "single", "ward.D2", "average")
for (i in seq_along(mats)) {
    m <- mats[[i]]
    labels <- rownames(m)
    dimnames(m) <- list(sprintf("T%03d", seq_along(labels)), sprintf("T%03d", seq_along(labels)))
    h <- stats::hclust(stats::as.dist(m), method = modes[i])
    tree <- ape::write.tree(ape::as.phylo(h), digits = 17)
    cat(paste(c(names(mats)[i], modes[i], tree, paste(labels, collapse = "|"),
                sprintf("%.17g", as.vector(t(m)))), collapse = "\t"), "\n", sep = "")
}
