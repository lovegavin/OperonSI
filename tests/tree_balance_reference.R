stopifnot(as.character(getRversion()) == "4.3.3", as.character(packageVersion("ape")) == "5.8.1")
for (line in readLines(commandArgs(trailingOnly=TRUE)[1])) {
    phy <- ape::read.tree(text = line)
    n <- ape::Ntip(phy)
    m <- ape::Nnode(phy)
    phy$edge.length <- rep(1, nrow(phy$edge))
    heights <- ape::node.depth.edgelength(phy)[seq_len(n)]
    children <- split(phy$edge[, 2], phy$edge[, 1])
    binary <- all(lengths(children) == 2)
    cherries <- sum(vapply(children, function(x) length(x) == 2 && all(x <= n), logical(1)))
    out <- c(n, m, sum(heights), cherries, as.integer(binary))
    if (binary && n >= 3) {
        counts <- ape::balance(phy)
        total <- sum(abs(counts[, 1]-counts[, 2]))
        if (n >= 4) {
            text <- capture.output(ape::cherry(phy))
            line <- grep("^Number of cherries:", text, value=TRUE)
            stopifnot(length(line) == 1, as.numeric(sub("^Number of cherries:", "", line)) == cherries)
        }
        out <- c(out, total, total / choose(n-1, 2))
    }
    cat(paste(sprintf("%.17g", out), collapse = "\t"), "\n", sep = "")
}
