# One independent-sample design. Each lineage has its own normalization,
# dispersion estimates and multiple-testing family for each contrast and method.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
check <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
}
check(length(args) == 6L,
      "Usage: lineage_fit.R labels.tsv samples.tsv counts.tsv lengths.tsv outdir workers")
out <- args[5]
check(!file.exists(out) && dir.exists(dirname(out)), "Provide a new output directory under an existing parent")
workers <- suppressWarnings(as.integer(args[6]))
check(grepl("^[1-9][0-9]*$", args[6]) && is.finite(workers), "Invalid worker count")

read_tsv <- function(path, types = "character") {
    x <- read.delim(path, colClasses = types, check.names = FALSE, row.names = NULL,
                    na.strings = character(), quote = "", comment.char = "",
                    fill = FALSE, blank.lines.skip = FALSE, stringsAsFactors = FALSE)
    check(nrow(x) > 0 && !anyDuplicated(names(x)) && !anyNA(x), paste("Invalid table", path))
    x
}
valid <- function(x) {
    all(nzchar(x) & trimws(x) == x & !grepl("[[:cntrl:]]", x))
}
labels <- read_tsv(args[1])
samples <- read_tsv(args[2])
check(identical(names(labels), c("id", "channel", "group")) &&
      valid(labels$id) && !anyDuplicated(labels$id) && valid(labels$channel), "Invalid transcript labels")
assigned <- nzchar(labels$group)
check(all(labels$channel[assigned] == "primary") &&
      all(grepl("^[1-9][0-9]*$", labels$group[assigned])), "Invalid taxon ID or non-primary assignment")
design_id <- function(x) all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x))
check(identical(names(samples), c("sample", "condition")) &&
      design_id(samples$sample) && !anyDuplicated(tolower(samples$sample)) &&
      !any(tolower(samples$sample) == "id") && design_id(samples$condition),
      "Invalid sample sheet")
arms <- unique(samples$condition)
check(!anyDuplicated(tolower(arms)), "Condition labels must be distinct ignoring case")
check(length(arms) >= 2L && min(table(samples$condition)) >= 3L,
      "Provide at least two conditions with three independent samples each")
min_samples <- min(table(samples$condition))
# Use internal factor names so distinct input conditions cannot collide after
# conversion to model coefficients. The first observed condition is the reference.
condition <- factor(samples$condition, levels = arms, labels = paste0("arm", seq_along(arms)))
design <- model.matrix(~condition)

matrix_for <- function(path, lengths = FALSE) {
    x <- read_tsv(path, c("character", rep("numeric", nrow(samples))))
    check(names(x)[1] == "id" && setequal(names(x)[-1], samples$sample) &&
          !anyDuplicated(x$id) && setequal(x$id, labels$id), paste("Mismatched IDs in", path))
    m <- as.matrix(x[match(labels$id, x$id), samples$sample, drop = FALSE])
    rownames(m) <- labels$id
    check(all(is.finite(m)), paste("Non-finite values in", path))
    if (lengths) {
        check(all(m > 0), "Effective lengths must be positive")
    } else {
        check(all(m >= 0 & m <= .Machine$integer.max), "Counts outside the supported range")
    }
    m
}
counts <- matrix_for(args[3])
eff <- matrix_for(args[4], lengths = TRUE)
# Some benchmark drivers invoke R directly. Compare unrounded profiles only
# when totals agree. Equal counts or equal lengths alone are insufficient.
totals <- colSums(counts)
for (j in which(duplicated(totals))) {
    for (i in which(totals[seq_len(j - 1L)] == totals[j])) {
        check(!identical(counts[, i], counts[, j]) || !identical(eff[, i], eff[, j]),
              paste("Identical count and effective-length profiles for", samples$sample[i], "and", samples$sample[j]))
    }
}
counts <- round(counts)

fit_group <- function(ix) {
    group <- labels$group[ix[1]]
    keep <- ix[rowSums(counts[ix, , drop = FALSE] >= 10) >= min_samples]
    info <- function(reason) {
        data.frame(group, selected = length(ix), eligible = length(keep),
                   fitted = as.integer(reason == "ok"), reason)
    }
    if (length(keep) < 20L) return(list(info = info("few_eligible"), tests = NULL))
    y <- counts[keep, , drop = FALSE]
    # The default median ratio uses only rows positive across all libraries.
    if (sum(rowSums(y == 0) == 0) < 10L) return(list(info = info("few_normalizers"), tests = NULL))
    len <- eff[keep, , drop = FALSE]
    centered <- exp(log(len) - rowMeans(log(len)))
    check(all(is.finite(centered) & centered > 0), "Invalid length factors")
    data <- data.frame(condition, row.names = colnames(y))
    dds <- DESeqDataSetFromMatrix(y, data, ~condition)
    dds <- estimateSizeFactors(dds, normMatrix = centered)
    offset <- log(normalizationFactors(dds))
    check(all(is.finite(offset)), "Invalid fitted normalization factors")
    dds <- DESeq(dds, fitType = "mean", minReplicatesForReplace = Inf, quiet = TRUE)
    z <- DGEList(counts = y)
    z$offset <- offset + mean(log(colSums(y)))
    model <- glmQLFit(z, design = design, robust = TRUE, abundance.trend = FALSE, legacy = FALSE)
    results_by_arm <- lapply(seq_along(arms)[-1], function(j) {
        w <- results(dds, contrast = c("condition", levels(condition)[j], levels(condition)[1]),
                     independentFiltering = FALSE)
        q <- glmQLFTest(model, coef = j)$table
        check(identical(rownames(w), rownames(y)) && identical(rownames(q), rownames(y)),
              "The model changed transcript IDs")
        emit <- function(method, lfc, p) {
            ok <- is.finite(p)
            check(any(ok) && !any(is.infinite(p)) && all(p[ok] >= 0 & p[ok] <= 1) &&
                  all(is.finite(lfc[ok])), "Invalid model results")
            adj <- rep(NA_real_, length(p))
            adj[ok] <- p.adjust(p[ok], method = "BH")
            data.frame(id = rownames(y), group, contrast = arms[j], method, lfc, p, adj)
        }
        rbind(emit("Wald", w$log2FoldChange, w$pvalue), emit("QL", q$logFC, q$PValue))
    })
    list(info = info("ok"), tests = do.call(rbind, results_by_arm))
}

groups <- split(which(assigned), labels$group[assigned])
workers <- if (.Platform$OS.type == "windows") 1L else min(workers, max(1L, length(groups)))
fits <- parallel::mclapply(groups, fit_group, mc.cores = workers)
for (i in seq_along(fits)) {
    z <- fits[[i]]
    if (inherits(z, "try-error")) stop("Fit failed for taxon ", names(groups)[i], ": ", z)
    check(is.list(z) && nrow(z$info) == 1 && z$info$group == names(groups)[i] &&
          (if (z$info$fitted) nrow(z$tests) == 2 * z$info$eligible * (length(arms) - 1L)
           else is.null(z$tests)), "Worker returned an incomplete fit")
}
check(dir.create(out, showWarnings = FALSE), "Cannot create a new output directory")
save_table <- function(name, key, headers) {
    tab <- do.call(rbind, lapply(fits, "[[", key))
    path <- file.path(out, name)
    if (is.null(tab)) writeLines(headers, path)
    else write.table(tab, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
save_table("groups.tsv", "info", "group\tselected\teligible\tfitted\treason")
save_table("tests.tsv", "tests", "id\tgroup\tcontrast\tmethod\tlfc\tp\tadj")
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
