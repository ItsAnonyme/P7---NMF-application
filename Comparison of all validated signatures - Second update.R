###############################################################################
# Compare the NMF signatures with COSMIC SBS reference signatures
#
# Needs (all in the working directory):
#   Breast_Liver_data.RData       the data (only the 96 channel names are used)
#   frobenius_nmf_results.rds     written by nmf_update_rules.R (loss_type "frobenius")
#   kl_nmf_results.rds            written by nmf_update_rules.R (loss_type "kl")
#   COSMIC_v3.6_SBS_GRCh37.txt    COSMIC SBS reference matrix (96 channels x signatures),
#                                 from https://cancer.sanger.ac.uk/signatures/downloads/
#                                 (GRCh37, whole-genome version; use the "_exome" file for exomes)
#   tissue_files/                 the tissue-distribution data files downloaded from the COSMIC
#                                 signature pages ("Download tissue distribution data"),
#                                 e.g. v3.2_SBS16_TISSUE.txt
#
# Which COSMIC signatures are compared ("tracked signatures")
#   * every signature whose tissue file links it to breast or liver cancer (rules below), plus
#   * the signatures listed in extra_signatures.
#   Nothing else is used: all matches, tables and plots below only involve tracked signatures.
#
# What it does
#   0. tissue table: counts per signature and why it is (not) linked, written to cosmic_tissue_table.csv
#   1. best tracked COSMIC matches (cosine similarity) of every component, for ALL update rules
#   2. best cosine of any component to each tracked signature, per loss and update rule
#   2b. each component rebuilt as a non-negative combination of the tracked signatures
#   3. the same as 2 for every random restart (needs the restart signatures stored by nmf_update_rules.R)
#   4. plots (compare_cosmic.pdf): components vs best tracked match for ALL update rules, and boxplots
###############################################################################
data_path    <- "H:/AAU - Uni/Projects/P7 Non-Negative Matrix Factorization/Application/Breast_Liver_data.RData"
cosmic_file  <- "H:/AAU - Uni/Projects/P7 Non-Negative Matrix Factorization/Application/COSMIC_v3.6_SBS_GRCh37.txt"
result_files <- c(Frobenius = "frobenius_nmf_results.rds", KL = "kl_nmf_results.rds")

tissue_dir       <- "H:/AAU - Uni/Projects/P7 Non-Negative Matrix Factorization/Application/Tissue_files"
# A signature is linked to breast (liver) cancer if, in its tissue file, ...
min_samples      <- 20          # ... at least this many samples are breast (liver) samples, OR
min_fraction     <- 0.5         # ... at least this fraction of ALL samples in the file are breast (liver)
#     samples (catches signatures with a small file) ...
min_count_for_fraction <- 3     # ... but the fraction rule needs at least this many breast (liver) samples
#     (set to 1 to disable this floor).
# Every row of a tissue file is one tumour of COSMIC's reference data in which the signature had >= 10
# mutations attributed and reconstruction accuracy > 0.9. Breast = Cancer.Types starting with "Breast",
# liver = "Liver-HCC".
extra_signatures <- c("SBS22a", "SBS40a", "SBS90", "SBS98", "SBS101") # signatures to track in addition, e.g. c("SBS22a", "SBS24")

# signatures the COSMIC website lists as possible sequencing artefacts (flagged in the table)
artefacts <- c("SBS27", "SBS43", paste0("SBS", 45:60), "SBS95")

## ---- Load -------------------------------------------------------------------
load(data_path); chan <- colnames(data)
cos <- read.delim(cosmic_file, check.names = FALSE); rownames(cos) <- cos$Type
stopifnot(all(chan %in% rownames(cos)))
C <- as.matrix(cos[chan, -1, drop = FALSE]); C <- sweep(C, 2, colSums(C), "/")   # 96 x signatures
cosine <- function(A, B) {                      # A: p x a, B: p x b  ->  a x b matrix of cosine similarities
  An <- sweep(A, 2, sqrt(colSums(A^2)), "/"); Bn <- sweep(B, 2, sqrt(colSums(B^2)), "/")
  crossprod(An, Bn)
}
res <- lapply(result_files, readRDS)
r <- ncol(res[[1]]$fits[[1]]$W)
cat(sprintf("Rank r = %d; COSMIC file %s (%d signatures)\n\n", r, cosmic_file, ncol(C)))

## ---- 0. Tissue links from the tissue files ----------------------------------
read_tissue_file <- function(f) {
  d <- read.delim(f, comment.char = "#", stringsAsFactors = FALSE)
  is_b <- grepl("^Breast", d$Cancer.Types); is_l <- d$Cancer.Types == "Liver-HCC"
  data.frame(signature = sub(".*(SBS[0-9]+[a-z]?)_TISSUE.*", "\\1", basename(f)),
             n_samples = nrow(d), n_breast = sum(is_b), n_liver = sum(is_l),
             stringsAsFactors = FALSE)
}
tissue_files <- if (dir.exists(tissue_dir)) list.files(tissue_dir, pattern = "SBS.*TISSUE.*\\.txt$", full.names = TRUE) else character(0)
if (length(tissue_files) == 0)
  stop("No tissue files found in '", tissue_dir, "'. Download the tissue distribution data of the signatures ",
       "from their COSMIC pages into that folder (file names like v3.2_SBS16_TISSUE.txt).")
tt <- do.call(rbind, lapply(tissue_files, read_tissue_file))
if (any(duplicated(tt$signature))) {
  warning("More than one tissue file for: ", paste(unique(tt$signature[duplicated(tt$signature)]), collapse = ", "), "; using the first.")
  tt <- tt[!duplicated(tt$signature), ]
}
fb <- tt$n_breast / tt$n_samples; fl <- tt$n_liver / tt$n_samples
by_count_b <- tt$n_breast >= min_samples;  by_count_l <- tt$n_liver >= min_samples
by_frac_b  <- fb >= min_fraction & tt$n_breast >= min_count_for_fraction
by_frac_l  <- fl >= min_fraction & tt$n_liver  >= min_count_for_fraction
tt$frac_breast <- round(fb, 2); tt$frac_liver <- round(fl, 2)
tt$breast_linked <- by_count_b | by_frac_b; tt$liver_linked <- by_count_l | by_frac_l
tt$linked_by <- sapply(seq_len(nrow(tt)), function(i) {
  out <- c(if (by_count_b[i]) "breast:count", if (!by_count_b[i] && by_frac_b[i]) "breast:fraction",
           if (by_count_l[i]) "liver:count",  if (!by_count_l[i] && by_frac_l[i]) "liver:fraction")
  if (length(out)) paste(out, collapse = " ") else "-"
})
linked <- tt$signature[tt$breast_linked | tt$liver_linked]
unknown <- setdiff(union(tt$signature, extra_signatures), colnames(C))
if (length(unknown) > 0) warning("Not in the COSMIC file and ignored: ", paste(unknown, collapse = ", "))
targets <- intersect(union(linked, extra_signatures), colnames(C))
if (length(targets) == 0) stop("No tracked signatures: none is linked to breast/liver and extra_signatures is empty.")

# one table with every signature that has a file, plus extras without a file
no_file <- setdiff(extra_signatures, tt$signature)
if (length(no_file) > 0)
  tt <- rbind(tt, data.frame(signature = no_file, n_samples = NA, n_breast = NA, n_liver = NA, frac_breast = NA,
                             frac_liver = NA, breast_linked = NA, liver_linked = NA, linked_by = "no tissue file",
                             stringsAsFactors = FALSE))
tt$tracked <- tt$signature %in% targets
tt$status  <- ifelse(is.na(tt$breast_linked), "tracked: extra, no tissue file",
                     ifelse(tt$breast_linked | tt$liver_linked, paste0("tracked: linked (", tt$linked_by, ")"),
                            ifelse(tt$tracked, "tracked: extra, NOT linked", "not tracked: below thresholds")))
tt$artefact <- tt$signature %in% artefacts
tt <- tt[order(as.integer(sub("SBS([0-9]+).*", "\\1", tt$signature)), tt$signature), ]
op <- options(width = 250)
cat(sprintf("0. Tissue table: %d tissue files, rules: >= %d samples OR >= %.2f of the file's samples (and >= %d samples)\n",
            length(tissue_files), min_samples, min_fraction, min_count_for_fraction))
print(tt[, c("signature", "n_samples", "n_breast", "n_liver", "frac_breast", "frac_liver", "status", "artefact")], row.names = FALSE)
options(op)
cat(sprintf("\n   Tracked signatures (%d): %s\n\n", length(targets), paste(targets, collapse = ", ")))
write.csv(tt, "cosmic_tissue_table.csv", row.names = FALSE)
Ct <- C[, targets, drop = FALSE]                 # the COSMIC signatures used from here on
tag <- sapply(targets, function(s) {
  i <- match(s, tt$signature)
  t <- c(if (isTRUE(tt$breast_linked[i])) "breast", if (isTRUE(tt$liver_linked[i])) "liver")
  if (length(t)) paste(t, collapse = "+") else "extra"
})

## ---- 1. Best tracked COSMIC matches per component, ALL update rules ----------
rows <- list()
for (lname in names(res)) for (m in names(res[[lname]]$fits)) {
  S <- cosine(t(res[[lname]]$fits[[m]]$H), Ct)    # r x tracked signatures
  for (j in seq_len(nrow(S))) {
    o <- order(S[j, ], decreasing = TRUE)[seq_len(min(3, ncol(S)))]
    o <- c(o, rep(NA, 3 - length(o)))
    rows[[length(rows) + 1]] <- data.frame(loss = lname, method = m, component = j,
                                           match1 = colnames(S)[o[1]], cos1 = round(S[j, o[1]], 3), match2 = colnames(S)[o[2]], cos2 = round(S[j, o[2]], 3),
                                           match3 = colnames(S)[o[3]], cos3 = round(S[j, o[3]], 3))
  }
}
match_tab <- do.call(rbind, rows)
cat("1. Best matches among the tracked signatures (every update rule; best run of each rule)\n")
for (lname in names(res)) { cat(sprintf(" %s:\n", lname)); print(match_tab[match_tab$loss == lname, -1], row.names = FALSE) }
cat("\n   Do the update rules of one loss find the same set of best matches?\n")
for (lname in names(res)) {
  mm <- match_tab[match_tab$loss == lname, ]
  sets <- tapply(mm$match1, mm$method, function(v) paste(sort(v), collapse = " "))
  cat(sprintf("   %s: %s\n", lname, if (length(unique(sets)) == 1) "yes, all rules give the same set"
              else paste(names(sets), sets, sep = " = ", collapse = " | ")))
}
write.csv(match_tab, "cosmic_matches.csv", row.names = FALSE)

## ---- 2. Recovery of each tracked signature -----------------------------------
recover <- do.call(rbind, lapply(names(res), function(lname) do.call(rbind, lapply(names(res[[lname]]$fits), function(m) {
  S <- cosine(t(res[[lname]]$fits[[m]]$H), Ct)
  data.frame(loss = lname, method = m, t(round(apply(S, 2, max), 3)), check.names = FALSE)
}))))
cat("\n2. Best cosine similarity of any component to each tracked signature\n")
print(recover, row.names = FALSE)
write.csv(recover, "cosmic_recovery.csv", row.names = FALSE)

## ---- 2b. Each component as a non-negative combination of the tracked signatures ----
nnls_cd <- function(y, A, iters = 3000) {        # min ||y - A w||^2, w >= 0 (coordinate descent)
  w <- rep(0, ncol(A)); AtA <- crossprod(A); Aty <- drop(crossprod(A, y)); d <- diag(AtA)
  for (it in seq_len(iters)) for (j in seq_along(w)) w[j] <- max(0, w[j] + (Aty[j] - sum(AtA[j, ] * w)) / d[j])
  w
}
best_method <- sapply(res, function(x) names(which.min(sapply(x$fits, `[[`, "final_loss"))))
cat("\n2b. Components rebuilt from the tracked signatures (non-negative least squares; best update rule per loss)\n")
for (lname in names(res)) {
  H <- res[[lname]]$fits[[best_method[[lname]]]]$H
  cat(sprintf(" %s (%s):\n", lname, best_method[[lname]]))
  for (j in seq_len(nrow(H))) {
    w <- nnls_cd(H[j, ], Ct); rec <- drop(Ct %*% w)
    keep <- which(w / sum(w) >= 0.05)
    cat(sprintf("   comp %d: cosine of the rebuilt profile %.3f = %s\n", j, cosine(matrix(H[j, ]), matrix(rec))[1, 1],
                paste(sprintf("%s %.0f%%", targets[keep], 100 * w[keep] / sum(w)), collapse = " + ")))
  }
}

## ---- 3. Recovery over random restarts ---------------------------------------
has_sigs <- all(sapply(res, function(x) all(sapply(x$restarts, function(y) !is.null(y$sigs)))))
if (has_sigs) {
  rr <- do.call(rbind, lapply(names(res), function(lname) do.call(rbind, lapply(names(res[[lname]]$restarts), function(m) {
    y <- res[[lname]]$restarts[[m]]
    do.call(rbind, lapply(seq_along(y$sigs), function(i) {
      S <- cosine(t(y$sigs[[i]]), Ct)
      data.frame(loss = lname, method = m, restart = i, final_loss = y$final_loss[i],
                 t(apply(S, 2, max)), check.names = FALSE)
    }))
  }))))
  rr$approach <- paste(rr$loss, rr$method)
  cat("\n3. Median (min) over the restarts of the best cosine to each tracked signature\n")
  agg <- aggregate(rr[, targets, drop = FALSE], list(approach = rr$approach), function(v) sprintf("%.3f (%.3f)", median(v), min(v)))
  print(agg, row.names = FALSE)
  write.csv(rr, "cosmic_recovery_restarts.csv", row.names = FALSE)
} else cat("\n3. Skipped: the .rds files do not contain per-restart signatures (rerun nmf_update_rules.R).\n")

## ---- 4. Plots ---------------------------------------------------------------
cols <- c("#03BCEE", "#010101", "#E32926", "#999999", "#A1CE63", "#EBC6C4")
subs <- factor(sub(".*\\[(.>.)\\].*", "\\1", chan), levels = c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"))
ord  <- order(subs, substr(chan, 1, 1), substr(chan, nchar(chan), nchar(chan)))
colv <- cols[as.integer(subs)]
pdf("compare_cosmic.pdf", width = 10, height = 8)
# one page per loss and update rule: every component (bars) with its best tracked COSMIC signature (line)
for (lname in names(res)) for (m in names(res[[lname]]$fits)) {
  H <- res[[lname]]$fits[[m]]$H
  S <- cosine(t(H), Ct)
  par(mfrow = c(nrow(H), 1), mar = c(2, 4, 1.8, 1), oma = c(0, 0, 2, 0))
  for (j in seq_len(nrow(H))) {
    k <- which.max(S[j, ])
    bp <- barplot(H[j, ord], col = colv[ord], border = NA, names.arg = NA, ylab = paste("Comp.", j),
                  main = sprintf("best tracked match %s [%s] (cosine %.3f)", colnames(S)[k], tag[k], S[j, k]), cex.main = 0.9)
    lines(bp, Ct[ord, k], lwd = 1.4)
  }
  mtext(sprintf("%s, %s: NMF components (bars) vs best tracked COSMIC signature (line)", lname, m), outer = TRUE, font = 2)
}
if (has_sigs) {
  # one panel per tracked signature, 6 panels (2 x 3) per page; one box per approach, dots = single restarts
  par(mfrow = c(2, 3), mar = c(9, 4, 3, 1), oma = c(0, 0, 0, 0))
  for (s in targets) {
    f <- as.formula(paste0("`", s, "` ~ approach"))
    boxplot(f, data = rr, las = 2, ylim = c(0, 1), ylab = "best cosine over components",
            main = sprintf("%s [%s]", s, tag[[s]]), xlab = "", outline = FALSE)
    stripchart(f, data = rr, vertical = TRUE, method = "jitter", add = TRUE, pch = 16, cex = 0.5,
               col = adjustcolor("black", 0.5))
  }
}
dev.off()
cat("\nSaved: cosmic_tissue_table.csv, cosmic_matches.csv, cosmic_recovery.csv, cosmic_recovery_restarts.csv, compare_cosmic.pdf\n")
