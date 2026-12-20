################################################################################
# Full MR run (STATUS aim 5 item 5), step c: cis-eQTL MR (Wald / IVW) and      #
# colocalisation for one exposure x chromosome x group of outcomes.            #
# Same method as the pilot's 04c_pilot_mr_coloc.R (see its header: genes with  #
# a SNP at p < 1e-6; instruments in +-500 kb, LD panel, FRQ 0.01-0.99,          #
# palindromic 0.4-0.6 dropped; grid p {5e-8, 1e-6} x clumping r2 {0.001, 0.01, #
# 0.1}, main setting p < 5e-8, r2 < 0.01; Wald / IVW fixed (k <= 3) /          #
# multiplicative random (k > 3); coloc.abf default priors at +-500 kb and      #
# +-1 Mb). Changes from the pilot:                                             #
#   - any exposure id of mr_lib.R; exposure sdY = 1 for MetaBrain (standardised#
#     betas), estimated by coloc for GTEx;                                     #
#   - outcome coloc settings from 05a's info/<id>.tsv: cc (s if known), quant  #
#     with sdY = 1 (SD-scale outcomes), or quant with sdY estimated from       #
#     varbeta, MAF (exposure FRQ) and N; coloc skipped when the outcome has    #
#     neither sdY nor N (ieaa, eeaa);                                          #
#   - --tag names the outcome group in the output files.                       #
# Output: <out>/<exposure>/chr<c>[_<tag>]_mr.tsv (gene x outcome x p x r2) and  #
#   chr<c>[_<tag>]_coloc.tsv (gene x outcome x window).                        #
# Run through 05c_mr_coloc.sh.                                                 #
################################################################################
suppressMessages({
    library(argparser)
    library(data.table)
    library(coloc)
})
p <- arg_parser("Full MR run: Wald / IVW MR + coloc for one exposure x chromosome")
p <- add_argument(p, "--exposure", help = "exposure id (mr_lib.R: MR_EXPOSURES)")
p <- add_argument(p, "--chr", help = "autosome", type = "integer")
p <- add_argument(p, "--outcomes", help = "comma-separated outcome ids (prepared by 05a)")
p <- add_argument(p, "--tag", help = "outcome-group label for the output file names", default = NA)
p <- add_argument(p, "--work", help = "work dir (05a outputs, tmp)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/full")
p <- add_argument(p, "--exp_dir", help = "harmonised exposures root",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/exposures")
p <- add_argument(p, "--ld", help = "LD panel dir (chrN.bed/bim/fam)",
                  default = "/scratch/users/gsantamaria/test_large_files/gwas_clock/mr/reference/1kg_grch38/EUR")
p <- add_argument(p, "--out", help = "output dir", default = "results/mr/full/mr_coloc")
p <- add_argument(p, "--genes", help = "comma-separated Ensembl IDs to restrict to (testing)", default = NA)
p <- add_argument(p, "--threads", help = "data.table threads", type = "integer", default = 4)
a <- parse_args(p)
setDTthreads(a$threads)
source("scripts/mr/mr_lib.R")

P_GRID <- c(5e-8, 1e-6); R2_GRID <- c(0.001, 0.01, 0.1); WIN_MR <- 5e5; WINS_COLOC <- c(5e5, 1e6)
MAX_CAND <- 300
cn <- a$chr; e <- a$exposure
od <- file.path(a$out, e); dir.create(od, recursive = TRUE, showWarnings = FALSE)
stem <- sprintf("chr%d%s", cn, if (is.na(a$tag)) "" else paste0("_", a$tag))
tmp <- file.path(a$work, "tmp", sprintf("%s_%s", e, stem)); dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()

# ---- data ------------------------------------------------------------------
x <- load_exposure(e, cn, a$exp_dir)
x[, DIST := BP - GENE_POS]
genes <- x[P < max(P_GRID), unique(GENE)]
if (!is.na(a$genes)) genes <- intersect(genes, strsplit(a$genes, ",")[[1]])
x <- x[GENE %chin% genes & abs(DIST) <= max(WINS_COLOC)]
setkey(x, GENE)
oinfo <- rbindlist(lapply(Sys.glob(file.path(a$work, "outcomes", "info", "*.tsv")), fread), fill = TRUE)
outs <- strsplit(a$outcomes, ",")[[1]]
if (length(miss <- setdiff(outs, oinfo$id))) stop("outcomes not prepared by 05a: ", paste(miss, collapse = ", "))
sdY_x <- exposure_sdY(e)
oc <- lapply(setNames(outs, outs), function(o) {
    y <- fread(file.path(a$work, "outcomes", o, sprintf("chr%d.ma", cn)), select = c("SNP", "b", "se", "p", "n"))
    setnames(y, c("ID", "by", "sey", "py", "ny")); setkey(y, ID); y
})
cat(sprintf("%s chr%d: %d genes, %d exposure rows; outcomes %s (%.1f min)\n", e, cn, length(genes), nrow(x),
            paste(outs, collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- instrument candidates + LD (one plink subset per task) ----------------
pal <- function(a1, a2) paste0(a1, a2) %chin% c("AT", "TA", "CG", "GC")
cand <- x[P < max(P_GRID) & IN_LDREF == 1 & abs(DIST) <= WIN_MR & FRQ >= 0.01 & FRQ <= 0.99 &
          !(pal(A1, A2) & FRQ > 0.4 & FRQ < 0.6)]
setorder(cand, GENE, P)
cand <- cand[, head(.SD, MAX_CAND), by = GENE]
fwrite(data.table(unique(cand$ID)), file.path(tmp, "cand.txt"), col.names = FALSE)
plink_q <- function(args) {
    r <- system2("plink", c(args, "--silent", "--threads", "1"), stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(r, "status"))) stop("plink failed: ", paste(tail(r, 5), collapse = "\n"))
}
plink_q(c("--bfile", file.path(a$ld, paste0("chr", cn)), "--extract", file.path(tmp, "cand.txt"),
          "--make-bed", "--out", file.path(tmp, "sub")))
ld_matrix <- function(ids) {
    if (length(ids) < 2) return(matrix(1, 1, 1, dimnames = list(ids, ids)))
    fwrite(data.table(ids), file.path(tmp, "g.txt"), col.names = FALSE)
    plink_q(c("--bfile", file.path(tmp, "sub"), "--extract", file.path(tmp, "g.txt"), "--r2", "square",
              "--write-snplist", "--out", file.path(tmp, "g")))
    m <- as.matrix(fread(file.path(tmp, "g.ld"), header = FALSE))
    s <- fread(file.path(tmp, "g.snplist"), header = FALSE)$V1
    m[is.na(m)] <- 0                       # monomorphic pairs
    dimnames(m) <- list(s, s); m
}
clump <- function(ids, ld, r2) {           # ids sorted by exposure p
    keep <- character(0)
    for (i in ids) if (!length(keep) || all(ld[i, keep] < r2)) keep <- c(keep, i)
    keep
}
mr_est <- function(d) {                    # d: bx, sex, by, sey
    k <- nrow(d); f <- (d$bx / d$sex)^2
    if (k == 1) return(data.table(k = 1L, method = "wald", b = d$by / d$bx, se = d$sey / abs(d$bx),
                                  q_p = NA_real_, f_min = f, f_mean = f))
    w <- d$bx^2 / d$sey^2
    b <- sum(d$bx * d$by / d$sey^2) / sum(w); se <- 1 / sqrt(sum(w))
    q <- sum((d$by - b * d$bx)^2 / d$sey^2)
    if (k > 3) se <- se * max(1, sqrt(q / (k - 1)))
    data.table(k = k, method = if (k > 3) "ivw_mre" else "ivw_fe", b = b, se = se,
               q_p = pchisq(q, k - 1, lower.tail = FALSE), f_min = min(f), f_mean = mean(f))
}

# ---- per gene --------------------------------------------------------------
res_mr <- list(); res_co <- list()
for (g in genes) {
    xg <- x[.(g)]
    cg <- cand[GENE == g]
    ld <- if (nrow(cg)) ld_matrix(cg$ID) else NULL
    if (!is.null(ld)) cg <- cg[ID %chin% rownames(ld)]
    for (o in outs) {
        y <- oc[[o]]
        # MR grid
        co <- cg[ID %chin% y$ID]
        for (pt in P_GRID) for (r2 in R2_GRID) {
            ids <- co[P < pt, ID]
            if (!length(ids)) next
            ins <- clump(ids, ld, r2)
            d <- merge(co[ID %chin% ins, .(ID, bx = BETA, sex = SE)], y[.(ins), .(ID, by, sey)], by = "ID")
            est <- mr_est(d)
            res_mr[[length(res_mr) + 1]] <- data.table(gene = g, symbol = xg$SYMBOL[1], outcome = o, p_thr = pt,
                                                       r2_thr = r2, n_cand = length(ids), est,
                                                       top_id = ins[1], instruments = paste(ins, collapse = ";"))
        }
        # coloc
        info <- oinfo[id == o]
        for (w in WINS_COLOC) {
            z <- merge(xg[abs(DIST) <= w, .(ID, BETA, SE, FRQ, N)], y, by = "ID")
            z <- unique(z, by = "ID")[SE > 0 & sey > 0 & FRQ > 0 & FRQ < 1]
            if (nrow(z) < 50 || min(xg[abs(DIST) <= w, P]) > max(P_GRID)) next
            d1 <- list(snp = z$ID, beta = z$BETA, varbeta = z$SE^2, MAF = pmin(z$FRQ, 1 - z$FRQ),
                       N = median(z$N), type = "quant")
            if (!is.na(sdY_x)) d1$sdY <- sdY_x
            n_y <- suppressWarnings(median(z$ny, na.rm = TRUE))
            if (info$type == "quant" && is.na(info$sdY) && is.na(n_y)) next   # no sdY, no N: not testable
            d2 <- list(snp = z$ID, beta = z$by, varbeta = z$sey^2, type = info$type)
            if (!is.na(n_y)) d2$N <- n_y
            if (info$type == "cc") { if (!is.na(info$s)) d2$s <- info$s
            } else if (!is.na(info$sdY)) d2$sdY <- info$sdY else d2$MAF <- d1$MAF
            r <- NULL                       # coloc.abf prints its summary: captured, not logged
            invisible(capture.output(r <- tryCatch(suppressMessages(suppressWarnings(coloc.abf(d1, d2))),
                                                   error = function(err) NULL)))
            if (is.null(r)) next
            s <- as.data.table(r$results)
            top <- s[which.max(SNP.PP.H4)]
            res_co[[length(res_co) + 1]] <- data.table(gene = g, symbol = xg$SYMBOL[1], outcome = o, window = w,
                                                       nsnps = r$summary[["nsnps"]],
                                                       PP0 = r$summary[["PP.H0.abf"]], PP1 = r$summary[["PP.H1.abf"]],
                                                       PP2 = r$summary[["PP.H2.abf"]], PP3 = r$summary[["PP.H3.abf"]],
                                                       PP4 = r$summary[["PP.H4.abf"]],
                                                       top_snp = top$snp, top_snp_pp4 = top$SNP.PP.H4)
        }
    }
}
mr <- rbindlist(res_mr); co <- rbindlist(res_co)
if (!ncol(mr)) mr <- data.table(gene = character(0))   # no testable gene on this chromosome
if (!ncol(co)) co <- data.table(gene = character(0))
mr[, `:=`(exposure = e, chr = cn)]; co[, `:=`(exposure = e, chr = cn)]
fwrite(mr, file.path(od, paste0(stem, "_mr.tsv")), sep = "\t", na = "NA", quote = FALSE)
fwrite(co, file.path(od, paste0(stem, "_coloc.tsv")), sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("done: %d MR rows, %d coloc rows, %.1f min\n", nrow(mr), nrow(co),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
