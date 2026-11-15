# f-statistics (D, f4, f3, f4-ratio) for loci with any number of alleles, such as microsatellites (STRs), with the block jackknife


# INPUT
# 1)  .stru format of the Rosenberg lab files (e.g., Pemberton et al. 2013): first line = locus names, then two lines per individual, one allele per line, with five information columns: 1 = individual ID, 2 = population number, 3 = population name,  4 = geographic location, 5 = region, then one column for locus:
#                                         MFD424.TTTA003_1	  GATA23G09_1	  D1S1612
# 795	20	Orcadian	OrkneyIslands	EUROPE	      288	              138	        168
# 795	20	Orcadian	OrkneyIslands	EUROPE	      292	              142	        172

# 2) a genotype table, one row per individual, one column per locus, each cell with the two alleles:
#             ind    pop   D8S1179  TH01     FGA
#             s1     P1    13/14    9.3/9.3  22/24.2
# Allele order does not matter (14/12 = 12/14); "12" alone is read as 12/12 (single = "homozygous") or missing (single = "missing"); empty, NA, 0, ?, -, OL (off-ladder) are missing.


# 3)  Locus positions (optional, for the jackknife blocks): a file with the header of the Rosenberg lab .loci:

#             Chromosome  ScreeningSet  Name  RepeatSize  position_bp  position_cM

# Four columns are mandatory and used and must be named exactly like this (case sensitive): Chromosome, Name, position_bp, position_cM. The others are ignored. "*", NA or empty = unknown.


# STR genotype table 


.missing_codes <- c("", "NA", "0", "?", "-", "NR", "na", "OL")
read_str <- function(file, popfile = NULL, locus_info = NULL, single = c("homozygous", "missing"),
                     allele_sep = "/", missing = .missing_codes, sep = "auto", verbose = TRUE) {
  single <- match.arg(single)
  if (is.data.frame(file)) x <- file else {
    if (sep == "auto") {
      l1 <- readLines(file, n = 1)
      sep <- if (grepl("\t", l1)) "\t" else if (grepl(",", l1)) "," else ""
    }
    x <- utils::read.table(file, header = TRUE, sep = sep, colClasses = "character", check.names = FALSE,
                           na.strings = character(0), comment.char = "", quote = "\"'", strip.white = TRUE)
  }
  x[] <- lapply(x, function(v) trimws(as.character(v)))
  ids <- x[[1]]
  pcol <- which(tolower(names(x)) %in% c("pop", "population"))
  if (!is.null(popfile)) {
    pf <- if (is.data.frame(popfile)) popfile else utils::read.table(popfile, colClasses = "character", header = FALSE)
    if (tolower(pf[1, 1]) %in% c("ind", "id", "individual", "sample")) pf <- pf[-1, , drop = FALSE]
    pop <- pf[[2]][match(ids, pf[[1]])]
  } else if (length(pcol)) {
    pop <- x[[pcol[1]]]
  } else stop("No population: add a column 'pop' or give popfile")
  lcols <- setdiff(seq_along(x), c(1, pcol))
  use <- !is.na(pop) & !(pop %in% c("Ignore", "ignore", ""))
  if (verbose && any(!use)) message(sum(!use), " individuals without a population were dropped")
  x <- x[use, , drop = FALSE]; pop <- pop[use]
  pops <- unique(pop)
  lnames <- names(x)[lcols]
  if (anyDuplicated(lnames)) stop("Duplicated locus names")
  
  n_single <- 0L; n_bad <- 0L
  L_loc <- L_al <- L_pop <- vector("list", length(lcols))
  sq <- tsq <- matrix(0L, length(lcols), length(pops), dimnames = list(NULL, pops))
  pidx <- match(pop, pops)
  for (j in seq_along(lcols)) {
    cell <- x[[lcols[j]]]
    parts <- strsplit(cell, allele_sep, fixed = TRUE)
    np <- lengths(parts)
    u <- unlist(parts, use.names = FALSE)
    s <- cumsum(np) - np + 1L                               
    a1 <- u[ifelse(np >= 1L, s, NA)]; a2 <- u[ifelse(np >= 2L, s + 1L, NA)]
    a1 <- .norm_allele(a1, missing); a2 <- .norm_allele(a2, missing)
    bad <- np > 2                                           
    n_bad <- n_bad + sum(bad)
    a1[bad] <- NA; a2[bad] <- NA
    one <- xor(is.na(a1), is.na(a2))
    n_single <- n_single + sum(one)
    if (single == "homozygous") {
      a1[one & is.na(a1)] <- a2[one & is.na(a1)]
      a2[one & is.na(a2)] <- a1[one & is.na(a2)]
    } else { a1[one] <- NA; a2[one] <- NA }
    typed <- !is.na(a1) & !is.na(a2)
    hom <- typed & a1 == a2
    sq[j, ]  <- tabulate(pidx[typed], length(pops)) * 2L + tabulate(pidx[hom], length(pops)) * 2L
    tsq[j, ] <- tabulate(pidx[typed], length(pops)) * 4L
    L_loc[[j]] <- rep.int(j, 2L * sum(typed))
    L_al[[j]] <- c(a1[typed], a2[typed])
    L_pop[[j]] <- c(pidx[typed], pidx[typed])
  }
  if (verbose && n_single > 0)
    message(n_single, " genotypes with a single allele read as ",
            if (single == "homozygous") "homozygous" else "missing")
  if (verbose && n_bad > 0) message(n_bad, " genotypes with more than two alleles set to missing")
  loc <- unlist(L_loc); al <- unlist(L_al); pp <- unlist(L_pop)
  if (!length(loc)) stop("No genotype could be read: each cell needs both alleles (e.g. 12/14)")
  
  lk <- paste(loc, al, sep = "\r")
  d <- !duplicated(lk)
  key <- data.frame(locus = loc[d], allele = al[d], stringsAsFactors = FALSE)
  anum <- suppressWarnings(as.numeric(key$allele))
  key <- key[order(key$locus, is.na(anum), anum, key$allele), ]
  kid <- match(lk, paste(key$locus, key$allele, sep = "\r"))
  cnt <- unclass(table(factor(kid, levels = seq_len(nrow(key))), factor(pp, levels = seq_along(pops))))
  cnt <- matrix(as.integer(cnt), nrow(cnt), dimnames = list(NULL, pops))
  used <- sort(unique(key$locus))                           # loci with at least one allele
  locus <- match(key$locus, used)
  tot <- rowsum(cnt, locus, reorder = TRUE); rownames(tot) <- NULL
  loci <- data.frame(id = lnames[used], chr = NA_character_, gpos = NA_real_, pos = NA_real_,
                     n_alleles = tabulate(locus), stringsAsFactors = FALSE)
  if (!is.null(locus_info)) {
    li <- .read_locus_info(locus_info)
    m <- match(loci$id, li$locus)
    if (anyNA(m)) warning("Not in the locus file: ", paste(loci$id[is.na(m)], collapse = ", "),
                          " (no position)", call. = FALSE)
    loci$chr <- li$chr[m]; loci$pos <- li$pos[m]; loci$gpos <- li$gpos[m]
  }
  if (verbose) message(sprintf("read %d individuals, %d populations, %d loci, %d alleles",
                               nrow(x), length(pops), nrow(loci), nrow(key)))
  if (verbose && !is.null(locus_info)) message(.pos_summary(loci))
  structure(list(cnt = cnt, tot = tot, sq = sq[used, , drop = FALSE], tsq = tsq[used, , drop = FALSE],
                 loci = loci, locus = locus, allele = key$allele,
                 n_ind = setNames(tabulate(pidx, length(pops)), pops)),
            class = "acounts")
}

.norm_allele <- function(v, missing) {
  u <- unique(v)                                            
  w <- trimws(u)
  w[is.na(w) | w %in% missing] <- NA
  num <- suppressWarnings(as.numeric(w))
  ok <- !is.na(num)
  w[ok] <- as.character(num[ok])
  w[match(v, u)]
}


# STR genotypes in .stru format

read_stru <- function(file, loci = NULL, id_col = 1, pop_col = 3, n_meta = NULL, inds = NULL,
                      missing = "-9", verbose = TRUE) {
  lines <- readLines(file, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  f <- strsplit(trimws(lines), "[ \t]+")
  first <- f[[1]]; f <- f[-1]
  nf <- lengths(f)
  if (any(nf != nf[1])) stop("Genotype lines with different numbers of columns (first at line ",
                             which(nf != nf[1])[1] + 1, ")")
  if (length(f) %% 2) stop("Odd number of genotype lines: two lines per individual are expected")
  if (is.null(n_meta)) n_meta <- nf[1] - length(first)
  if (n_meta < 1 || n_meta >= nf[1]) stop("Cannot tell the information columns from the loci: give n_meta")
  nl <- nf[1] - n_meta
  lnames <- utils::tail(first, nl)
  mnames <- if (length(first) == nf[1]) first[seq_len(n_meta)] else as.character(seq_len(n_meta))
  M <- matrix(unlist(f, use.names = FALSE), ncol = nf[1], byrow = TRUE)
  col <- function(k) if (is.numeric(k)) as.integer(k) else match(as.character(k), mnames)
  ic <- col(id_col); pc <- col(pop_col)
  if (anyNA(c(ic, pc)) || max(ic, pc) > n_meta || min(ic, pc) < 1)
    stop("id_col and pop_col must be information columns (1 to ", n_meta, ")")
  r1 <- seq(1, nrow(M), by = 2); r2 <- r1 + 1
  if (any(M[r1, ic] != M[r2, ic]))
    stop("The two lines of an individual must be consecutive, with the same ID in column ", ic)
  if (verbose) message("information columns (first individual): ",
                       paste0(seq_len(n_meta), "=", M[1, seq_len(n_meta)], collapse = "  "))
  if (!is.null(inds)) {
    k <- M[r1, ic] %in% as.character(inds)
    if (verbose) message(sum(k), " of ", length(k), " individuals kept (inds)")
    r1 <- r1[k]; r2 <- r2[k]
  }
  g <- n_meta + seq_len(nl)
  cells <- matrix(paste(M[r1, g], M[r2, g], sep = "/"), nrow = length(r1))
  x <- data.frame(M[r1, ic], M[r1, pc], cells, stringsAsFactors = FALSE)
  names(x) <- c("ind", "pop", lnames)
  read_str(x, locus_info = loci, single = "missing", missing = c(.missing_codes, missing), verbose = verbose)
}


# jackknife blocks 

.placed <- function(loci) {
  use_gen <- any(!is.na(loci$gpos)) && max(abs(loci$gpos), na.rm = TRUE) >= 1e-5
  pos <- if (use_gen) loci$gpos else loci$pos
  list(use_gen = use_gen, has = !is.na(loci$chr) & !is.na(pos))
}

# Drop the loci that locus_blocks() cannot place: no chromosome, or no position on the ruler it would use. Call it on the object after reading, when you would rather lose those loci than complete the map:
#     ms <- drop_unplaced(read_stru("x.stru", loci = "x.loci", pop_col = 3))
# It says how many loci it dropped and which. The object comes back unchanged when every locus is already placed.
drop_unplaced <- function(ac, verbose = TRUE) {
  p <- .placed(ac$loci)
  L <- nrow(ac$loci)
  if (!any(p$has))
    stop("no locus has both a chromosome and a position, so there is nothing to keep.\n",
         "  Without any position every locus is its own jackknife block, which needs no dropping.",
         call. = FALSE)
  if (all(p$has)) {
    if (verbose) message(sprintf("all %d loci have a %s: nothing dropped", L,
                                 if (p$use_gen) "genetic position (cM)" else "physical position (bp)"))
    return(ac)
  }
  miss <- which(!p$has)
  if (verbose)
    message(sprintf("dropped %d of %d loci without a %s: %s%s",
                    length(miss), L, if (p$use_gen) "genetic position (cM)" else "physical position (bp)",
                    paste(utils::head(ac$loci$id[miss], 5), collapse = ", "),
                    if (length(miss) > 5) sprintf(", ... (%d more)", length(miss) - 5) else ""))
  subset_loci(ac, which(p$has))
}

# What locus_blocks() will do with these loci, as a line for the user
.pos_summary <- function(loci) {
  ok <- !is.na(loci$chr)
  n_cm <- sum(ok & !is.na(loci$gpos)); n_bp <- sum(ok & !is.na(loci$pos)); L <- nrow(loci)
  use_gen <- any(!is.na(loci$gpos)) && max(abs(loci$gpos), na.rm = TRUE) >= 1e-5
  n <- if (use_gen) n_cm else n_bp
  how <- if (!n) "one per locus (no position at all)"
  else if (n < L) sprintf("not possible yet, only %d of %d loci have %s: run drop_unplaced() to drop the others",
                          n, L, if (use_gen) "cM" else "bp")
  else if (use_gen) "by the genetic map (cM)" else "by the physical positions (bp), 1 Mb = 1 cM"
  sprintf("positions: %d loci with cM, %d with bp, %d with a chromosome; jackknife blocks %s",
          n_cm, n_bp, sum(ok), how)
}

# Block of every locus
# The ruler is the genetic map when the data have one, otherwise the physical positions with 1 Mb = 1 cM. Either every locus has a position on the chosen ruler or none does: a map that covers only part of the loci stops with an error, because mixing rulers (or one locus per block for some and not others) makes the blocks, and so the standard errors, not comparable across the data set.
locus_blocks <- function(ac, blgsize = 0.05) {
  lo <- ac$loci
  L <- nrow(lo)
  use_gen <- any(!is.na(lo$gpos)) && max(abs(lo$gpos), na.rm = TRUE) >= 1e-5
  pos <- if (use_gen) lo$gpos else lo$pos / 1e8          
  has <- !is.na(lo$chr) & !is.na(pos)
  if (!any(has)) return(seq_len(L))                      
  if (!all(has)) {
    miss <- which(!has)
    what <- if (use_gen) "a genetic position (cM)" else "a physical position (bp)"
    stop(sprintf(paste0("%d of %d loci have %s and a chromosome, %d do not.\n",
                        "  The jackknife needs the same ruler for every locus. Either complete the\n",
                        "  map, or drop the loci without it:\n",
                        "    ac <- subset_loci(ac, !is.na(ac$loci$%s) & !is.na(ac$loci$chr))\n",
                        "  loci without it: %s%s"),
                 sum(has), L, what, length(miss), if (use_gen) "gpos" else "pos",
                 paste(utils::head(lo$id[miss], 5), collapse = ", "),
                 if (length(miss) > 5) sprintf(", ... (%d more)", length(miss) - 5) else ""),
         call. = FALSE)
  }
  block <- rep(NA_integer_, L)
  b <- 0L
  chrs <- unique(lo$chr[has])
  chrs <- chrs[order(suppressWarnings(as.numeric(chrs)), chrs)]
  for (ch in chrs) {
    idx <- which(has & lo$chr == ch)
    idx <- idx[order(pos[idx])]
    p <- pos[idx]
    start <- 1L
    while (start <= length(idx)) {
      end <- max(start, findInterval(p[start] + blgsize, p, left.open = TRUE))
      b <- b + 1L
      block[idx[start:end]] <- b
      start <- end + 1L
    }
  }
  block
}


#statistics 

# The two f4-type statistics share the same numerator, 1/2 <a - b, c - d> summed over the alleles of the locus, and differ only in the denominator. .f4_core() does the common work: f4_str() and D_str() pass it the denominator of one locus (den_fun) and the name that goes in the stat column.
# quads: 4 populations (vector) or one quadruple per row -> f4(pop1, pop2; pop3, pop4)
.f4_core <- function(ac, quads, stat, den_fun, blgsize, blocks) {
  quads <- .combos(ac, quads, 4)
  if (is.null(blocks)) blocks <- locus_blocks(ac, blgsize)
  out <- list()
  for (i in seq_len(nrow(quads))) {
    q <- quads[i, ]
    v <- .as_rows(ac, q)
    f <- v$f
    num <- 0.5 * .lsum((f[, 1] - f[, 2]) * (f[, 3] - f[, 4]), v$locus)
    valid <- rowSums(v$tot > 0) == 4
    den <- den_fun(v, f, num)
    out[[length(out) + 1]] <- .result(q, paste0("pop", 1:4), stat, .block_jack(num, den, blocks, valid))
  }
  do.call(rbind, out)
}

# f4(pop1, pop2; pop3, pop4), unnormalised: sum(num) / number of usable loci. Same as ADMIXTOOLS qpDstat with "f4mode: YES".
f4_str <- function(ac, quads, blgsize = 0.05, blocks = NULL) {
  .f4_core(ac, quads, "f4", function(v, f, num) rep(1, length(num)), blgsize, blocks)
}

# D(pop1, pop2; pop3, pop4), same as ADMIXTOOLS qpDstat (default, "f4mode: NO").
D_str <- function(ac, quads, blgsize = 0.05, blocks = NULL) {
  .f4_core(ac, quads, "D", function(v, f, num)
    (1 - .lsum(f[, 1] * f[, 2], v$locus)) * (1 - .lsum(f[, 3] * f[, 4], v$locus)),
    blgsize, blocks)
}


# f3(C; A, B)
# The f3 that ADMIXTOOLS qp3Pop prints: the numerator, corrected for the sample size of the target, divided by the target's unbiased heterozygosity H_C, both summed over the loci.
# inbreed = TRUE estimates the target's sampling correction from pairs of alleles in different individuals (as ADMIXTOOLS "inbreed: YES"): use it for inbred targets or loci with null alleles.

f3_str <- function(ac, trios, inbreed = FALSE, blgsize = 0.05, blocks = NULL) {
  trios <- .combos(ac, trios, 3)
  if (inbreed && is.null(ac$sq)) stop("inbreed = TRUE needs genotype data (read_stru or read_str)")
  if (is.null(blocks)) blocks <- locus_blocks(ac, blgsize)
  out <- list()
  for (i in seq_len(nrow(trios))) {
    q <- trios[i, ]
    v <- .as_rows(ac, q)
    f <- v$f
    n <- v$tot[, 1]                                         
    ss <- .lsum(v$cnt[, 1]^2, v$locus)                      
    if (inbreed) {                                          
      J <- (ss - ac$sq[, q[1]]) / (n^2 - ac$tsq[, q[1]])
      ok_c <- n^2 - ac$tsq[, q[1]] > 0
    } else {                                                
      J <- (ss - n) / (n * (n - 1))
      ok_c <- n >= 2
    }
    num <- 0.5 * .lsum((f[, 1] - f[, 2]) * (f[, 1] - f[, 3]), v$locus) -
      0.5 * (.lsum(f[, 1]^2, v$locus) - J)
    valid <- rowSums(v$tot > 0) == 3 & ok_c
    den <- 1 - J                                            
    out[[length(out) + 1]] <- .result(q, c("target", "source1", "source2"), "f3",
                                      .block_jack(num, den, blocks, valid))
  }
  do.call(rbind, out)
}

#  f4ratio: alpha = f4(A,O;X,C) / f4(A,O;B,C)
# (ADMIXTOOLS popfile order "A O : X C :: A O : B C"). z tests alpha = 0.
f4ratio_str <- function(ac, pops5, blgsize = 0.05, blocks = NULL) {
  pops5 <- .combos(ac, pops5, 5)
  if (is.null(blocks)) blocks <- locus_blocks(ac, blgsize)
  out <- list()
  for (i in seq_len(nrow(pops5))) {
    q <- pops5[i, ]
    v <- .as_rows(ac, q)
    f <- v$f
    top <- .lsum((f[, 1] - f[, 2]) * (f[, 3] - f[, 4]), v$locus)   
    bot <- .lsum((f[, 1] - f[, 2]) * (f[, 5] - f[, 4]), v$locus)   
    valid <- rowSums(v$tot > 0) == 5
    out[[length(out) + 1]] <- .result(q, c("A", "O", "X", "C", "B"), "alpha",
                                      .block_jack(top, bot, blocks, valid))
  }
  do.call(rbind, out)
}

# Weighted delete-m jackknife (Busing, Meijer & van der Leeden 1999), as ADMIXTOOLS weightjack(): est = full-data estimate, loo = leave-one-block-out estimates, w = block weights (loci per block)
wjack <- function(est, loo, w) {
  keep <- w > 0 & is.finite(loo)
  loo <- loo[keep]; w <- w[keep]
  g <- length(w)
  if (g < 2) return(list(est_jack = est, se = NA_real_, g = g))
  n <- sum(w)
  h <- n / w
  est_jack <- sum(est - loo) + sum(w * loo) / n
  tau <- h * est - (h - 1) * loo                             
  list(est_jack = est_jack, se = sqrt(mean((tau - est_jack)^2 / (h - 1))), g = g)
}



# frequencies of the given populations, one row per allele
.as_rows <- function(ac, pops) {
  cnt <- ac$cnt[, pops, drop = FALSE]
  locus <- ac$locus
  tot <- ac$tot[, pops, drop = FALSE]
  list(cnt = cnt, tot = tot, locus = locus, f = cnt / tot[locus, , drop = FALSE])  # NaN if not typed
}

# sum over the alleles of each locus
.lsum <- function(x, locus) unname(rowsum(x, locus, reorder = TRUE)[, 1])

# ratio of sums over loci, block sums, leave-one-block-out, jackknife
.block_jack <- function(num, den, block, valid) {
  v <- valid & is.finite(num) & is.finite(den)
  b <- block[v]
  Tb <- rowsum(num[v], b)[, 1]
  Bb <- rowsum(den[v], b)[, 1]
  mb <- rowsum(rep(1, sum(v)), b)[, 1]
  est <- sum(Tb) / sum(Bb)
  loo <- (sum(Tb) - Tb) / (sum(Bb) - Bb)
  jk <- wjack(est, loo, mb)
  list(est = est, se = jk$se, est_jack = jk$est_jack, g = jk$g, n = sum(v))
}

.result <- function(q, names, stat, jk) {
  z <- jk$est / jk$se
  r <- as.data.frame(as.list(setNames(q, names)), stringsAsFactors = FALSE)
  cbind(r, data.frame(stat = stat, est = jk$est, se = jk$se, z = z, p = 2 * stats::pnorm(-abs(z)),
                      p_t = 2 * stats::pt(-abs(z), df = jk$g - 1), n_loci = jk$n, n_blocks = jk$g,
                      stringsAsFactors = FALSE))
}

.combos <- function(ac, x, k) {
  x <- if (is.null(dim(x))) matrix(x, ncol = k, byrow = TRUE) else as.matrix(x)
  if (ncol(x) != k) stop("Need ", k, " populations per row")
  x <- matrix(as.character(x), ncol = k)
  miss <- setdiff(c(x), colnames(ac$tot))
  if (length(miss)) stop("Populations not in the data: ", paste(unique(miss), collapse = ", "))
  if (any(apply(x, 1, anyDuplicated) > 0)) stop("A combination repeats a population")
  x
}

# keep some loci
subset_loci <- function(ac, keep) {
  if (is.logical(keep)) keep <- which(keep)
  keep <- sort(unique(keep))
  rows <- ac$locus %in% keep
  ac$cnt <- ac$cnt[rows, , drop = FALSE]
  ac$allele <- ac$allele[rows]
  ac$locus <- match(ac$locus[rows], keep)
  for (m in c("tot", "sq", "tsq")) if (!is.null(ac[[m]])) ac[[m]] <- ac[[m]][keep, , drop = FALSE]
  ac$loci <- ac$loci[keep, , drop = FALSE]
  ac
}

# keep some populations
subset_pops <- function(ac, pops) {
  for (m in c("cnt", "tot", "sq", "tsq")) if (!is.null(ac[[m]])) ac[[m]] <- ac[[m]][, pops, drop = FALSE]
  if (!is.null(ac$n_ind)) ac$n_ind <- ac$n_ind[pops]
  ac
}

print.acounts <- function(x, ...) {
  cat("Allele counts:", nrow(x$loci), "loci,", ncol(x$tot), "populations\n")
  tab <- cbind(loci_with_data = colSums(x$tot > 0), mean_alleles_typed = round(colMeans(x$tot), 1))
  if (!is.null(x$n_ind)) tab <- cbind(individuals = as.vector(x$n_ind[colnames(x$tot)]), tab)
  print(tab, ...)
  invisible(x)
}

.norm_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

# Locus positions, .loci file
.LOCI_COLS <- c("Chromosome", "Name", "position_bp", "position_cM")
.read_locus_info <- function(li) {
  src <- if (is.data.frame(li)) "the data.frame" else li
  if (!is.data.frame(li)) {
    l1 <- readLines(li, n = 1)
    li <- utils::read.table(li, header = TRUE, sep = if (grepl("\t", l1)) "\t" else "",
                            colClasses = "character", check.names = FALSE, comment.char = "",
                            quote = "", na.strings = character(0))
  }
  miss <- setdiff(.LOCI_COLS, names(li))
  if (length(miss))
    stop(sprintf(paste0("the locus file lacks the column%s %s.\n",
                        "  Needed, spelled exactly like this (case sensitive): %s\n",
                        "  Found: %s\n",
                        "  These are the column names of the Pemberton et al. 2013 .loci files.\n",
                        "  Rename or add the columns in your locus file; the column order does not\n",
                        "  matter, other columns are ignored, and an unknown value can be written as NA."),
                 if (length(miss) > 1) "s" else "", paste(miss, collapse = ", "),
                 paste(.LOCI_COLS, collapse = ", "), paste(names(li), collapse = ", ")),
         call. = FALSE)
  unknown <- function(v) { v <- trimws(as.character(v)); v[v %in% c("", "NA", "*")] <- NA; v }
  num <- function(k) suppressWarnings(as.numeric(unknown(li[[k]])))
  chr <- .norm_chr(unknown(li[["Chromosome"]]))
  chr[!is.na(chr) & chr %in% c("-", ".", "0")] <- NA
  data.frame(locus = trimws(as.character(li[["Name"]])), chr = chr,
             pos = num("position_bp"), gpos = num("position_cM") / 100,
             stringsAsFactors = FALSE)
}
