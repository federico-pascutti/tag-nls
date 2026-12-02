# TAG species from direct-infusion neutral-loss scans (NLS) - R version
#
# Same method and options as the Python package `tagnls` (see
# docs/explicacion_paso_a_paso.md):
#   - explicit FA -> file mapping, checked before anything is read;
#   - internal standard located by its TAG name / m/z, optionally in its own scan;
#   - isotope correction of Li et al. 2014 (product ion, in cascade, and across scans);
#   - blank subtraction; amounts in the unit of the internal standard, per mg;
#   - quantification as in Li et al. 2014 (mean of unique FAs; unresolved
#     candidates by difference or as a group) or a simpler one-FA mode.
# Edit the SETTINGS block, then run the script (RStudio: Source).
# Requires R >= 4.1 and dplyr >= 1.1.

suppressPackageStartupMessages(library(dplyr))

# ================================================================ SETTINGS ===
sample_id  <- "M1"
input_dir  <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  dirname(rstudioapi::getActiveDocumentContext()$path) else getwd()
output_dir <- input_dir
mass_mg    <- NA            # sample mass (mg); NA = no amount per mg

# FA label -> NL scan file, used to build TAG species. One file per FA.
fa_files <- c(
  "10:0" = "10_0.txt",
  "12:0" = "12_0.txt",
  "14:0" = "14_0.txt",
  "14:1" = "14_1.txt",
  "16:0" = "16_0.txt",
  "16:1" = "16_1.txt",
  "18:0" = "18_0.txt",
  "18:1" = "18_1.txt"
)
# Scans used only to read internal standards, e.g. c("17:1" = "17_1.txt")
standard_files <- c()

# TAG table: NA = computed from formulas (limits below); or a file such as "TAGs.csv"
tag_db_file <- NA
db_limits   <- c(min_acyl = 30, max_acyl = 66, max_unsat = 12)

tol_da      <- 0.6          # matching tolerance (Da)
min_int     <- 1000         # absolute intensity threshold
min_rel_int <- 0.01         # relative threshold within each scan

isotope_model <- "product_ion"  # "product_ion" (Li 2014) | "fixed" (m2_factor) | "none"
m2_factor     <- 0.13           # only for "fixed"
cross_scan    <- TRUE           # neutral-fragment M+2 across scans

# Internal standards. `tag` gives the expected m/z; `fa` the scan where it is read.
standards <- list(
  list(name = "tripalmitin", tag = "48:0", fa = "16:0", amount = 15,
       unit = "ppm (tripalmitin equivalents)", n_chains = 3, window = 0.6, applies_to = "*")
)
exclude      <- list("16:0" = c(824, 828))  # m/z windows removed per scan (here: the IS cluster)
exclude_tags <- c("30:0")

blank_dir  <- NA            # folder with the blank run (same file names); NA = no blank
blank_mode <- "normalized"  # "normalized" (blank has the IS) | "intensity"

method     <- "li2014"      # "li2014" | "unique_fa"; "nnls" only in Python
preference <- c("12:0", "18:1", "18:0", "16:1", "16:0", "14:0", "14:1", "10:0")  # unique_fa only
af_fa  <- c("12:0" = 0.39, "14:0" = 1.86, "16:0" = 4.31, "16:1" = 1.36,
            "18:0" = 8.29, "18:1" = 4.89, "14:1" = 1.86, "10:0" = 0.39)
af_tag <- c()               # AF_TAG per TAG, e.g. c("52:2" = 1.25); missing = 1

# Figures (need ggplot2). plot_samples: samples whose results (already in
# output_dir) go in the same figures; plot_reference: denominator of the
# log2-change heatmap (NA = no heatmap).
make_plots     <- TRUE
plot_samples   <- c(sample_id)        # e.g. c("M1", "M2", "M3") after running each one
plot_reference <- NA                  # e.g. "M1"
plot_min_pct   <- 1                   # species under this in every sample -> "Other"
plot_formats   <- c("png", "pdf")

# Optional: a file that overrides the settings above (used by the tests)
if (nzchar(Sys.getenv("TAGNLS_SETTINGS"))) source(Sys.getenv("TAGNLS_SETTINGS"))

# ============================================================== CHEMISTRY ===
MASS <- c(C = 12.0, H = 1.00782503207, N = 14.0030740048, O = 15.99491461956)
NH4_ADDUCT <- MASS[["N"]] + 4 * MASS[["H"]] - 0.00054857990946
ISO <- list(C = c(0.9893, 0.0107), H = c(0.999885, 0.000115),
            N = c(0.99636, 0.00364), O = c(0.99757, 0.00038, 0.00205))

fa_c <- function(x) as.integer(sub(":.*", "", x))
fa_d <- function(x) as.integer(sub(".*:", "", x))

tag_mz <- function(ac, du) {
  C <- ac + 3; H <- 2 * C - 4 - 2 * du
  C * MASS[["C"]] + H * MASS[["H"]] + 6 * MASS[["O"]] + NH4_ADDUCT
}

conv <- function(a, b, n) {
  out <- rep(0, length(a) + length(b) - 1)
  for (i in seq_along(a)) { j <- i:(i + length(b) - 1); out[j] <- out[j] + a[i] * b }
  head(out, n)
}

envelope <- function(f, n = 3) {        # abundances of M, M+1, M+2 for a formula
  dist <- 1
  for (el in names(f)) {
    k <- f[[el]]; if (k <= 0) next
    base <- ISO[[el]]; eld <- 1
    while (k > 0) {
      if (k %% 2 == 1) eld <- conv(eld, base, n)
      base <- conv(base, base, n); k <- k %/% 2
    }
    dist <- conv(dist, eld, n)
  }
  c(dist, rep(0, n))[1:n]
}
m2_ratio <- function(f) { e <- envelope(f, 3); e[3] / e[1] }

product_ion <- function(C, H, fa)       # [M+NH4]+ - NH3 - RCOOH
  list(C = C - fa_c(fa), H = H + 1 - (2 * fa_c(fa) - 2 * fa_d(fa)), O = 4)
neutral <- function(fa)                 # RCOOH + NH3
  list(C = fa_c(fa), H = 2 * fa_c(fa) - 2 * fa_d(fa) + 3, N = 1, O = 2)

# =========================================================== TAG DATABASE ===
load_tag_db <- function() {
  if (!is.na(tag_db_file)) {
    db <- read.csv(file.path(input_dir, tag_db_file), stringsAsFactors = FALSE)
    names(db)[names(db) %in% c("Alyl_length", "Acyl_length")] <- "acyl_carbons"
    names(db)[names(db) == "Unsaturation"] <- "unsaturation"
    names(db)[names(db) == "M_NH4"] <- "mz_nh4"
    db <- db %>% select(acyl_carbons, unsaturation, C, H, O, mz_nh4) %>% na.omit()
  } else {
    g <- expand.grid(unsaturation = 0:db_limits[["max_unsat"]],
                     acyl_carbons = db_limits[["min_acyl"]]:db_limits[["max_acyl"]])
    db <- g %>% mutate(C = acyl_carbons + 3L, H = 2L * C - 4L - 2L * unsaturation, O = 6L) %>%
      filter(H > 0) %>% mutate(mz_nh4 = tag_mz(acyl_carbons, unsaturation))
  }
  db %>% mutate(tag = paste0(acyl_carbons, ":", unsaturation)) %>%
    select(tag, acyl_carbons, unsaturation, C, H, O, mz_nh4)
}

# ================================================================ SCANS ===
read_scan <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  data.frame(mz = as.numeric(x[[1]]), int = as.numeric(x[[2]])) %>% filter(!is.na(mz), !is.na(int))
}

find_standard <- function(scan, s) {
  mz0 <- if (!is.null(s$mz)) s$mz else tag_mz(fa_c(s$tag), fa_d(s$tag))
  win <- scan %>% filter(abs(mz - mz0) <= s$window)
  if (nrow(win) == 0) stop("Internal standard ", s$name, " not found near m/z ", round(mz0, 2))
  pk <- win[which.max(win$int), ]
  top <- scan[which.max(scan$int), ]
  if (abs(top$mz - pk$mz) > s$window)
    message("Note: ", s$name, " is not the base peak of the ", s$fa, " scan (base peak m/z ",
            round(top$mz, 2), ")")
  list(name = s$name, fa = s$fa, mz = pk$mz, per_chain = pk$int / s$n_chains,
       amount = s$amount, unit = s$unit, applies_to = s$applies_to)
}

standard_for <- function(fa, stds) {
  for (s in stds) if (fa %in% s$applies_to) return(s)
  for (s in stds) if ("*" %in% s$applies_to) return(s)
  NULL
}

match_scan <- function(peaks, fa, tag_db) {
  m <- peaks %>% cross_join(tag_db) %>% filter(abs(mz - mz_nh4) <= tol_da) %>%
    mutate(fa = fa, dif_mz = mz - mz_nh4) %>% filter(int > min_int)
  # one peak per TAG in this scan (the most intense), so that a noise peak inside
  # the window is never used as the M+2 neighbour below
  m <- m %>% arrange(desc(int)) %>% distinct(tag, .keep_all = TRUE)
  m <- m %>% arrange(C, H)
  n <- nrow(m)
  if (n == 0) return(NULL)
  nb <- c(FALSE, m$C[-1] == m$C[-n] & m$H[-n] == m$H[-1] - 2)
  adj <- m$int
  if (isotope_model == "fixed") {
    # simple mode: fixed fraction of the uncorrected neighbour
    adj <- ifelse(nb, m$int - c(NA, m$int[-n]) * m2_factor, m$int)
  } else if (isotope_model == "product_ion") {
    # Li et al. 2014: Z of the lighter species' product ion, on its corrected signal
    for (i in seq_len(n)[-1]) if (nb[i])
      adj[i] <- m$int[i] - adj[i - 1] * m2_ratio(product_ion(m$C[i - 1], m$H[i - 1], fa))
  }
  m %>% mutate(iso_adj = int - adj, adj_int = adj, rel_int = adj_int / max(adj_int)) %>%
    filter(rel_int > min_rel_int)
}

cross_scan_correct <- function(ft) {
  key <- paste(ft$tag, ft$fa)
  src_fa <- paste0(fa_c(ft$fa), ":", fa_d(ft$fa) + 1)
  src <- match(paste(paste0(fa_c(ft$tag), ":", fa_d(ft$tag) + 1), src_fa), key)
  r2 <- vapply(src_fa, function(f) m2_ratio(neutral(f)), numeric(1))
  ft$iso_cross <- ifelse(is.na(src), 0, ft$adj_int[src] * r2)
  ft$adj_int <- ft$adj_int - ft$iso_cross
  ft
}

build_features <- function(dir, tag_db) {
  files <- c(fa_files, standard_files)
  if (anyDuplicated(files)) stop("The same file is mapped to more than one FA: ",
                                 paste(unique(files[duplicated(files)]), collapse = ", "))
  missing <- files[!file.exists(file.path(dir, files))]
  if (length(missing)) stop("Missing scan files in ", dir, ": ", paste(missing, collapse = ", "))
  scans <- lapply(fa_files, function(f) read_scan(file.path(dir, f)))
  stds  <- lapply(standard_files, function(f) read_scan(file.path(dir, f)))
  found <- lapply(standards, function(s) {
    src <- if (s$fa %in% names(stds)) stds[[s$fa]] else scans[[s$fa]]
    if (is.null(src)) stop("Standard ", s$name, ": scan ", s$fa, " is not mapped")
    find_standard(src, s)
  })
  for (fa in names(exclude)) if (fa %in% names(scans))
    scans[[fa]] <- scans[[fa]] %>% filter(!(mz >= exclude[[fa]][1] & mz <= exclude[[fa]][2]))
  ft <- bind_rows(lapply(names(scans), function(fa) match_scan(scans[[fa]], fa, tag_db))) %>%
    arrange(desc(rel_int)) %>% distinct(tag, fa, .keep_all = TRUE)
  if (cross_scan) ft <- cross_scan_correct(ft)
  list(ft = ft, standards = found)
}

add_abundance <- function(ft, stds) {
  scale <- if (length(stds)) vapply(ft$fa, function(f) {
    s <- standard_for(f, stds); if (is.null(s)) NA_real_ else s$amount / s$per_chain
  }, numeric(1)) else rep(1, nrow(ft))
  ft %>% mutate(af_tag = ifelse(tag %in% names(af_tag), af_tag[tag], 1),
                af_fa = ifelse(fa %in% names(af_fa), af_fa[fa], 1),
                abundance = adj_int * scale * af_tag * af_fa)
}

subtract_blank <- function(ft, blank, col) {
  b <- blank %>% select(tag, fa, blank = all_of(col))
  ft %>% left_join(b, by = c("tag", "fa")) %>%
    mutate(blank = coalesce(blank, 0), !!col := pmax(.data[[col]] - blank, 0))
}

# ======================================================== SPECIES / QUANT ===
enumerate_species <- function(ft) {
  out <- list()
  for (t in sort(unique(ft$tag))) {
    if (t %in% exclude_tags) next
    fas <- unique(ft$fa[ft$tag == t])
    fas <- fas[order(fa_c(fas), fa_d(fas))]
    k <- length(fas)
    for (i in seq_len(k)) for (j in i:k) for (l in j:k) {
      trip <- fas[c(i, j, l)]
      if (sum(fa_c(trip)) == fa_c(t) && sum(fa_d(trip)) == fa_d(t)) {
        trip <- sort(trip, method = "radix")
        out[[length(out) + 1]] <- data.frame(tag = t, species = paste(trip, collapse = "/"),
                                             fa1 = trip[1], fa2 = trip[2], fa3 = trip[3])
      }
    }
  }
  bind_rows(out)
}

add_unique <- function(sp) {
  long <- sp %>% tidyr::pivot_longer(c(fa1, fa2, fa3), names_to = "pos", values_to = "fa") %>%
    group_by(tag, species, fa) %>% mutate(n = n()) %>% ungroup() %>%
    group_by(tag, fa) %>% mutate(m = n()) %>% ungroup() %>% filter(n == m) %>%
    arrange(tag, species, pos) %>% group_by(tag, species) %>%
    summarise(unique_fas = paste(fa, collapse = ", "), .groups = "drop")
  sp %>% left_join(long, by = c("tag", "species")) %>% mutate(unique_fas = coalesce(unique_fas, ""))
}
split_u <- function(u) if (u == "") character(0) else strsplit(u, ", ", fixed = TRUE)[[1]]
copies  <- function(species, fa) sum(strsplit(species, "/", fixed = TRUE)[[1]] == fa)

quantify_unique_fa <- function(sp, ft) {          # one unique FA, by preference
  sp <- add_unique(sp)
  sp$q_fa <- vapply(sp$unique_fas, function(u) {
    hit <- preference[preference %in% split_u(u)]; if (length(hit)) hit[1] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  sp$n_q_fa <- mapply(function(s, q) if (is.na(q)) NA_real_ else copies(s, q), sp$species, sp$q_fa)
  sp %>% left_join(ft %>% select(tag, q_fa = fa, adj_int, abundance, af_fa, mz_nh4, mz, dif_mz),
                   by = c("tag", "q_fa")) %>%
    mutate(amount_rf = abundance / n_q_fa, amount = amount_rf / af_fa,
           quantified = !is.na(amount_rf), status = ifelse(quantified, "resolved", "unresolved")) %>%
    select(-abundance, -af_fa)
}

quantify_li2014 <- function(sp, ft) {             # Li et al. 2014
  sp <- add_unique(sp)
  ab <- setNames(ft$abundance, paste(ft$tag, ft$fa))
  sp$amount_rf <- mapply(function(t, s, u) {
    us <- unique(split_u(u))
    if (!length(us)) return(NA_real_)
    mean(vapply(us, function(f) ab[[paste(t, f)]] / copies(s, f), numeric(1)))
  }, sp$tag, sp$species, sp$unique_fas, USE.NAMES = FALSE)
  sp$status <- ifelse(is.na(sp$amount_rf), "unresolved", "resolved")
  groups <- list()
  for (t in sort(unique(sp$tag))) {
    idx <- which(sp$tag == t); un <- idx[sp$status[idx] == "unresolved"]
    if (!length(un)) next
    rest <- max(sum(ft$abundance[ft$tag == t]) / 3 - sum(sp$amount_rf[idx], na.rm = TRUE), 0)
    if (length(un) == 1) {
      sp$amount_rf[un] <- rest; sp$status[un] <- "by_difference"
    } else {
      groups[[length(groups) + 1]] <- data.frame(
        tag = t, species = paste0(t, " group (", paste(sort(sp$species[un], method = "radix"),
                                                       collapse = "; "), ")"),
        amount_rf = rest, status = "group", unique_fas = "")
    }
  }
  bind_rows(sp, bind_rows(groups)) %>% mutate(quantified = status != "unresolved")
}

fa_profile <- function(tags) {
  tags %>% tidyr::pivot_longer(c(fa1, fa2, fa3), values_to = "fa") %>% filter(!is.na(fa)) %>%
    group_by(fa) %>% summarise(total = sum(amount_rf), .groups = "drop") %>%
    mutate(profile_pct = total / sum(total) * 100) %>% arrange(fa_c(fa), fa_d(fa))
}

# ===================================================================== RUN ===
if (method == "nnls") stop("method 'nnls' is only available in the Python version (tagnls)")
tag_db <- load_tag_db()

res <- build_features(input_dir, tag_db)
ft <- res$ft
if (!is.na(blank_dir)) {
  bl <- build_features(blank_dir, tag_db)
  if (blank_mode == "intensity") {
    ft <- add_abundance(subtract_blank(ft, bl$ft, "adj_int"), res$standards)
  } else {
    ft <- subtract_blank(add_abundance(ft, res$standards),
                         add_abundance(bl$ft, bl$standards), "abundance")
  }
} else {
  ft <- add_abundance(ft, res$standards)
}

species <- enumerate_species(ft)
tags <- if (method == "li2014") quantify_li2014(species, ft) else quantify_unique_fa(species, ft)
total <- sum(tags$amount_rf, na.rm = TRUE)
tags <- tags %>% mutate(amount_rf = coalesce(amount_rf, 0), profile_pct = amount_rf / total * 100)
if (!is.na(mass_mg)) tags$amount_per_mg <- tags$amount_rf / mass_mg
if (length(res$standards) && nzchar(res$standards[[1]]$unit)) tags$unit <- res$standards[[1]]$unit

unq <- tags %>% filter(!quantified)
if (nrow(unq)) message(nrow(unq), " candidate species could not be quantified individually: ",
                       paste(unq$species, collapse = ", "))
for (s in res$standards) message("IS ", s$name, " found at m/z ", round(s$mz, 2))

write.csv(ft,               file.path(output_dir, paste0(sample_id, "_features.csv")),   row.names = FALSE)
write.csv(tags,             file.path(output_dir, paste0(sample_id, "_tag_table.csv")),  row.names = FALSE)
write.csv(fa_profile(tags), file.path(output_dir, paste0(sample_id, "_fa_profile.csv")), row.names = FALSE)
message("Results written to ", output_dir)

# ================================================================ FIGURES ===
SERIES <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")

save_fig <- function(p, name, w, h) {
  for (fmt in plot_formats) ggplot2::ggsave(file.path(output_dir, paste0(name, ".", fmt)), p,
                                            width = w, height = h, dpi = 200, bg = "white")
}

make_figures <- function() {
  library(ggplot2)
  theme_set(theme_minimal(base_size = 9) +
              theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
                    legend.position = "top", legend.title = element_blank(),
                    axis.line.x = element_line(colour = "#666666")))
  read_out <- function(id, what) read.csv(file.path(output_dir, paste0(id, "_", what, ".csv")),
                                          stringsAsFactors = FALSE)
  ids <- plot_samples
  cols <- setNames(SERIES[(seq_along(ids) - 1) %% 8 + 1], ids)
  tags_all <- bind_rows(lapply(ids, function(i) read_out(i, "tag_table") %>%
                                 transmute(sample = i, tag, species, pct = profile_pct, amount_rf))) %>%
    filter(amount_rf > 0) %>% mutate(sample = factor(sample, levels = ids),
                                     acyl_carbons = fa_c(tag), double_bonds = fa_d(tag))

  # 1. species profile (dot plot)
  keep <- tags_all %>% group_by(species) %>% summarise(mx = max(pct)) %>% filter(mx >= plot_min_pct)
  main <- tags_all %>% filter(species %in% keep$species)
  other <- tags_all %>% filter(!species %in% keep$species) %>% group_by(sample) %>%
    summarise(pct = sum(pct), .groups = "drop") %>%
    mutate(species = paste0("Other species (< ", plot_min_pct, " %)"))
  ord <- main %>% distinct(species, acyl_carbons, double_bonds) %>%
    arrange(acyl_carbons, double_bonds, species) %>% pull(species)
  if (nrow(other) && sum(other$pct) > 0) { ord <- c(ord, other$species[1]); main <- bind_rows(main, other) }
  main$species <- factor(main$species, levels = rev(ord))
  p1 <- ggplot(main, aes(pct, species, colour = sample)) +
    geom_point(size = 2, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = cols) + scale_x_continuous(limits = c(0, NA), expand = c(0, 0.2)) +
    labs(x = "mol % of TAG", y = NULL, title = "TAG species") +
    theme(panel.grid.major.y = element_line(colour = "#e6e6e6", linetype = "dotted"))
  if (length(ids) == 1) p1 <- p1 + theme(legend.position = "none")
  save_fig(p1, "species_profile", 6.4, 0.2 * length(ord) + 1.4)

  # 2. composition by chain length and unsaturation
  comp <- bind_rows(
    tags_all %>% group_by(sample, x = acyl_carbons) %>% summarise(pct = sum(pct), .groups = "drop") %>%
      mutate(panel = "By chain length (total acyl carbons)"),
    tags_all %>% group_by(sample, x = double_bonds) %>% summarise(pct = sum(pct), .groups = "drop") %>%
      mutate(panel = "By unsaturation (total double bonds)"))
  p2 <- ggplot(comp, aes(factor(x), pct, fill = sample)) +
    geom_col(position = position_dodge(width = 0.85), width = 0.8, colour = "white", linewidth = 0.3) +
    facet_wrap(~panel, scales = "free", nrow = 1) + scale_fill_manual(values = cols) +
    labs(x = NULL, y = "mol % of TAG") + theme(panel.grid.major.x = element_blank())
  save_fig(p2, "composition", 9.6, 3.4)

  # 3. FA profile
  fa <- bind_rows(lapply(ids, function(i) read_out(i, "fa_profile") %>% mutate(sample = i))) %>%
    mutate(sample = factor(sample, levels = ids))
  fa$fa <- factor(fa$fa, levels = unique(fa$fa[order(fa_c(fa$fa), fa_d(fa$fa))]))
  p3 <- ggplot(fa, aes(fa, profile_pct, fill = sample)) +
    geom_col(position = position_dodge(width = 0.85), width = 0.8, colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = cols) + labs(x = "fatty acid", y = "mol % of acyl chains",
                                            title = "Fatty acids in TAG") +
    theme(panel.grid.major.x = element_blank())
  save_fig(p3, "fa_profile", 6.4, 3.2)

  # 4. TAG x FA matrix of each sample (QC)
  for (i in ids) {
    f <- read_out(i, "features")
    tg <- unique(read_out(i, "tag_table")$tag)
    f <- f %>% filter(abundance > 0, tag %in% tg)
    f$tag <- factor(f$tag, levels = rev(unique(f$tag[order(fa_c(f$tag), fa_d(f$tag))])))
    f$fa <- factor(f$fa, levels = unique(f$fa[order(fa_c(f$fa), fa_d(f$fa))]))
    p4 <- ggplot(f, aes(fa, tag, fill = log10(abundance))) + geom_tile(colour = "white", linewidth = 0.6) +
      scale_fill_gradientn(colours = c("#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"),
                           name = "log10 FA\nabundance") +
      labs(x = "neutral-loss scan (FA)", y = "TAG (C:D)", title = paste0(i, ": FA detected at each TAG mass")) +
      theme(panel.grid = element_blank(), legend.position = "right", legend.title = element_text())
    save_fig(p4, paste0(i, "_tag_fa"), 0.45 * nlevels(f$fa) + 2.4, 0.22 * nlevels(f$tag) + 1.2)
  }

  # 5. log2 change relative to a reference sample
  if (!is.na(plot_reference) && length(ids) > 1) {
    if (!plot_reference %in% ids) stop("plot_reference is not in plot_samples")
    w <- tags_all %>% filter(species %in% keep$species) %>%
      select(species, tag, sample, pct) %>% tidyr::pivot_wider(names_from = sample, values_from = pct)
    ref <- w[[plot_reference]]
    lfc <- bind_rows(lapply(setdiff(ids, plot_reference), function(o)
      data.frame(species = w$species, tag = w$tag, comparison = paste(o, "/", plot_reference),
                 lfc = log2(w[[o]] / ref))))
    lfc$species <- factor(lfc$species, levels = rev(unique(lfc$species[order(fa_c(lfc$tag), fa_d(lfc$tag), lfc$species)])))
    p5 <- ggplot(lfc, aes(comparison, species, fill = pmax(pmin(lfc, 3), -3))) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(data = subset(lfc, !is.finite(lfc)), aes(label = "n.d."), size = 2.4, colour = "#666666") +
      scale_fill_gradientn(colours = c("#1757ac", "#84b9f3", "#efefef", "#f39a9a", "#c42f30"),
                           limits = c(-3, 3), na.value = "white", name = "log2 fold\nchange") +
      labs(x = NULL, y = NULL, title = paste("Change relative to", plot_reference),
           caption = "n.d.: not quantified individually in one of the samples") +
      theme(panel.grid = element_blank(), legend.position = "right", legend.title = element_text())
    save_fig(p5, "log2_change", 1.0 * length(setdiff(ids, plot_reference)) + 3.6, 0.22 * nlevels(lfc$species) + 1.4)
  }
  message("Figures written to ", output_dir)
}

if (make_plots) {
  if (requireNamespace("ggplot2", quietly = TRUE)) make_figures()
  else message("Figures skipped: install ggplot2 (install.packages(\"ggplot2\"))")
}
