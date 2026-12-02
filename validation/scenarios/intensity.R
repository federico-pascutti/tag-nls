# R settings for parity scenario 'intensity' (same values as intensity.toml)
input_dir  <- Sys.getenv("TAGNLS_DATA")
output_dir <- Sys.getenv("TAGNLS_OUT")
tag_db_file <- NA
db_limits <- c(min_acyl = 30, max_acyl = 66, max_unsat = 12)
tol_da <- 0.6; min_int <- 1000; min_rel_int <- 0.01
sample_id <- "intensity"; mass_mg <- NA
standard_files <- c()
isotope_model <- "product_ion"; cross_scan <- FALSE
standards <- list(list(name = "tripalmitin", tag = "48:0", fa = "16:0", amount = 15, unit = "",
                       n_chains = 3, window = 0.6, applies_to = "*"))
exclude <- list("16:0" = c(824, 828)); exclude_tags <- c("30:0")
blank_dir <- file.path(input_dir, "blank"); blank_mode <- "intensity"
method <- "li2014"
make_plots <- FALSE
