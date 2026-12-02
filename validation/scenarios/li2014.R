# R settings for parity scenario 'li2014' (same values as li2014.toml)
input_dir  <- Sys.getenv("TAGNLS_DATA")
output_dir <- Sys.getenv("TAGNLS_OUT")
tag_db_file <- NA
db_limits <- c(min_acyl = 30, max_acyl = 66, max_unsat = 12)
tol_da <- 0.6; min_int <- 1000; min_rel_int <- 0.01
sample_id <- "li2014"; mass_mg <- 10
standard_files <- c("17:1" = "17_1.txt")
isotope_model <- "product_ion"; cross_scan <- TRUE
standards <- list(list(name = "tri17:1", tag = "51:3", fa = "17:1", amount = 5, unit = "nmol",
                       n_chains = 3, window = 0.6, applies_to = "*"))
exclude <- list("16:0" = c(824, 828)); exclude_tags <- c("30:0")
blank_dir <- file.path(input_dir, "blank"); blank_mode <- "normalized"
method <- "li2014"
af_tag <- c("52:2" = 1.2, "46:0" = 0.9)
make_plots <- FALSE
