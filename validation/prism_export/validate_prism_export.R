# Independent readback of the synthetic donor-curve demo. Run from the repo with
# Rscript validation/prism_export/validate_prism_export.R RUN_DIRECTORY EXPORTED_PROJECT.pzfx
# Tested with pzfx 0.3.1, jsonlite and xml2. No model is fitted here.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the donor-curve run directory and exported .pzfx path")
run <- args[1]
project <- args[2]
read_artifact <- function(name) jsonlite::fromJSON(file.path(run, name))
input <- read.csv(file.path(run, "input.csv"), stringsAsFactors = FALSE)
result <- read_artifact("results.json")
design <- read_artifact("config.resolved.json")$design
manifest <- read_artifact("manifest.json")
donors <- unique(input$donor_id)
drugs <- c(reference = design$reference, candidate = design$candidate)
x_title <- sprintf("Concentration (%s)", design$concentration_unit)
primary <- result$primary
contrast <- primary$observed_dose_difference
paired_title <- sprintf("Observed pairs at %s %s [%s]", contrast$concentration,
                        design$concentration_unit, contrast$status)
names_expected <- c(paste("Observed wells -", donors), "Source well index",
                    paste("Conditional fitted response -", donors), "Saved endpoint estimates",
                    paired_title, "Run notes and provenance")
titles <- pzfx::pzfx_tables(project)
stopifnot(identical(titles, names_expected))
sheet <- function(title) pzfx::read_pzfx(project, match(title, titles))

# pzfx 0.3.1 replaces commas with periods even in text row titles (decimal
# normalization). Use xml2 to recover original labels, especially JSON well IDs.
doc <- xml2::xml_ns_strip(xml2::read_xml(project))
nodes <- xml2::xml_find_all(doc, "/GraphPadPrismFile/Table")
raw_titles <- xml2::xml_text(xml2::xml_find_first(nodes, "Title"))
row_labels <- function(title) {
    node <- nodes[[match(title, raw_titles)]]
    xml2::xml_text(xml2::xml_find_all(node, "RowTitlesColumn/Subcolumn/d"))
}
same_numbers <- function(actual, expected) {
    stopifnot(is.numeric(actual) || all(is.na(actual)),
              length(actual) == length(expected), identical(is.na(actual), is.na(expected)))
    keep <- !is.na(expected)
    # Allow decimal-to-double parsing differences (R CSV, JSON and XML readers).
    delta <- abs(actual[keep] - expected[keep])
    stopifnot(all(delta <= 8 * .Machine$double.eps * pmax(1, abs(expected[keep]))))
}

index <- sheet("Source well index")
labels <- row_labels("Source well index")
keys <- c("donor_id", "day", "plate_id", "well_id", "drug")
stopifnot(nrow(index) == nrow(input), length(labels) == nrow(input),
          identical(names(index)[2:4], c("Observed table row", "Replicate subcolumn", x_title)))
for (i in seq_len(nrow(input))) {
    stopifnot(identical(jsonlite::fromJSON(labels[i]), unname(unlist(input[i, keys]))))
}
same_numbers(index[[4]], input$concentration)
same_numbers(index[[5]], input$response)

for (donor in donors) {
    selected <- which(input$donor_id == donor)
    data <- input[selected, ]
    shown <- sheet(paste("Observed wells -", donor))
    levels <- sort(unique(data$concentration))
    same_numbers(shown[[x_title]], levels)
    stopifnot(sum(!is.na(shown[-1])) == nrow(data))
    for (drug in drugs) {
        for (dose in levels) {
            loc <- which(data$drug == drug & data$concentration == dose)
            if (!length(loc)) next
            row <- match(dose, levels)
            # Technical wells occupy replicate subcolumns in source-record order.
            series <- paste0(drug, "_", seq_along(loc))
            if (drug %in% names(shown)) series <- drug
            stopifnot(all(series %in% names(shown)))
            same_numbers(unname(unlist(shown[row, series])), data$response[loc])
            same_numbers(index[[2]][selected[loc]], rep(row, length(loc)))
            same_numbers(index[[3]][selected[loc]], seq_along(loc))
        }
    }

    grid <- subset(result$curve_grid, donor_id == donor)
    fitted <- sheet(paste("Conditional fitted response -", donor))
    stopifnot(identical(names(fitted), c(x_title, unname(drugs))))
    grid_levels <- sort(unique(grid$concentration))
    same_numbers(fitted[[x_title]], grid_levels)
    for (arm in names(drugs)) {
        source <- grid[grid$arm == arm, ]
        stopifnot(!anyDuplicated(source$concentration))
        same_numbers(fitted[[drugs[[arm]]]], source$predicted[match(grid_levels, source$concentration)])
    }
}

pairs <- sheet(paired_title)
expected <- read.csv(file.path(run, "observed_donor_differences.csv"))
stopifnot(identical(pairs$ROWTITLE, expected$donor_id))
for (i in 2:4) same_numbers(pairs[[i]], expected[[i]])

endpoint <- sheet("Saved endpoint estimates")
objects <- list(primary$ec50_ratio, primary$emax_difference, primary$donor_variability$sd_log_ec50,
                primary$donor_variability$sd_emax, contrast)
stopifnot(nrow(endpoint) == length(objects))
for (i in seq_along(objects)) {
    obj <- objects[[i]]
    stopifnot(endsWith(endpoint$ROWTITLE[i], paste0("[", obj$status, "]")))
    ci <- if (is.null(obj$ci95)) c(NA_real_, NA_real_) else obj$ci95
    expected <- if (obj$status %in% c("reported", "descriptive")) c(obj$estimate, ci) else rep(NA_real_, 3)
    same_numbers(unname(unlist(endpoint[i, 2:4])), expected)
}
notes <- row_labels("Run notes and provenance")
same_numbers(sheet("Run notes and provenance")[["Note number"]], seq_along(notes))
stopifnot(all(c(result$must_mention, result$failing_items, result$limitations) %in% notes),
          paste0("Source: ", manifest$source) %in% notes)
for (name in c("input.csv", "config.resolved.json", "results.json", "interpretation_facts.json")) {
    stopifnot(paste0(name, " SHA-256: ", manifest$scientific_artifacts_sha256[[name]]) %in% notes)
}
cat(sprintf("Verified %d sheets, %d source wells, %d saved predictions, %d donor pairs, %d endpoints and provenance.\n",
            length(titles), nrow(input), nrow(result$curve_grid), nrow(pairs), nrow(endpoint)))
