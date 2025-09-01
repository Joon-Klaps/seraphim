library(testthat)

# In a development checkout, prefer to load package code with devtools::load_all()
if (requireNamespace("devtools", quietly = TRUE)) {
	devtools::load_all("..")
} else {
	# Fallback: source R code directly so tests can run without installing the package
	# Prefer 'R/' in project root; if not present, try '../R'
	r_dir <- if (dir.exists("R")) "R" else file.path("..", "R")
	r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
	for (f in r_files) {
		tryCatch(source(f), error = function(e) message("sourcing failed: ", f, " -> ", e$message))
	}
}

test_check("seraphim")
