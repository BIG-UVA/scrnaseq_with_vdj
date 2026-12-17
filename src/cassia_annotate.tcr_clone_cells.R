library(CASSIA)

validate_api_keys()

# load in data
out_dir <- "results/cassia_annotate.tcr_clone_cells/"

dir.create(out_dir, showWarnings = F)


# load in markers
all_markers <- readRDS("results/tcr_analysis.further_explore/all_markers.RDS")

# just the cheapest model (because this idea is crazy)

runCASSIA_batch(
  marker = all_markers,                # Marker data from FindAllMarkers
  output_name = paste0(out_dir, "results_gemini_lc"),   # Output file name
  tissue = "Brain",                             # Tissue type
  species = "Mouse",                           # Species
  model = "google/gemini-3-flash-preview",       # Model to use
  provider = "openrouter",                     # API provider
  max_workers = 4                              # Number of parallel workers
)


