# Sources every function file of the project in dependency order.
# Requires `ROOT` (project root) to be defined. Used by run_pipeline.R, the
# tests and the parallel workers alike, so all of them load the same code.
for (.f in c("00_config.R", "01_data.R", "02_biology.R", "03_model.R", "04_calibration.R",
             "05_scenarios.R", "06_loo.R", "07_sensitivity.R", "08_kappa_sensitivity.R",
             "09_summaries.R", "10_checks.R", "11_outputs.R", "12_manuscript_displays.R"))
  source(file.path(ROOT, "R", .f))
rm(.f)
