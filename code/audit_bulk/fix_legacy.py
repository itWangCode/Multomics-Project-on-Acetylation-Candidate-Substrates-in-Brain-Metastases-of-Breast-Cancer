from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT / "scripts").glob("*.R"):
    if not path.name.startswith(("01", "02", "03", "04", "05", "06", "07", "08", "09", "10a", "10b", "10c", "10d", "10e", "12")):
        continue
    text = path.read_text(encoding="utf-8")
    text = text.replace('source("d:/AAA生信课程/论文复现/016/scripts/00_common.R")', 'source(Sys.getenv("BCMC_COMMON_R", unset = file.path("scripts", "00_common.R")))')
    # Evaluate a locked risk direction: never refit its sign using held-out outcomes.
    if path.name in ("07c_fig4_plots.R", "07f_rebuild_cindex.R"):
        old = '''  fit <- try(survival::coxph(Surv(OS.time, OS) ~ RS, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  as.numeric(summary(fit)$concordance[1])'''
        text = text.replace(old, '''  cc <- try(survival::concordance(Surv(OS.time, OS) ~ RS,
                                  data = d, reverse = TRUE), silent = TRUE)
  if (inherits(cc, "try-error")) return(NA_real_)
  as.numeric(cc$concordance)''')
        text = text.replace('setorder(ci, -mean_c, na.last = TRUE)', 'ci[, model_selection_eligible := FALSE]\n# This legacy table is descriptive only; select using nested training-only CV.\nsetorder(ci, model)')
        text = text.replace('setorder(ci, -mean_c)', 'ci[, model_selection_eligible := FALSE]\nsetorder(ci, model)')
        if path.name == "07c_fig4_plots.R":
            # Original script cached predictions do not prove training-only nested selection.
            guard = '''# Cached legacy predictions lack leakage-free model selection evidence.
# Use audit_bulk/run_coad_validation.R to generate a locked model and held-out metrics.
stop("Legacy multi-model figure generation disabled: use the audited training-only CV pipeline.")
'''
            text = guard + text
    path.write_text(text, encoding="utf-8")
print("Portable source paths, fixed-direction C-index and unsafe figure guard written.")
