targets::tar_dir({
  # tar_dir() runs code from a temporary directory.
  # Unparameterized Quarto document:
  lines = c(
    "---",
    "title: report.qmd source file",
    "output_format: html",
    "---",
    "Assume these lines are in report.qmd.",
    "```{r}",
    "targets::tar_load(c(data,))",
    "```"
  )
  writeLines(lines, "report.qmd")
  # Include the report in a pipeline as follows.
  targets::tar_script(
    {
      library(tarchetypes)
      list(
        tar_target(data, data.frame(x = seq_len(26), y = letters)),
        tar_quarto(name = report, path = "report.qmd")
      )
    },
    ask = FALSE
  )
})
