## Load your packages and source files e.g. library(targets).
targets::tar_source(c("./packages.R", "R"))

group_sets_file = "resources/group_sets.rds"
# todo:
#  - in check_features, it should check for 95% or more missing values instead of just no data.

if (!fs::file_exists(group_sets_file)) {
  group_sets = tibble::tibble(
    group = paste0(
      "g",
      stringr::str_pad(seq(1, 20), width = 2, side = "left", pad = "0")
    ),
    set = ""
  )
} else {
  group_sets = readRDS(group_sets_file)
  if (nrow(group_sets) == 0) {
    stop("something is wrong with group_sets.rds, delete it!")
  }
}

repaired_files = fs::dir_ls(
  "mwtab/2026-07-21/mwtab_repaired_json",
  regexp = "json"
)

repaired_datasets_t = tar_target(
  repaired_datasets,
  extract_mwtab_ids(repaired_files)
)

ancillary_files = fs::dir_ls(
  "mwtab/2026-07-21/mwtab_results_files/",
  regexp = "txt"
)
ancillary_datasets_t = tar_target(
  ancillary_datasets,
  extract_mwtab_ids(ancillary_files)
)
save_path = "parsed_rds_2026-07-21"

library(furrr)
plan(multicore, workers = 10)

# first time running, go to **processed_group** so the group file
# gets created properly.
processed_t = tar_target(
  processed,
  process_mwtab(repaired_datasets, ancillary_datasets, save_path)
)
processed_group_t = tar_target(
  processed_group,
  bind_group_processed(processed)
)

report_file_t = tar_file(report_files, fs::dir_ls("resources", regexp = "qmd"))

mwtab_ftp_file_t = tar_file(
  mwtab_ftp_file,
  "resources/mwbench_ftp_studies_files_2026-06-25.txt"
)

mwtab_raw_files_t = tar_target(
  mwtab_raw_files,
  get_mwtab_ftp_files(mwtab_ftp_file)
)

sets_map = tar_map(
  group_sets,
  names = group,
  # first we convert everything to summarized-experiment objects
  tar_target(
    se,
    sets_readrds_convert_to_se(set, processed_group, mwtab_raw_files)
  ), #1
  # we do the analysis to figure out how to detect things that should be
  # log-transformed
  tar_target(se_mmr, sets_check_mmr_negatives(se)), #2
  # this is for getting some qc data out
  tar_target(se_qc, get_qc_outputs(se)), #3
  # checking if we treat negative as missing,
  # how does that effect the left-censorship test
  tar_target(neg, sets_run_qc_neg(se)), #4
  # transforming if necessary, normalizing, calculating dynamic range,
  # and checking if any further steps can be done.
  tar_target(se_dynamic_range, sets_calculate_dynamic_range(se)), #5
  tar_target(se_pca, sets_calculate_correlations_pca(se_dynamic_range)), #6
  tar_target(
    se_negative_info,
    sets_get_negative_information(se_dynamic_range) #7
  ),
  tar_target(se_percent_missing, sets_percent_missing(se_pca)), #8
  tar_target(se_median_correlation, sets_median_correlations(se_pca)), #9,
  tar_target(se_qc_eval, sets_evaluate_qc(se_pca, data_limits)), #10
  tar_target(se_rsd, sets_rsd(se_pca)), #11
  tar_target(se_pc_number, sets_get_pc(se_pca)), #12
  tar_target(
    qcqa_reports,
    sets_create_qcqa_reports(se_pca, sets_qc_color_rsd, report_files) #13
  ),
  tar_target(
    tr_pca,
    sets_calculate_tr_total_rsd(se_pca, sets_qc_color) #14
  ),
  tar_target(se_confounded, sets_grab_confounded(se_pca, not_gray_pca)), #15
  tar_target(
    se_techreps,
    sets_filter_has_techreplicates(se_pca, useful_rsd_diffs)
  ) #16
)

se_techreps_all_t = tar_combine(
  se_techreps_all,
  sets_map[[16]],
  command = c(!!!.x)
)

se_negative_information_t = tar_combine(
  se_negative_information,
  sets_map[[7]],
  command = dplyr::bind_rows(!!!.x)
)

se_mmr_combine_t = tar_combine(
  se_mmr_combine,
  sets_map[[2]],
  command = dplyr::bind_rows(!!!.x)
)

se_qc_combine_t = tar_combine(
  se_qc_combine,
  sets_map[[3]],
  command = dplyr::bind_rows(!!!.x)
)

sets_neg_t = tar_combine(
  sets_neg,
  sets_map[[4]],
  command = c(!!!.x)
)

sets_neg_test_t = tar_target(
  sets_neg_test,
  test_negative_value_behavior(sets_neg)
)

sets_neg_test_result_t = tar_target(
  sets_neg_test_result,
  plot_neg_tests(sets_neg_test, 100)
)

sets_percent_missing_t = tar_combine(
  sets_percent_missing_result,
  sets_map[[8]],
  command = dplyr::bind_rows(!!!.x)
)

sets_median_correlation_t = tar_combine(
  sets_median_correlation_result,
  sets_map[[9]],
  command = dplyr::bind_rows(!!!.x)
)

sets_rsd_t = tar_combine(
  sets_rsd_result,
  sets_map[[11]],
  command = dplyr::bind_rows(!!!.x)
)

sets_pc_number_t = tar_combine(
  sets_pc_number_result,
  sets_map[[12]],
  command = dplyr::bind_rows(!!!.x)
)

sets_qc_evaluation_t = tar_combine(
  sets_qc_evaluation,
  sets_map[[10]],
  command = dplyr::bind_rows(!!!.x)
)

data_limits_t = tar_target(
  data_limits,
  derive_data_limits(
    sets_percent_missing_result,
    sets_median_correlation_result,
    sets_rsd_result,
    sets_pc_number_result
  )
)

sets_qc_reports_t = tar_combine(
  sets_qc_reports,
  sets_map[[13]],
  command = dplyr::bind_rows(!!!.x)
)

sets_tr_total_rsd_t = tar_combine(
  sets_tr_total_rsd,
  sets_map[[14]],
  command = dplyr::bind_rows(!!!.x)
)


sets_confounded_t = tar_combine(
  sets_confounded,
  sets_map[[15]],
  command = c(!!!.x)
)

actual_analysis_t = tar_assign({
  sets_qc_color = set_overall_color_status(sets_qc_evaluation) |> tar_target()

  sets_qc_color_rsd = add_rsd_calculate_modes_status(
    sets_qc_color,
    sets_tr_total_rsd
  ) |>
    tar_target()
  rsd_modes_all = calculate_rsd_modes(sets_qc_color_rsd) |>
    tar_target()
  rsd_modes_measurement = calculate_rsd_modes(
    sets_qc_color_rsd,
    measurement = "yes"
  ) |>
    tar_target()
  rsd_technical_bootstrap = bootstrap_mode(
    useful_rsd_diffs |>
      dplyr::pull(technical_replicate_rsd_median)
  ) |>
    tar_target()
  not_gray_pca = find_pca_remove_gray(sets_qc_color_rsd) |> tar_target()
  parsed_grouped_statuses = parse_statuses(not_gray_pca) |> tar_target()
  parsed_percentage_overall = calculate_percentage_overall(
    parsed_grouped_statuses
  ) |>
    tar_target()
  technical_replicate_info = technical_replicate_info_analysis(not_gray_pca) |>
    tar_target()
  potential_confound_info = confound_info_analysis(not_gray_pca) |>
    tar_target()
  non_technical_rsd = calculate_rsd_differences(not_gray_pca) |>
    tar_target()
  useful_rsd_diffs = non_technical_rsd |>
    dplyr::filter_out(is.na(non_technical_rsd) | total_rsd_median > 1) |>
    tar_target()
  useful_rsd_modes = calculate_rsd_modes(useful_rsd_diffs) |> tar_target()
  useful_rsd_modes_measurementtype = calculate_rsd_modes(
    useful_rsd_diffs,
    "yes"
  ) |>
    tar_target()

  confound_is_missing_ssf = sets_determine_confound_is_missing_ssf(
    sets_confounded
  ) |>
    tar_target()
  confound_summary = summarize_confound_is_missing_ssf(
    confound_is_missing_ssf,
    not_gray_pca
  ) |>
    tar_target()
})

figures_tables_t = tar_assign({
  waterfall_input = calculate_losses_at_steps(sets_qc_color) |> tar_target()
  loss_waterfall_plot = create_loss_waterfall_plot(waterfall_input) |>
    tar_target()
  nose_reasons_bar_plot = create_nose_reasons_bar_plot(sets_qc_color) |>
    tar_target()
  datasets_sizes_plot = create_dataset_sizes_plot(sets_qc_color) |>
    tar_target()
  mmr_logtransform_plot = create_mmr_logtransform_plots(se_mmr_combine) |>
    tar_target()
  technical_replicates_plot = create_technical_replicate_plot(se_pca_g01[[
    "AN006191"
  ]]) |>
    tar_target()
  total_vs_tr_rsd_plot = create_total_vs_tr_rsd_plot(sets_qc_color_rsd) |>
    tar_target()
  example_confound_plot_454 = create_example_confound_plot(se_pca_g34[[
    "AN000454"
  ]]) |>
    tar_target()
  example_confound_plot_6863 = create_example_confound_plot(
    se_pca_g20[[
      "AN006863"
    ]],
    "cohort",
    jitter = "yes"
  ) |>
    tar_target()
  status_heatmap_top90_plot = create_status_heatmap(
    parsed_percentage_overall,
    order_n = "yes",
    trim_90 = "yes",
    use_log = "no"
  ) |>
    tar_target()

  status_heatmap_top90_presentation_plot = create_status_heatmap(
    parsed_percentage_overall,
    order_n = "yes",
    trim_90 = "yes",
    use_log = "no",
    column_title = "Overall Statuses   Green: 2016 (33%)   Yellow: 2543 (41%)   Red: 1640 (26%)",
    column_title_side = "top",
    column_title_gp = grid::gpar(fontsize = 20, fontface = "bold")
  ) |>
    tar_target()
  status_heatmap_all_plot = create_status_heatmap(
    parsed_percentage_overall,
    order_n = "yes",
    trim_90 = "no",
    use_log = "yes"
  ) |>
    tar_target()
  negatives_as_missing_plot = plot_neg_tests(
    sets_neg_test,
    nbin = 100,
    use_subset = "all"
  ) |>
    tar_target()

  negatives_as_missing_table = create_negatives_as_missing_table(
    sets_neg_test_result
  ) |>
    tar_target()

  percent_missingnes_plot = create_percent_missingness_plot(not_gray_pca) |>
    tar_target()

  non_technical_rsd_plot = create_non_technical_rsd_plot(non_technical_rsd) |>
    tar_target()

  data_based_cutoffs_plot = create_databased_cutoffs_plot(
    sets_percent_missing_result,
    sets_median_correlation_result,
    sets_rsd_result,
    sets_pc_number_result,
    data_limits
  ) |>
    tar_target()
  example_raw_log_plot = create_example_raw_log_plot() |>
    tar_target()

  count_nmostcommon_barplot = create_count_nmostcommon_barplot(
    sets_qc_color_rsd
  ) |>
    tar_target()

  colored_cutoffs_plots = list(
    n_ssf = list(
      plot = count_nmostcommon_barplot,
      formula = "$\n\\text{status}_{n} = \\begin{cases} \\text{red} & \\text{if}\\ \\ N \\le 2 \\\\ \\text{yellow} & \\text{if}\\ \\ 2 < N \\le 4 \\\\ \\text{green} & \\text{if}\\ \\ N \\ge 5\\end{cases}$",
      location = c(15, 600)
    ),
    pm = list(
      plot = data_based_cutoffs_plot$pm,
      formula = c(
        "$\\text{status}_{pm} = \\begin{cases} \\text{green} & \\text{if}\\ \\ x \\le \\tilde{x} + 2  SD \\\\ \\text{yellow} & \\text{if}\\ \\ \\tilde{x} + 2 SD < x \\le \\tilde{x} + 4  SD\\\\  \\text{red} & \\text{if}\\ \\ x > \\tilde{x} + 4  SD \\end{cases} $",
        "$\\text{status}_{lc} = \\begin{cases} \\text{green} & \\text{if}\\  \\ \\text{pm} > 10\\% \\ \\& \\ \\text{P}_{LC} \\le 0.05 \\\\ \\text{yellow} & \\text{if}\\  \\ \\text{pm} > 10\\% \\ \\& \\ \\text{P}_{LC} > 0.05 \\\\ \\end{cases}$"
      ),
      location = c(57, 450, 57.6, 250)
    ),
    rsd = list(
      plot = data_based_cutoffs_plot$rsd,
      formula = "$\\text{status}_{rsd} = \\begin{cases} \\text{green} & \\text{if}\\  \\ x \\le \\tilde{x} + 2  SD \\\\ \\text{yellow} & \\text{if}\\ \\ \\tilde{x} + 2 SD < x \\le \\tilde{x} + 4  SD\\\\ \\text{red} & \\text{if}\\ \\ x > \\tilde{x} + 4  SD \\end{cases}$",
      location = c(1.16, 1000)
    ),
    med_cor = list(
      plot = data_based_cutoffs_plot$med_cor,
      formula = "$\\text{status}_{cor} = \\begin{cases} \\text{green} & \\text{if}\\ \\ x \\ge \\tilde{x} - 2  SD \\\\ \\text{yellow} & \\text{if}\\ \\ \\tilde{x} - 2  SD > x \\ge \\tilde{x} - 4  SD\\\\ \\text{red} & \\text{if}\\ \\ x < \\tilde{x} - 4  SD \\end{cases}$",
      location = c(-.5, 300)
    ),
    pc_90 = list(
      plot = data_based_cutoffs_plot$pc_90,
      formula = "$\\text{status}_{90} = \\begin{cases} \\text{green} & \\text{if}\\  \\ x \\le \\tilde{x} + 2  SD \\\\ \\text{yellow} & \\text{if}\\ \\ \\tilde{x} + 2  SD \\ < x \\le \\tilde{x} + 4  SD\\\\ \\text{red} & \\text{if}\\ \\ x > \\tilde{x} + 4  SD \\end{cases} $",
      location = c(2.15, 250)
    )
  ) |>
    tar_target()

  overall_status_with_time_plot = plot_overall_proportion_status_by_time(
    not_gray_pca
  ) |>
    tar_target()

  colored_cutoffs_files = render_colored_cutoffs_plots(colored_cutoffs_plots) |>
    tar_target()

  pca_example_green_1 = create_pca_example_plots(
    se_pca_g01[["AN002342"]]
  ) |>
    tar_target()
  pca_example_green_2 = create_pca_example_plots(
    se_pca_g25[["AN007332"]]
  ) |>
    tar_target()
  pca_example_green_3 = create_pca_example_plots(
    se_pca_g03[["AN004948"]]
  ) |>
    tar_target()
  pca_example_red_1 = create_pca_example_plots(
    se_pca_g01[["AN000694"]]
  ) |>
    tar_target()
  pca_example_red_2 = create_pca_example_plots(
    se_pca_g01[["AN002902"]]
  ) |>
    tar_target()
  pca_example_red_3 = create_pca_example_plots(
    se_pca_g01[["AN006263"]]
  ) |>
    tar_target()
  study_status_comparison_table = compare_study_statuses(not_gray_pca) |>
    tar_target()

  parsed_percentage_csv = create_csv_file(
    parsed_percentage_overall,
    out_file = "outputs/parsed_percentage_overall.csv"
  ) |>
    tar_target()
  sets_qc_color_csv = create_csv_file(
    sets_qc_color_rsd,
    out_file = "outputs/sets_qc_color_status.csv"
  ) |>
    tar_target()

  poster_images = write_poster_images(list(
    count_nmostcommon_barplot = count_nmostcommon_barplot,
    percent_missing_plot = data_based_cutoffs_plot$pm,
    max_observed_rsd = data_based_cutoffs_plot$rsd,
    median_correlation = data_based_cutoffs_plot$med_cor,
    pc_90 = data_based_cutoffs_plot$pc_90
  )) |>
    tar_target()
})

docs_t = tar_assign({
  manuscript = tar_quarto("docs/manuscript.qmd")
  supplemental_materials = tar_quarto("docs/supplemental_materials.qmd")
  reproducibility_report = tar_quarto("docs/reproducibility.qmd")
  contains_negatives_report = tar_quarto("docs/contains_negatives.qmd")
  negatives_testing_report = tar_quarto("docs/negatives_testing_as_missing.qmd")
  mean_median_ratios_report = tar_quarto(
    "docs/mean_median_ratios_for_logdetection.qmd"
  )
  setting_databased_cutoffs_report = tar_quarto(
    "docs/setting_databased_cutoffs.qmd"
  )
  iecm2026_abstract = tar_quarto("docs/iecm2026_abstract.qmd")
  iecm2026_presentation = tar_quarto("docs/iecm_presentation.qmd")

  cancer_metabolism_poster = tar_quarto("docs/cancermetabolism_poster.qmd")
})

# manuscript_t = tar_quarto(
#   manuscript,
#   "docs/manuscript.qmd"
# )

# reproducibility_t = tar_quarto(
#   reproducibility_report,
#   "docs/reproducibility.qmd"
# )

# contains_negatives_report_t = tar_quarto(
#   contains_negatives_report,
#   "docs/contains_negatives.qmd"
# )

# negatives_testing_report_t = tar_quarto(
#   negatives_testing_report,
#   "docs/negatives_testing_as_missing.qmd"
# )

# mean_median_ratios_report_t = tar_quarto(
#   mean_median_ratios_report,
#   "docs/mean_median_ratios_for_logdetection.qmd"
# )

# setting_databased_cutoffs_report_t =
#   tar_quarto(setting_databased_cutoffs, "docs/setting_databased_cutoffs.qmd")

# iecm2026_abstract_t = tar_quarto(
#   iecm2026_abstract,
#   "docs/iecm2026_abstract.qmd"
# )
# setup_map = tar_map(
#   json_all_map[[4]],
#   tar_target(setup, run_setup)
# )

list(
  repaired_datasets_t,
  ancillary_datasets_t,
  mwtab_ftp_file_t,
  mwtab_raw_files_t,
  report_file_t,
  processed_t,
  processed_group_t,
  sets_map,
  se_techreps_all_t,
  se_mmr_combine_t,
  se_negative_information_t,
  se_qc_combine_t,
  sets_neg_t,
  sets_neg_test_t,
  sets_neg_test_result_t,
  sets_percent_missing_t,
  sets_median_correlation_t,
  sets_qc_evaluation_t,
  sets_rsd_t,
  sets_pc_number_t,
  data_limits_t,
  sets_qc_reports_t,
  sets_tr_total_rsd_t,
  sets_confounded_t,
  actual_analysis_t,
  figures_tables_t,
  docs_t
)
