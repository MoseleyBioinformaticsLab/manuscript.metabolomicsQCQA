detect_technical_replicate_samples = function(
  se_data,
  string_method = "cosine"
) {
  # possible replicate datasets to work with:
  #  AN001764 - no replicate in the metadata; THIS IS NOT ACTUALLY REPLICATES GROUPING TOGETHER!
  #  AN004485 - has biological replicate in metadata;
  #  AN003552 - no replicate in the metadata, maybe replicates? Hard to tell
  #  AN006191 - has triplicate technical replicates
  #
  # how to detect these?
  # Can we correlate leveshtein distances with correlation based distances?

  # se_pca = tar_read(se_pca_g01); se_data = se_pca[["AN006191"]]; tar_source("R")
  # se_pca = tar_read(se_pca_g01); se_data = se_pca[["AN006248"]]; tar_source("R")
  # se_pca = tar_read(se_pca_g01); se_data = se_pca[["AN000048"]]; tar_source("R")

  # need the ici data here too!
  pca_data = get_specific_metadata(se_data, "pca_groups")
  se_ici = get_specific_metadata(se_data, "icikt")$cor
  ici_square = ICIKendallTau::long_df_2_cor_matrix(se_ici)

  last_run = check_qc_outputs(se_data)

  if (is.null(last_run$pca)) {
    return(NULL)
  }

  has_qc = FALSE
  pca_index = last_run$pca[length(last_run$pca)]
  pca_data_use = pca_data[[pca_index]]

  se_vardata = get_vardata(se_data)
  se_vardata = se_vardata |>
    dplyr::filter(is.na(removed))
  if (any(se_vardata$experiment_or_qc %in% "qc")) {
    has_qc = TRUE
    qc_samples = se_vardata |>
      dplyr::filter(experiment_or_qc %in% "qc", is.na(removed)) |>
      dplyr::pull(sample_id)
    if (length(qc_samples) > 2) {
      possible_pca = c("all", "not_outlier")
      last_run$pca = base::intersect(last_run$pca, possible_pca)
      pca_index = last_run$pca[length(last_run$pca)]
      pca_data_use = pca_data[[pca_index]]
    }
  }
  ici_order = pca_data_use$order$ici_order
  ici_square = ici_square[ici_order, ici_order]
  string_dist = calculate_stringdist_distances(ici_order, "cosine")
  ici_dist = 1 - ici_square

  order_data = pca_data_use$order$dendrogram$indices
  ici_dist = ici_dist[order_data, order_data]
  string_dist = string_dist[order_data, order_data]

  ici_df = ICIKendallTau::cor_matrix_2_long_df(ici_dist) |>
    dplyr::mutate(cor_dist = cor)
  string_df = ICIKendallTau::cor_matrix_2_long_df(string_dist) |>
    dplyr::mutate(string_dist = cor)

  dist_df = dplyr::left_join(
    ici_df[, c("s1", "s2", "cor_dist")],
    string_df[, c("s1", "s2", "string_dist")],
    by = c("s1", "s2")
  )

  dist_df = dist_df |>
    dplyr::filter(!(s1 == s2))

  dist_summary = dist_df |>
    dplyr::summarise(
      sd_cor = sd(cor_dist),
      mean_cor = mean(cor_dist),
      sd_string = sd(string_dist),
      mean_string = mean(string_dist),
      limit_cor = mean_cor - (2.5 * sd_cor),
      limit_string = mean_string - (1 * sd_string)
    )

  dist_df = dist_df |>
    dplyr::mutate(
      replicate = dplyr::case_when(
        cor_dist <= dist_summary$limit_cor &
          string_dist <= dist_summary$limit_string ~ 1,
        TRUE ~ 0
      )
    )
  dist_rle = rle_2_df(rle(dist_df$replicate))

  dist_rle$locs = vector(mode = "list", length = nrow(dist_rle))

  if (!any(dist_rle$value == 1)) {
    return(NULL)
  }

  for (irow in seq_len(nrow(dist_rle))) {
    if (irow == 1) {
      dist_rle$locs[[irow]] = seq(1, dist_rle$length[irow])
    } else {
      prev_loc = dist_rle[irow - 1, ]
      start_loc = prev_loc$locs[[1]][prev_loc$length] + 1
      dist_rle$locs[[irow]] = seq(
        start_loc,
        start_loc + dist_rle$length[irow] - 1
      )
    }
  }
  dist_rle = dist_rle |>
    dplyr::filter(value == 1)
  dist_rle$replicate_group = paste0("r", seq_len(nrow(dist_rle)))

  replicate_samples = purrr::map(
    dist_rle$locs,
    \(in_loc) {
      tmp_df = dist_df[in_loc, ]
      sort(unique(unlist(tmp_df[, c("s1", "s2")])))
    }
  ) |>
    unique()
  names(replicate_samples) = paste0(
    "technical_replicate_",
    seq_len(length(replicate_samples))
  )
  replicate_df = tibble::enframe(
    replicate_samples,
    name = "replicate_group",
    value = "sample_id"
  ) |>
    tidyr::unnest(cols = sample_id)

  if (sum(duplicated(replicate_df$sample_id)) > 0) {
    warning("Samples in multiple replicates, returning NULL.")
    return(NULL)
  }

  n_rep = nrow(replicate_df)
  n_samples = nrow(ici_square)
  if ((n_rep / n_samples) < 0.5 && !has_qc) {
    warning(
      "Number of samples in replicates are not at least 50% of samples, returning NULL."
    )
    return(NULL)
  }

  return(replicate_df)
}


calculate_stringdist_distances = function(in_strings, method = "jaccard") {
  n_strings = length(in_strings)
  out_matrix = matrix(NA, nrow = n_strings, ncol = n_strings)
  rownames(out_matrix) = colnames(out_matrix) = in_strings

  for (i_string in seq(1, n_strings)) {
    rem_strings = seq(i_string, n_strings)
    rem_dists = stringdist::stringdist(
      in_strings[i_string],
      in_strings[rem_strings],
      method = method
    )
    out_matrix[i_string, rem_strings] = rem_dists
    out_matrix[rem_strings, i_string] = rem_dists
  }
  out_matrix
}

finding_n_per_ssf_1 = function(sets_qc_color) {
  n_per_ssf = sets_qc_color$n_samples_ssf

  split_n = strsplit(n_per_ssf, ":", fixed = TRUE)
  what_n = purrr::map_chr(split_n, \(in_n) {
    uniq_n = unique(as.numeric(in_n))
    if (length(uniq_n) == 1) {
      if (!is.na(uniq_n) && (uniq_n == 1)) {
        return("hit")
      } else {
        return("miss")
      }
    } else {
      return("miss")
    }
  })
}


finding_replicate_metadata = function() {
  # tar_source("R")
  pca_to_load = c(
    "se_pca_g01",
    "se_pca_g02",
    "se_pca_g03",
    "se_pca_g04",
    "se_pca_g05",
    "se_pca_g06",
    "se_pca_g07",
    "se_pca_g08"
  )

  possible_replicates = purrr::map(pca_to_load, \(in_pca) {
    se_pca = tar_read_raw(in_pca)

    rep_info = purrr::imap(se_pca, \(in_data, id) {
      if (nrow(in_data) == 0) {
        return(NULL)
      }
      f_types = get_specific_metadata(in_data, "factor_types")
      tibble::tibble(
        id = id,
        factors = f_types |>
          dplyr::filter(
            grepl("technical", factor, ignore.case = TRUE),
            type %in% c("subject_sample_factor", "additional_sample_data")
          ) |>
          dplyr::pull(factor)
      )
    }) |>
      purrr::list_rbind()
    rep_info
  }) |>
    purrr::list_rbind()
  possible_replicates
}

technical_replicate_info_analysis = function(not_gray_pca) {
  # tar_load(not_gray_pca); tar_source("R")
  has_tr = not_gray_pca |>
    dplyr::filter(technical_replicates_detected %in% "yes")

  tr_green = has_tr |>
    dplyr::filter(technical_replicates_status %in% "green")
  tr_yellow = has_tr |>
    dplyr::filter(technical_replicates_status %in% "yellow")
  uniq_green = unique(tr_green$technical_replicates_metadata)

  list(
    n_overall = nrow(has_tr),
    n_green = nrow(tr_green),
    n_yellow = nrow(tr_yellow),
    field_green = rle_2_df(rle(sort(tr_green$technical_replicates_metadata)))
  )
}


sets_calculate_tr_total_rsd = function(
  sets_pca,
  sets_qc_color_confounds
) {
  # sets_pca = tar_read(se_pca_g01); tar_load(sets_qc_color_confounds); tar_source("R")
  # sets_pca = tar_read(se_pca_g30); tar_load(sets_qc_color_confounds); tar_source("R")
  set_size = object.size(sets_pca) * 1e-9

  n_cores = future::nbrOfWorkers()
  if (set_size > 10) {
    plan(multicore, workers = ceiling(n_cores / 2))
  }
  out_rsd = furrr::future_map(
    sets_pca,
    calculate_tr_total_rsd,
    sets_qc_color_confounds
  ) |>
    purrr::list_rbind()
  plan(multicore, workers = n_cores)
  out_rsd
}


calculate_tr_total_rsd = function(se_data, sets_qc_color_confounds) {
  # se_data = sets_pca[[17]]
  # se_data = sets_pca[[18]]
  last_run = check_qc_outputs(se_data)
  if (is.null(last_run$pca)) {
    return(NULL)
  }

  pca_data = get_specific_metadata(se_data, "pca_groups")
  pca_index = last_run$pca[length(last_run$pca)]
  pca_data_use = pca_data[[pca_index]]

  if (is.null(pca_data_use$rsd$all_rsd)) {
    return(NULL)
  }

  total_rsd = pca_data_use$rsd$all_rsd |>
    dplyr::filter(data %in% "n") |>
    dplyr::filter_out(rsd == 0, !is.na(rsd), !is.nan(rsd), !is.infinite(rsd)) |>
    dplyr::summarise(
      total_rsd_mean = mean(rsd, na.rm = TRUE),
      total_rsd_median = median(rsd, na.rm = TRUE)
    )

  use_id = metadata(se_data)$mwtab$ID
  use_status = sets_qc_color_confounds |>
    dplyr::filter(internal_id %in% use_id)

  if (use_status$technical_replicates_detected %in% "yes") {
    rep_df = use_status$technical_replicates_df[[1]]
    tr_rsd = calculate_tr_rsd(se_data, rep_df)
  } else {
    tr_rsd = tibble::tibble(
      technical_replicate_rsd_mean = NA,
      technical_replicate_rsd_median = NA
    )
  }
  out_rsd = dplyr::bind_cols(total_rsd, tr_rsd)
  out_rsd$internal_id = use_id
  return(out_rsd)
}


calculate_tr_rsd = function(
  se_data,
  rep_df
) {
  count_data = assays(se_data)$normalized
  count_df = count_data |> tibble::as_tibble(rownames = "feature_id")
  count_long = count_df |>
    tidyr::pivot_longer(
      -feature_id,
      values_to = "counts",
      names_to = "sample_id"
    )
  count_long = dplyr::left_join(rep_df, count_long, by = "sample_id")
  count_rsd = count_long |>
    dplyr::group_by(replicate_group, feature_id) |>
    dplyr::summarise(
      mean = mean(counts, na.rm = TRUE),
      sd = sd(counts, na.rm = TRUE),
      rsd = sd / mean,
      n_present = sum(!is.na(counts)),
      .groups = "drop"
    )
  tr_summary = count_rsd |>
    dplyr::filter_out(
      rsd == 0,
      !is.na(rsd),
      !is.nan(rsd),
      !is.infinite(rsd)
    ) |>
    dplyr::summarise(
      technical_replicate_rsd_mean = mean(rsd, na.rm = TRUE),
      technical_replicate_rsd_median = median(rsd, na.rm = TRUE)
    )
  return(tr_summary)
}

add_rsd_calculate_modes_status = function(
  sets_qc_color_confounds,
  sets_tr_total_rsd
) {
  sets_merged = dplyr::left_join(
    sets_qc_color_confounds,
    sets_tr_total_rsd,
    by = "internal_id"
  )

  mode_technical = calculate_mode(sets_merged$technical_replicate_rsd_median)

  sets_merged = sets_merged |>
    dplyr::mutate(
      total_rsd_vs_tr_mode_status = dplyr::case_when(
        total_rsd_median <= mode_technical ~ "lower",
        is.na(total_rsd_median) ~ "unknown",
        TRUE ~ "higher"
      )
    )
  return(sets_merged)
}

calculate_rsd_differences = function(sets_qc_color_rsd) {
  # tar_load(sets_qc_color_rsd)
  has_rsd = sets_qc_color_rsd |>
    dplyr::filter_out(
      is.na(total_rsd_median) |
        is.na(technical_replicate_rsd_median)
    ) |>
    dplyr::mutate(
      non_technical_rsd = total_rsd_median - technical_replicate_rsd_median
    ) |>
    dplyr::filter_out(non_technical_rsd <= 0)
  has_rsd
}

sets_filter_has_techreplicates = function(sets_pca, useful_rsd_diffs) {
  # sets_pca = tar_read(se_pca_g01); tar_load(useful_rsd_diffs); tar_source("R")
  tmp_present = base::intersect(names(sets_pca), useful_rsd_diffs$internal_id)
  out_pca = sets_pca[tmp_present]
  out_pca
}


check_what_limits_for_technical_replicates = function(se_techreps_all) {
  # se_techreps_all = readRDS("resources/se_techreps_all_2026-12-01.rds");  tar_source("R")

  se_dists = purrr::map(
    se_techreps_all,
    detect_technical_replicate_samples_lv_graph,
    string_method = "lv",
    cor_sd_limit = 2.25,
    .progress = TRUE
  )
}

detect_technical_replicate_samples_lv_graph = function(
  se_data,
  string_method = "lv",
  cor_sd_limit = 2.25,
  string_sd_limit = 2
) {
  # se_data = se_techreps_all[[1]]; string_method = "lv"; cor_sd_limit = 2.25; string_sd_limit = 2
  # se_data = se_techreps_all[[6]]; string_method = "lv"; cor_sd_limit = 2.25; string_sd_limit = 2
  has_qc = FALSE
  se_vardata = get_vardata(se_data)
  se_vardata = se_vardata |>
    dplyr::filter(is.na(removed))

  use_pca = get_last_pca_check_qc(se_data)
  if (any(se_vardata$experiment_or_qc %in% "qc")) {
    has_qc = TRUE
    qc_samples = se_vardata |>
      dplyr::filter(experiment_or_qc %in% "qc", is.na(removed)) |>
      dplyr::pull(sample_id)
    if (length(qc_samples) > 2) {
      use_pca = get_last_pca_check_qc(se_data, "yes")
    }
  }

  se_ici = get_specific_metadata(se_data, "icikt")$cor
  ici_square = ICIKendallTau::long_df_2_cor_matrix(se_ici)

  ici_order = use_pca$order$ici_order
  ici_square = ici_square[ici_order, ici_order]
  string_dist = calculate_stringdist_distances(ici_order, string_method)
  ici_dist = 1 - ici_square

  order_data = use_pca$order$dendrogram$indices
  ici_dist = ici_dist[order_data, order_data]
  string_dist = string_dist[order_data, order_data]

  ici_df = ICIKendallTau::cor_matrix_2_long_df(ici_dist) |>
    dplyr::mutate(cor_dist = cor)
  string_df = ICIKendallTau::cor_matrix_2_long_df(string_dist) |>
    dplyr::mutate(string_dist = cor)

  dist_df = dplyr::left_join(
    ici_df[, c("s1", "s2", "cor_dist")],
    string_df[, c("s1", "s2", "string_dist")],
    by = c("s1", "s2")
  )

  dist_df = dist_df |>
    dplyr::filter(!(s1 == s2))

  extra_label = purrr::map_chr(seq_len(nrow(dist_df)), \(in_row) {
    paste0(sort(c(dist_df$s1[in_row], dist_df$s2[in_row])), collapse = ":")
  })

  dist_df = dist_df[!duplicated(extra_label), ]

  dist_summary = dist_df |>
    dplyr::summarise(
      sd_cor = sd(cor_dist),
      mean_cor = mean(cor_dist),
      sd_string = sd(string_dist),
      mean_string = mean(string_dist),
      limit_cor = mean_cor - (cor_sd_limit * sd_cor),
      limit_string = max(c(
        min(string_dist),
        mean_string - (string_sd_limit * sd_string)
      ))
    )

  dist_df = dist_df |>
    dplyr::mutate(
      replicate = dplyr::case_when(
        cor_dist <= dist_summary$limit_cor &
          string_dist <= dist_summary$limit_string ~ 1,
        TRUE ~ 0
      )
    )

  if (sum(dist_df$replicate) == 0) {
    grouped_df = NULL
  } else {
    replicate_nodes = dist_df |>
      dplyr::filter(replicate == 1) |>
      dplyr::transmute(from = s1, to = s2) |>
      tidygraph::as_tbl_graph()

    communities = replicate_nodes |>
      igraph::as.igraph() |>
      igraph::cluster_walktrap()

    grouped_list = split(communities$names, communities$membership)
    grouped_df = purrr::imap(grouped_list, \(in_group, in_id) {
      tibble::tibble(
        sample_id = in_group,
        replicate_group = paste0("technical_replicate_", in_id)
      )
    }) |>
      purrr::list_rbind() |>
      dplyr::arrange(sample_id, replicate_group)

    # if we have qc samples, we check how much of the samples came back
    # as technical replicates. If they are < 50%, then more than likely
    # **only** the qc samples should be technical replicates, not anything
    # else detected.
    if (has_qc) {
      n_samples = length(unique(unlist(dist_df[, c("s1", "s2")])))
      n_tech_rep = nrow(grouped_df)
      tech_rep_to_samples = n_tech_rep / n_samples
      if (tech_rep_to_samples < 0.5) {
        grouped_df = grouped_df |>
          dplyr::filter(sample_id %in% qc_samples)
      }
      if (nrow(grouped_df) == 0) {
        grouped_df = NULL
      }
    }
  }

  list(
    dist = dist_df,
    summary = dist_summary,
    replicates = grouped_df,
    has_qc = has_qc
  )
}
