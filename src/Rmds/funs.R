
#' Plot color palette
#' 
#' @param cols_in Character vector containing colors to plot
#' @param ... Additional arguments to pass to ggplot
#' @return ggplot object
#' @export
plot_color_palette <- function(cols_in, ...) {
  
  if (is.null(names(cols_in))) {
    cols_in <- set_names(cols_in)
  }
  
  col_df <- tibble::tibble(color = factor(names(cols_in), names(cols_in)))
  
  res <- ggplot2::ggplot(col_df, aes(x = "color", fill = color)) +
    ggplot2::geom_bar(...) +
    ggplot2::scale_fill_manual(values = cols_in) +
    ggplot2::theme_void()
  
  res
}

#' Create labeller function to add cell n labels
#' 
#' @param sobj_in Seurat object or data.frame containing plot data.
#' @param lab_col meta.data column containing cell groups.
#' @param nm Should cell group be included in label.
#' @param sep Separator to use for labels.
#' @return Labeller function
#' @export
get_nlab_fun <- function(df_in, lab_col = NULL, nm = TRUE, sep = "\n") {
  
  if (!is.null(lab_col)) {
    df_in <- df_in %>%
      group_by(!!sym(lab_col))
  }
  
  labs <- df_in %>%
    summarize(n = n(), .groups = "drop") %>%
    distinct() %>%
    arrange(desc(n)) %>%
    mutate(
      n = format(n, big.mark = ",", scientific = FALSE),
      n = str_trim(n),
      n = str_c("n = ", n)
    )
  
  if (nm && !is.null(lab_col)) {
    labs <- labs %>%
      mutate(n = str_c(!!sym(lab_col), sep, "(", n, ")"))
  }
  
  if (is.null(lab_col)) {
    return(pull(labs, "n"))
  }
  
  labs <- set_names(
    x  = pull(labs, "n"),
    nm = pull(labs, lab_col)
  )
  
  # res <- as_labeller(labs)
  
  res <- function(x) labs[x]
  
  res
}

# Remove paths and fastq info from sample names
trim_path <- function(input_df, rm_str = NULL, file_col = "sample") {
  
  file_sym <- sym(file_col)
  
  res <- input_df %>%
    mutate(!!file_sym := base::basename(!!file_sym))
  
  if (!is.null(rm_str)) {
    for (i in rm_str) {
      res <- res %>%
        mutate(!!file_sym := str_remove(!!file_sym, i))
    }
  }
  
  res
}

# Function to remove string common to all sample names  
remove_com_str <- function(input_str, input_names = NULL, sep = "_") {
  
  if (is.null(input_names)) {
    input_names <- input_str
  }
  
  input_names <- input_names %>%
    unique()
  
  # Unique strings in keys
  uniq_strs <- input_names %>%
    str_split(sep) %>%
    unlist() %>% 
    unique()
  
  uniq_strs <- uniq_strs[uniq_strs != ""]
  
  # Identify strings that are present in every key
  common_strs <- NULL
  
  for (i in uniq_strs) {
    str_num <- input_names %>%
      str_detect(i) %>%
      (function(x) length(x[x == T]))
    
    if (str_num == length(input_names)) {
      common_strs <- c(common_strs, i)
    }
  }
  
  if (is.null(common_strs)) {
    return(input_str)
  }
  
  # Duplicate sep that needs to be removed
  internal_sep <- str_c(sep, sep)
  
  common_strs <- common_strs %>%
    purrr::reduce(str_c, sep = "|")
  
  res <- input_str %>%
    str_remove(common_strs) %>%
    str_remove_all(internal_sep) %>%
    str_remove(str_c("^", sep)) %>%
    str_remove(str_c(sep, "$"))
  
  res
}

# Remove strings that are common in all sample names
remove_com_key <- function(input_df, key_col = "sample", sep = "_") {
  
  # Get unique keys
  input_names <- input_df[, key_col] %>%
    unique() %>%
    unlist() %>%
    as.character()
  
  # Remove common string from keys
  key_sym <- sym(key_col)
  
  res <- input_df %>%
    mutate(!!key_sym := remove_com_str(!!key_sym, input_names, sep = sep))
  
  res
}

# Function to retrieve unique gene names
get_uniq_names <- function(input_df) {
  input_df %>%
    dplyr::select(name) %>%
    unique()
}

# Shorten sample names
shorten_names <- function(nm, ...) {
  if (!is_empty(list(...))) {
    nm <- nm %>%
      str_remove_all(...)
  }
  
  nm %>%
    str_remove_all("^NF_|_mNETseq") %>%
    str_remove_all("[\\-_]+$")
}

# Set axis breaks as the limits
breaks_limits <- function(x) {
  
  round_down <- function(x, to = 10) {
    # res <- to * (res %/% to + as.logical(res %% to))  # this rounds up
    res <- abs(x)
    res <- to * (res %/% to)
    
    res[x < 0] <- res[x < 0] * -1
    
    res
  }
  
  count_digits <- function(x) {
    res <- floor(log10(abs(x))) + 1
    res[!is.finite(res)] <- 0
    res
  }
  
  # Remove padding from limits
  pad_f  <- 0.05
  no_pad <- diff(x) / (pad_f * 2 + 1)
  pad    <- no_pad * pad_f
  
  x[1] <- x[1] + pad
  x[2] <- x[2] - pad
  
  # Round down limits
  to         <- count_digits(x)
  to         <- to - 2
  to[to < 0] <- 0
  to         <- 10 ^ to
  
  res <- round_down(x, to)
  
  res[x < 10] <- round(x[x < 10], 1)
  
  res
}

# Extract distance genes are separated using gene list file name
extract_sep_info <- function(x) {
  res <- x %>%
    basename() %>%
    str_extract("[0-9]+(?=ksep)")
  
  res
}

# Format sample names for plotting
format_sample_names <- function(df_in, key_vec = sam_lnms, add_grp = FALSE) {
  if (add_grp) {
    df_in <- df_in %>%
      separate(
        sample,
        into   = c(NA, "group"),
        sep    = "-",
        extra  = "merge",
        remove = FALSE
      )
  }
  
  res <- df_in %>%
    mutate(sample = key_vec[sample]) %>%
    separate(sample, into = c("treat", "rep"), sep = REP_SEP, remove = FALSE)
  
  res
}

# Create QC bar graphs
create_qc_bars <- function(df_in, grp_df, grp_lvls = NULL, sam_lvls = NULL, met_lvls = NULL, plot_cols = NULL,
                           lab_metric = NULL, lab_div = 1e6, lab_unit = "million", lab_size = 9, n_rows = 1, ...) {
  
  # Calculate metrics
  clmns <- "sample"
  
  if ("grp" %in% names(df_in)) {
    clmns <- c("grp", clmns)
  }
  
  res <- df_in %>%
    group_by(!!!syms(clmns)) %>%
    mutate(
      reads = sum(value),
      frac  = value / reads
    ) %>%
    ungroup()
  
  # Create bar label
  if (!is.null(lab_metric)) {
    if (any(!lab_metric %in% res$metric)) {
      stop(str_c("Metrics (", str_c(lab_metric, collapse = ", "), ") not found in data.frame."))
    }
    
    lab_df <- res %>%
      dplyr::filter(metric %in% lab_metric) %>%
      group_by(!!!syms(clmns)) %>%
      summarize(
        lab     = sum(value) / lab_div,
        lab     = round(lab, 1),
        lab     = str_c(lab, " ", lab_unit),
        .groups = "drop"
      ) %>%
      ungroup() %>%
      dplyr::select(all_of(clmns), lab)
    
    res <- res %>%
      left_join(lab_df, by = clmns)
  }
  
  # Add group names
  if (!"grp" %in% names(res) && !is.null(grp_df)) {
    if (!all(unique(res$sample) %in% grp_df$sample)) {
      warning("Not all samples present in data are included in grp_df, some samples not shown.")
    }
    
    res <- res %>%
      left_join(grp_df, by = "sample") %>%
      dplyr::filter(!is.na(grp))
  }
  
  # Set factor levels
  if (!is.null(grp_lvls)) {
    if (!all(unique(res$grp) %in% grp_lvls)) {
      warning("Not all groups present in data are included in grp_lvls, some groups not shown.")
    }
    
    res <- res %>%
      dplyr::filter(grp %in% grp_lvls) %>%
      mutate(grp = fct_relevel(grp, grp_lvls))
  }
  
  if (!is.null(sam_lvls)) {
    if (!all(unique(res$sample) %in% names(sam_lvls))) {
      warning("Not all samples present in data are included in sam_lvls.")
    }
    
    res <- res %>%
      dplyr::filter(sample %in% names(sam_lvls)) %>%
      mutate(
        sample = recode(sample, !!!sam_lvls),
        sample = fct_relevel(sample, sam_lvls)
      )
  }
  
  if (!is.null(met_lvls)) {
    if (!all(unique(res$metric) %in% met_lvls)) {
      warning("Not all metrics present in data are included in met_lvls, some metrics not shown.")
    }
    
    res <- res %>%
      dplyr::filter(metric %in% met_lvls) %>%
      mutate(metric = fct_relevel(metric, met_lvls))
  }
  
  # Create bar graphs
  res <- res %>%
    ggplot(aes(sample, frac, fill = metric)) +
    geom_col(color = "white", size = 0.3, ...) +
    
    guides(fill = guide_legend(nrow = 3)) +
    
    theme_info +
    theme(
      plot.margin     = margin(5, 5, 5, 40),
      legend.position = "top",
      legend.title    = element_blank(),
      strip.text      = element_text(size = 10),
      axis.title      = element_blank(),
      axis.text.x     = element_text(angle = 45, hjust = 1)
    )
  
  # Split into facets
  if ("grp" %in% names(df_in) || !is.null(grp_df)) {
    res <- res +
      facet_wrap(~ grp, scales = "free_x", nrow = n_rows)
  }
  
  # Add plot labels
  if (!is.null(lab_metric)) {
    res <- res +
      geom_text(
        aes(y = 0.1, label = lab),
        check_overlap = TRUE,
        angle         = 90,
        hjust         = 0,
        size          = lab_size / .pt
      )
  }
  
  # Set plot colors
  if (!is.null(plot_cols)) {
    res <- res +
      scale_fill_manual(values = plot_cols)
  }
  
  res
}

#' Helper to check that categorical variables appear an equal number of times
#'
#' @param df_in tibble or data.frame
#' @param clmns Columns to check. An error will be thrown if variables stored
#' in each column are not present an equal number of times. If set to NULL all
#' columns of type character are checked.
#' @param warn If set to TRUE, instread of throwing an error, a warning will be
#' displayed.
#' @param quiet If set to TRUE, messages and warnings will not be shown.
#' @return Messages, warnings, and errors describing the results
#' @export
check_group_size <- function(df_in, clmns = NULL, warn = FALSE, quiet = FALSE) {
  
  .check_clmns <- function(df, cls) {
    res <- cls %>%
      map(~ {
        lens <- unique(table(df[[.x]]))
        
        if (length(lens) != 1) {
          .x
          
        } else if (!quiet) {
          message(.x, ": ", lens)
        }
      })
    
    res <- purrr::discard(res, is.null)
  }
  
  # Identify character columns
  other_clmns <- df_in %>%
    select_if(is.character) %>%
    names()
  
  other_clmns <- other_clmns[!other_clmns %in% clmns]
  
  # Identify other columns to warn
  if (!quiet && !is.null(clmns)) {
    warn <- df_in %>%
      .check_clmns(other_clmns)
    
    if (length(warn) > 0) {
      warn <- str_c(warn, collapse = ", ")
      
      warning("Groups in other columns (", warn, ") of type character are not present an equal number of times")
    }
  }
  
  # Identify bad columns
  if (is.null(clmns)) {
    clmns <- other_clmns
  }
  
  bad <- df_in %>%
    .check_clmns(clmns)
  
  if (length(bad) > 0) {
    bad <- str_c(bad, collapse = ", ")
    
    err_msg <- str_c("Groups in ", bad, " are not present an equal number of times")
    
    if (!warn) {
      stop(err_msg)
    }
    
    warning(err_msg)
  }
  
  df_in
}

#' Reduce bed names to the fields that identify the feature
#'
#' Names in the reference bed files are separated by ";" and the first three
#' fields identify the feature, e.g. <ss coords>;<gene coords>;<gene id|symbol>
#' for the splice site windows. The splice site beds add the intron motif,
#' repeated once for each intron that shares the splice site, so the full name
#' cannot be used for joining. Names with three or fewer fields are unchanged.
#'
#' @param x Character vector of bed names
#' @return x with any fields after the third removed
#' @export
win_name_key <- function(x) {

  # Window beds repeat each name once per window, so only run the regex on
  # unique names
  u <- unique(x)

  str_replace(u, "^(([^;]*;){2}[^;]*);.*$", "\\1")[match(x, u)]
}

#' Check that names in a bed file can be joined with a gene list
#'
#' Throws an error if a feature in the gene list is present in the bed file
#' based on coordinates (the first field of the name), but the names do not
#' match. This occurs when names are formatted differently in the gene list
#' and the bed file, which would cause the feature to be silently dropped by
#' the join. Features that are completely absent from the bed file are
#' allowed.
#'
#' @param df_in tibble containing bed file
#' @param genes Gene list to use for filtering bed file
#' @param join_by Column to use for joining with genes
#' @return df_in
#' @export
check_bed_names <- function(df_in, genes, join_by = "name") {

  if (length(join_by) != 1) return(invisible(df_in))

  # join_by can be named to join columns with different names
  x_clmn <- names(join_by)
  y_clmn <- unname(join_by)

  if (is.null(x_clmn) || x_clmn == "") x_clmn <- y_clmn

  x_nms <- unique(df_in[[x_clmn]])
  y_nms <- unique(genes[[y_clmn]])

  if (length(x_nms) == 0 || length(y_nms) == 0) return(invisible(df_in))

  if (!is.character(x_nms) || !is.character(y_nms)) return(invisible(df_in))

  missing <- y_nms[!y_nms %in% x_nms]

  if (length(missing) == length(y_nms)) {
    stop(
      "No names in the gene list match names in the bed file, ",
      "e.g. '", y_nms[1], "' and '", x_nms[1], "'."
    )
  }

  # Features missing from the bed file should not have coordinates that are
  # present in the bed file
  get_coords <- function(x) str_extract(x, "^[^;]*")

  bad <- missing[get_coords(missing) %in% get_coords(x_nms)]

  if (length(bad) > 0) {
    stop(
      length(bad), " features in the gene list have coordinates that are ",
      "present in the bed file, but the names do not match, ",
      "e.g. '", bad[1], "'."
    )
  }

  invisible(df_in)
}

#' Helper to load bed files
#'
#' @param path Path to bed file to load
#' @param col_names Column names to use for bed file
#' @param genes Gene list to use for filtering bed file
#' @param join_by Columns to use for joining with genes
#' @param ... Additional sample labels to add as new columns in the tibble
#' @return tibble
#' @export
load_bed <- function(path, col_names, genes = NULL, join_by = "name", ...) {

  res <- path %>%
    vroom(delim = "\t", col_names = col_names)

  # Only use the fields that identify the feature for the name
  if ("name" %in% colnames(res) && is.character(res$name)) {
    res <- res %>%
      mutate(name = win_name_key(name))
  }

  if (!is.null(genes) && !is.null(join_by)) {
    check_bed_names(res, genes, join_by)

    res <- res %>%
      semi_join(genes, by = join_by)
  }
  
  res <- res %>%
    mutate(...)
  
  res
}

#' Helper to load and merge bed files
#'
#' @param prfxs Vector containing file prefixes. The file prefixes should
#' also correspond to the sample directory. The combination of the file
#' prefixes and suffixes must produce a complete file name.
#' @param sfxs Named vector containing file suffixes. Names should correspond
#' to unique sample type, which will get added as a new column in the tibble.
#' The combination of the file prefixes and suffixes must produce a complete
#' file name.
#' @param paths Vector of directory paths where files can be found. If a single
#' path is provided, this will be used for all files.
#' @param group Group name for the file. Group name will get added as a new
#' column in the tibble.
#' @param genes Gene list to use for filtering bed file.
#' @param file_out Path to output file to save tibble.
#' @param overwrite Overwrite file_out if it exists.
#' @param col_names Column names to use for bed file.
#' @param expr_quartiles Should an additional column be added containing gene
#' expression quartiles.
#' @param ... Additional arguments to pass to merge_wins.
#' @return tibble
#' @export
load_merge_wins <- function(prfxs, sfxs, paths, group, genes = NULL, file_out = NULL,
                            overwrite = FALSE, col_names, expr_quartiles = TRUE, ...) {
  
  # Reduce names for saved files written before names were reduced by
  # load_bed()
  if (!is.null(file_out) && file.exists(file_out) && !overwrite) {
    res <- vroom(file_out)

    if ("name" %in% colnames(res) && is.character(res$name)) {
      res <- res %>%
        mutate(name = win_name_key(name))
    }

    return(res)
  }
  
  if (length(paths) != length(prfxs) && length(paths) != 1) {
    stop("paths must be either length 1 or the same length as prfxs")
  }
  
  if (length(paths) == 1) {
    paths <- rep(paths, length(prfxs))
  }
  
  paths <- set_names(paths, prfxs)
  
  paths <- crossing(
    group  = group,
    sample = prfxs,
    type   = names(sfxs)
  ) %>%
    mutate(
      path = str_c(sample, sfxs[type]),
      path = file.path(paths[sample], path)
    )
  
  # Load bed files
  wins <- paths %>%
    pmap_dfr(~ {
      args <- list(...)
      
      args$path %>%
        load_bed(
          col_names = col_names,
          genes     = genes
        ) %>%
        mutate(
          group  = args$group,
          sample = args$sample,
          type   = args$type,
          file   = basename(args$path)
        )
    })
  
  # Merge window bed files so all files include the same genes
  res <- wins %>%
    merge_wins(..., groups = c("sample", "group"))
  
  # Divide genes based on expression
  if (expr_quartiles) {
    qrts <- res %>%
      group_by(sample, group, name, type) %>%
      summarize(qrt = sum(counts), .groups = "drop") %>%
      group_by(group, name, type) %>%                     # Average for all samples
      summarize(qrt = mean(qrt), .groups = "drop") %>%
      group_by(type) %>%
      mutate(qrt = ntile(qrt, 4)) %>%
      ungroup()
    
    res <- res %>%
      left_join(qrts, by = c("group", "name", "type"))
  }
  
  # Check for NAs
  if (!all(complete.cases(res))) {
    stop("NAs present in merged data.frame.")
  }
  
  # Check for duplicate rows
  if (nrow(res) != nrow(distinct(res))) {
    stop("Duplicate rows present in merged data.frame.")
  }
  
  # Write data.frame
  if (!is.null(file_out)) {
    vroom_write(res, file_out, delim = "\t")
  }
  
  res
}

# Helper to load gene region bed files
load_region_beds <- function(sam, reg, genes = NULL, dat_dir = res_dir, prfx = "_",
                             col_names = c("chrom", "start", "end", "name", "score", "strand", "counts")) {
  
  create_path <- function(bed_dir, type, sfx) {
    here(dat_dir, sam, bed_dir, str_c(sam, type, reg, sfx))
  }
  
  files <- c(
    NET       = create_path("metaplot_beds", "_", "_S.bed.gz"),
    `p-reads` = create_path("pauses", str_c(pause_prfx, "pause_reads_"), ".bed.gz"),
    pauses    = create_path("pauses", str_c(pause_prfx, "pauses_"), ".bed.gz")
  )
  
  res <- files %>%
    imap_dfr(~ {
      df <- .x %>%
        vroom(delim = "\t", col_names = col_names) %>%
        mutate(
          sample = sam,
          region = reg,
          type   = .y
        )
      
      if (!is.null(genes)) {
        df <- df %>%
          semi_join(genes, by = "name")
      }
      
      df
    })
  
  res
}

#' Calculate mean signal
#'
#' @param df_in data.frame containing signal for each gene.
#' @param rel Calculate mean relative signal. This expresses the signal
#' relative to total signal in the gene (window signal / sum(total gene signal))
#' @param win_col Column containing window IDs.
#' @param flip_type Express signal as negative values for certain samples. This
#' should be a named vector indicating the value to look for when determining
#' which rows to multiply by -1. The vector name indicates the column.
calc_mean_signal <- function(df_in, rel = FALSE, win_col = "win_dist", flip_type = c("type" = "anti-sense"),
                             grps = c("sample", "group", "type")) {
  
  res <- df_in
  
  # Calculate relative signal
  if (rel) {
    rel_grps <- grps
    
    if (!is.null(flip_type)) {
      rel_grps <- grps[grps != names(flip_type)]
    }
    
    res <- res %>%
      group_by(!!!syms(rel_grps), name) %>%
      mutate(counts = counts / sum(counts)) %>%
      ungroup()
  }
  
  res <- res %>%
    group_by(!!!syms(c(grps, win_col))) %>%
    summarize(
      counts  = mean(counts),
      n       = n_distinct(name),
      n       = str_c("n = ", comma(n)),
      .groups = "drop"
    ) %>%
    mutate(counts = counts * 1000)
  
  # Flip negative strand values
  if (!is.null(flip_type)) {
    res <- res %>%
      mutate(counts = ifelse(!!sym(names(flip_type)) == unname(flip_type), counts * -1, counts))
  }
  
  res 
}

# Helper to create meta plots
create_meta <- function(df_in, x, y, color = NULL, alpha = NULL, plot_clrs = NULL, plot_alphs = c(0.5, 1), plot_lvls = NULL,
                        size = 1, h_line = 0, v_line = 0, vline_clr = "black", vline_type = 2, n_lab = NULL,
                        n_lab_pos = c(Inf, Inf), se_clmn = NULL, ...) {
  
  # Check data.frame for columns
  clmns <- c(x, y, color, alpha, n_lab, se_clmn)
  
  need <- clmns[!clmns %in% colnames(df_in)]
  
  if (length(need) > 0) {
    stop("Some columns are not present in the provided data.frame: ", str_c(need, collapse = ", "))
  }
  
  # Calculate standard error
  # By providing se_clmn, this allows a check on the expected number of values
  # used for the calculation
  # The number of values used to calculate SE should equal the number of unique
  # values in se_clmn
  res <- df_in
  
  if (!is.null(color)) {
    res <- res %>%
      mutate(!!sym(color) := fct_relevel(!!sym(color), unique(plot_lvls)))
  }
  
  if (!is.null(se_clmn)) {
    res <- res %>%
      group_by(!!!syms(c(x, color, alpha, n_lab)))
    
    res <- res %>%
      summarize(
        se_min    = min(!!sym(y)),
        se_max    = max(!!sym(y)),
        !!sym(y) := mean(!!sym(y)),
        .groups   = "drop"
      )
  }
  
  # Create base plot
  gg_args <- list(
    x = x,
    y = y
  )
  
  rib_args <- list(
    x    = x,
    ymin = "se_min",
    ymax = "se_max"
  )
  
  if (!is.null(color)) {
    gg_args$color <- color
    rib_args$fill <- color
  }
  
  if (!is.null(alpha)) {
    gg_args$alpha     <- alpha
    rib_args$linetype <- alpha
  }
  
  res <- res %>%
    ggplot(do.call(aes, syms(gg_args)))
  
  if (!is.null(se_clmn)) {
    res <- res +
      geom_ribbon(
        do.call(aes, syms(rib_args)),
        show.legend = FALSE,
        alpha       = 0.25,
        color       = NA
      )
  }
  
  res <- res +
    geom_vline(xintercept = v_line, color = vline_clr, linetype = vline_type) +
    geom_hline(yintercept = h_line, linewidth = 0.25) +
    geom_line(linewidth = size, key_glyph = draw_key_point, ...)
  
  # Add n labels
  # Check that there is only one n label present
  if (!is.null(n_lab)) {
    n_n_lab <- df_in %>%
      pull(n_lab) %>%
      n_distinct()
    
    if (n_n_lab > 1) {
      stop("There are multiple n labels present in ", n_lab)
    }
    
    res <- res +
      geom_text(
        mapping       = aes(x = n_lab_pos[1], y = n_lab_pos[2], label = !!sym(n_lab)),
        color         = "black",
        size          = txt_pt / .pt,
        alpha         = 1,
        check_overlap = TRUE,
        hjust         = 1.4,
        vjust         = 2
      )
  }
  
  # Adjust plot aesthetics
  res <- res +
    guides(
      color = guide_legend(override.aes = list(size = 3), ncol = 1),
      alpha = "none"
    ) +
    
    theme_info +
    theme(
      plot.title      = element_text(face = "plain"),
      legend.position = c(0.01, 0.9),
      legend.title    = element_blank(),
      legend.text     = element_text(size = ttl_pt),
      axis.title.x    = element_blank(),
    )
  
  if (!is.null(plot_clrs)) {
    res <- res +
      scale_color_manual(values = plot_clrs) +
      scale_fill_manual(values = plot_clrs)
  }
  
  if (!is.null(plot_alphs)) {
    res <- res +
      scale_alpha_manual(values = plot_alphs)
  }
  
  res
}

# Helper to add x-axis breaks
add_breaks <- function(breaks = seq(-10, 10), zero_lab = "0 kb") {
  x_fun <- function(x) {
    if_else(round(x, 10) == 0, zero_lab, str_c(x, " kb"))  # x-axis zero is actually stored as a really small number >0
  }
  
  scale_x_continuous(
    labels = x_fun,
    breaks = breaks,
  )
}

# Helper to create 5' and 3' meta plot panels
create_meta_fig <- function(df_5, df_3, color, ylim_3, sams = NULL, grp = NULL,
                            plot_clrs, se_clmn = NULL, file = NULL, dev = "png",
                            dims = c(10, 6), plot_ttl = "mean signal (RPKM)",
                            return_list = FALSE, ...) {
  
  # Filter samples
  if (!is.null(sams)) {
    df_5 <- df_5 %>%
      dplyr::filter(!!sym(color) %in% sams)
    
    df_3 <- df_3 %>%
      dplyr::filter(!!sym(color) %in% sams)
  }
  
  # 5' meta plots
  met_5 <- df_5 %>%
    create_meta(
      x         = "win_dist",
      y         = "counts",
      color     = color,
      alpha     = "type",
      plot_clrs = plot_clrs,
      plot_lvls = sams,
      se_clmn   = se_clmn,
      n_lab     = "n",
      ...
    ) +
    labs(y = plot_ttl) +
    add_breaks(seq(-10, 10), "TSS") +
    theme(
      legend.position    = "top",
      aspect.ratio       = 0.9,
      strip.text         = element_text(hjust = 0),
      panel.grid.major.x = element_line(linewidth = 0.5, color = "grey90")
    )
  
  # Remove legend if only one treatment
  if (n_distinct(df_5[[color]]) == 1) {
    met_5 <- met_5 +
      theme(legend.position = "none")
  }
  
  # 3' meta plots
  met_3 <- df_3 %>%
    create_meta(
      x         = "win_dist",
      y         = "counts",
      color     = "treat",
      alpha     = "type",
      plot_clrs = plot_clrs,
      plot_lvls = sams,
      se_clmn   = se_clmn,
      n_lab     = "n",
      ...
    ) +
    coord_cartesian(ylim = ylim_3) +
    add_breaks(seq(-3, 3, 1.5), "pAS") +
    theme(
      aspect.ratio       = 0.9,
      strip.text         = element_text(color = "white"),
      panel.grid.major.x = element_line(linewidth = 0.5, color = "grey90"),
      legend.position    = "none",
      axis.title.y       = element_blank()
    )
  
  # Facet wrap
  if (!is.null(grp)) {
    grp_f <- as.formula(str_c("~ ", grp))
    
    met_5 <- met_5 +
      facet_wrap(grp_f, ncol = 1)
    
    met_3 <- met_3 +
      facet_wrap(grp_f, ncol = 1)
  }
  
  # Return plot list
  if (return_list) {
    return(list(met_5, met_3))
  }
  
  # Create final figure
  res <- plot_grid(
    met_5, met_3,
    rel_widths = c(1, 1),
    nrow       = 1,
    align      = "vh",
    axis       = "trbl"
  )
  
  if (!is.null(file)) {
    ggsave(
      filename = basename(file),
      plot     = res,
      device   = dev,
      path     = dirname(file),
      width    = dims[1],
      height   = dims[2],
      units    = "in"
    )
  }
  
  res
}

#' Filter data.frame and check for correctly formatted windows
#'
#' @param df_in data.frame containing counts for each gene window. Must at
#' least contain columns for gene name ('name'), counts ('counts'), and window
#' ID (specified by win_col).
#' @param win_num Expected number of windows for each gene. Set to NULL if a
#' variable number of windows is expected for each gene.
#' @param win_min Remove windows with an ID less than win_min.
#' @param win_max Remove windows with an ID greater than win_max.
#' @param win_len Expected length of each window. Set to NULL if different
#' lengths are expected for each window.
#' @param win_col Column containing window IDs.
#' @param count_lim Filter for genes where the sum of counts for all windows is
#' greater than count_lim.
#' @param filter_win_num Remove genes if they do not have the correct number of
#' windows specified by win_num.
#' @return Filtered data.frame
#' @export
.check_windows <- function(df_in, win_num = NULL, win_min = -Inf, win_max = Inf, win_len = NULL,
                           win_col = "win_id", count_lim = 0, filter_win_num = TRUE) {
  
  req_cols <- c("name", "counts", win_col)
  
  if (!all(req_cols %in% colnames(df_in))) {
    stop(str_c("Columns ", str_c(req_cols, collapse = ", "), " must be present in df_in."))
  }
  
  win_col <- sym(win_col)
  
  res <- df_in %>%
    group_by(name) %>%
    mutate(
      .nonsequential_wins = !all(min(!!win_col):max(!!win_col) %in% !!win_col),
      .incorrect_num_wins = FALSE,
      .incorrect_len_wins = FALSE
    )
  
  # Check genes for correct number of windows
  if (!is.null(win_num)) {
    res <- res %>%
      mutate(.incorrect_num_wins = n() != win_num)
  }
  
  if (filter_win_num && any(res$.incorrect_num_wins)) {
    n_removed <- res %>%
      dplyr::filter(.incorrect_num_wins) %>%
      pull(name) %>%
      n_distinct()
    
    warning(n_removed, " genes had the incorrect number of windows and were removed.")
    
    res <- res %>%
      dplyr::filter(!.incorrect_num_wins)
  }
  
  # Check genes for correct sized windows
  if (!is.null(win_len)) {
    if (!all(c("start", "end") %in% colnames(res))) {
      stop("data.frame must include 'start' and 'end' columns when win_len argument is provided.")
    }
    
    res <- res %>%
      mutate(.incorrect_len_wins = !all(end - start == win_len))
  }
  
  # Check for expected window format
  res %>%
    ungroup() %>%
    dplyr::select(starts_with(".")) %>%
    as.list() %>%
    iwalk(~ {
      if (any(.x)) {
        stop(str_c("Windows not formatted as expected: ", .y))
      }
    })
  
  # Filter windows
  res <- res %>%
    dplyr::filter(
      !!win_col >= win_min,
      !!win_col <= win_max
    ) %>%
    dplyr::filter(sum(counts) > count_lim) %>%
    ungroup() %>%
    dplyr::select(!starts_with("."))
  
  res
}

#' Calculate window distances
#'
#' @param df_in data.frame containing gene windows. Must contain columns for
#' gene name ('name') and window ID (specified by win_col).
#' @param win_len Length of windows. If NULL, df_in must include start and end
#' coordinates for each window.
#' @param ref_win ID for reference window. Distance values are calculated
#' relative to the ref_win. Upstream windows are reported as negative values.
#' @param win_col Column containing window IDs.
#' @param scale_dist Value to use for scaling distances. Set to 1000 to express
#' distances as kilobases.
#' @return data.frame with distances calculated for each gene window
#' @export
.calc_win_dist <- function(df_in, win_len = NULL, ref_win = 1, win_col = "win_id", scale_dist = 1000) {
  
  # Check data.frame columns
  req_cols <- c("name", win_col)
  
  coord_cols <- c("start", "end")
  
  if (is.null(win_len)) {
    req_cols <- c(coord_cols, req_cols)
  }
  
  if (!all(req_cols %in% colnames(df_in))) {
    stop(str_c("Columns ", str_c(req_cols, collapse = ", "), " must be present in df_in."))
  }
  
  # Check for window coordinates
  win_col <- sym(win_col)
  
  lens <- NULL
  
  coords_included <- all(coord_cols %in% colnames(df_in))
  
  if (coords_included) {
    lens <- unique(df_in$end - df_in$start)
  }
  
  # If win_len is provided
  # If window coordinates are also provided, check lengths
  if (!is.null(win_len) || length(lens) == 1) {
    if (!is.null(win_len) && coords_included) {
      stopifnot(
        length(lens) == 1,
        win_len == lens
      )
    }
    
    if (coords_included) {
      win_len <- lens
    }
    
    res <- df_in %>%
      mutate(
        win_dist = ((!!win_col - ref_win) * win_len) / scale_dist,
        win_len  = win_len / scale_dist
      ) %>%
      arrange(name, win_dist)
    
    return(res)
  }
  
  # If windows are different lengths calculate distance using cumsum
  res <- df_in %>%
    mutate(win_len = (end - start) / scale_dist) %>%
    arrange(name, !!win_col) %>%
    group_by(name) %>%
    mutate(
      id       = !!win_col,
      win_dist = cumsum(win_len),
      win_dist = lag(win_dist, 1, default = 0),
      ref_dist = ifelse(id == ref_win, win_dist, 0),
      ref_dist = max(ref_dist),
      win_dist = win_dist - ref_dist
    ) %>%
    ungroup() %>%
    dplyr::select(-ref_dist, -id)
  
  res
}

#' Merge bed files containing region windows so all files include the same genes
#' 
#' @param input_df data.frame or list of data.frames containing counts for each
#' gene window
#' @param groups If a data.frame is provided, columns to use for splitting
#' data.frame with dplyr::group_split().
#' @param win_num Expected number of windows for each gene. Set to NULL if a
#' variable number of windows is expected for each gene.
#' @param ref_win ID for reference window. Distance values are calculated
#' relative to the ref_win. Upstream windows are reported as negative values.
#' Set to NULL to skip this step.
#' @param win_min Remove windows with an ID less than win_min.
#' @param win_max Remove windows with an ID greater than win_max.
#' @param win_len Expected length of each window. Set to NULL if different
#' lengths are expected for each window.
#' @param win_col Column containing window IDs.
#' @param count_lim Filter for genes where the sum of counts for all windows is
#' greater than count_lim.
#' @param filter_win_num Remove genes if they do not have the correct number of
#' windows specified by win_num.
#' @param filter_unique Remove genes that are not shared between all samples.
#' @return Merged and filtered data.frame
#' @export
merge_wins <- function(input_df, groups = NULL, win_num = NULL, ref_win = 1, win_min = -Inf,
                       win_max = Inf, win_len = NULL, win_col = "win_id", count_lim = 0, 
                       filter_win_num = TRUE, filter_unique = TRUE, ...) {
  
  # Split data.frame into list based on groups
  if (is.data.frame(input_df)) {
    if (is.null(groups)) {
      stop("If data.frame is provided, must include groups for merging.")
    }
    
    input_df <- input_df %>%
      group_by(!!!syms(groups)) %>%
      group_split()
  }
  
  req_cols <- c("name", "counts", win_col)
  
  input_df %>%
    walk(~ {
      if (!all(req_cols %in% colnames(.x))) {
        req_cols <- str_c(req_cols, collapse = ", ")
        
        stop("Columns ", str_c(req_cols, collapse = ", "), " must be present in df_in.")
      }
    })
  
  # Filter and check windows
  res <- input_df %>%
    map(~ {
      .check_windows(
        df_in          = .x,
        win_num        = win_num,
        win_min        = win_min,
        win_max        = win_max,
        win_len        = win_len,
        win_col        = win_col,
        count_lim      = count_lim,
        filter_win_num = filter_win_num
      )
    })
  
  # Filter to only include genes present in all datasets
  if (filter_unique) {
    res <- res %>%
      merge_beds(...)
  }
  
  # Express window ID as distance based on a reference window
  if (!is.null(ref_win)) {
    res <- res %>%
      map(
        .calc_win_dist,
        ref_win    = ref_win,
        win_len    = win_len,
        win_col    = win_col,
        scale_dist = 1000
      )
  }
  
  res <- res %>%
    bind_rows() %>%
    dplyr::select(-any_of(c("chrom", "start", "end", "strand")))
  
  res
}

#' Merge bed files so all files include the same genes
#'
#' @param dfs List of data.frames to merge.
#' @param by Column containing containing gene names to use for merging.
#' @param bind Should data.frames be combined using bind_rows()? If set to
#' FALSE a list of data.frames will be returned.
#' @return List of data.frames only containing overlapping genes
#' @export
merge_beds <- function(dfs, by = "name", bind = FALSE) {
  
  # Create list of overlapping genes
  shared_genes <- dfs %>%
    map(distinct, !!sym(by)) %>%
    purrr::reduce(semi_join, by = by)
  
  if (length(shared_genes) == 0) {
    stop("There are no genes shared between the datasets.")
  }
  
  # Merge data.frames
  res <- dfs %>%
    map(semi_join, shared_genes, by = by)
  
  if (bind) {
    res <- res %>%
      bind_rows()
  }
  
  res
}

#' Create GO plot
#' 
#' @param GO_df data.frame of GO results.
#' @param plot_colors Plot colors.
#' @param n_terms Number of terms to label.
#' @return ggplot object
#' @export
create_bubbles <- function(go_df, plot_colors = NULL, n_terms = 15, txt_size = 6 / .pt, ...) {
  
  # Check for empty inputs
  if (is_empty(go_df) || nrow(go_df) == 0) {
    res <- ggplot() +
      geom_blank()
    
    return(res)
  }
  
  # Shorten GO terms and database names
  go_nms <- c(
    "GO:BP" = "Biological\nProcess",
    "GO:CC" = "Cellular\nComponent",
    "GO:MF" = "Molecular\nFunction",
    "KEGG"  = "KEGG"
  )
  
  go_dat <- go_df %>%
    mutate(
      term_id = str_remove(term_id, "(GO|KEGG):"),
      term_id = str_c(term_id, " ", term_name),
      term_id = str_to_lower(term_id),
      term_id = str_trunc(term_id, 30, "right"),
      source  = go_nms[source]
    )
  
  # Reorder database names
  plot_lvls <- unname(go_nms)
  plot_lvls <- plot_lvls[plot_lvls %in% go_dat$source]
  plot_lvls <- unique(c(plot_lvls, go_dat$source))
  
  go_dat <- go_dat %>%
    mutate(source = fct_relevel(source, plot_lvls))
  
  # Extract top terms for each database
  top_go <- go_dat %>%
    group_by(source) %>%
    arrange(p_value) %>%
    dplyr::slice(1:n_terms) %>%
    ungroup()
  
  # Create bubble plots
  go_cols <- c("#D55E00", "#0072B2", "#009E73", "#6A51A3")
  
  if (!is.null(plot_colors)) {
    go_cols <- plot_colors
  }
  
  res <- go_dat %>%
    ggplot(aes(1.25, -log10(p_value), size = intersection_size)) +
    geom_point(aes(color = source), alpha = 0.5, show.legend = TRUE, ...) +
    
    geom_text_repel(
      aes(2, -log10(p_value), label = term_id),
      data         = top_go,
      size         = txt_size,
      direction    = "y",
      hjust        = 0,
      segment.size = NA
    ) +
    
    guides(color = "none") +
    xlim(1, 8) +
    labs(y = "-log10(p-value)") +
    
    scale_color_manual(values = go_cols) +
    theme_info +
    theme(
      legend.position = "bottom",
      axis.title.x    = element_blank(),
      axis.text.x     = element_blank(),
      axis.ticks.x    = element_blank(),
      axis.line.x     = element_blank()
    ) +
    facet_wrap(~ source, scales = "free", nrow = 1)
  
  res
}

# Function to create sequence logos
create_logo <- function(input_freq, plot_colors, x_lim = NULL, y_lim = NULL,
                        x_breaks = NULL, x_labs = NULL, v_line = NULL) {
  
  # Set color scheme
  plot_cols <- make_col_scheme(
    chars = c("A", "T", "G", "C"), 
    cols  = plot_colors
  )
  
  # Simplify table 
  freq_df <- input_freq %>% 
    mutate(
      A    = round(A, 3), 
      `T`  = round(`T`, 3), 
      G    = round(G, 3), 
      C    = round(C, 3),
      tot  = (A + `T` + G + C),
      diff = 1 - tot,
      C    = ifelse(tot != 1, C + diff, C)
    ) %>%
    dplyr::select(-tot, -diff) %>%
    gather(nuc, value, -position)
  
  # Set x-limits 
  if (!is.null(x_lim)) {
    x_min <- x_lim[1]
    x_max <- x_lim[2]
    
    freq_df <- freq_df %>% 
      dplyr::filter(position >= x_min & position <= x_max)
  }
  
  freq_df <- freq_df %>% 
    spread(position, value) 
  
  # Add rownames
  rownames(freq_df) <- freq_df$nuc
  
  freq_df <- freq_df %>% 
    dplyr::select(-nuc)
  
  # Create sequence logo
  res <- ggseqlogo(as.matrix(freq_df), col_scheme = plot_cols) +
    scale_y_continuous(breaks = seq(0, 2, 0.5))
  
  # Change x-axis labels
  if (!is.null(x_breaks)) {
    x_breaks <- seq(1 : (x_lim[2] - x_lim[1] + 1))
    
    res <- res +
      scale_x_continuous(
        breaks = x_breaks, 
        labels = x_labs
      )
  }
  
  # Add vertical dotted line
  if (!is.null(v_line)) {
    res <- res + 
      geom_vline(
        xintercept = v_line, 
        linetype   = 2
      )
  }
  
  # Set y-limits
  if (!is.null(y_lim)) {
    res <- res + 
      coord_cartesian(ylim = y_lim)
  }
  
  res
}

# Calculate pause stats
calc_pause_stats <- function(df_in, n_col = "NET", r_col = "p-reads", p_col = "pauses",
                             len_col = "len", repl_na = NULL, log_trans = NULL, len_div = 1000) {
  
  stat_cols  <- c(n_col, r_col, p_col)
  other_cols <- colnames(df_in)
  other_cols <- other_cols[!other_cols %in% stat_cols]
  
  # Add pausing stats
  # NAs will be generated for regions with no NET-seq reads
  res <- df_in %>%
    mutate(
      across(
        all_of(c(n_col, r_col, p_col)),     # normalized by length
        ~ .x / (!!sym(len_col) / len_div),
        .names = "{.col}_kb"
      ),
      across(
        all_of(c(p_col, r_col)),            # normalized by NET reads
        ~ .x / !!sym(n_col),
        .names = "{.col}_{n_col}"
      ),
      across(
        all_of(r_col),                      # normalized by pauses
        ~ .x / !!sym(p_col),
        .names = "{.col}_{p_col}"
      )
    )
  
  # Replace NAs
  # could observe NAs in pauses_NET and p-reads_NET if 0 NET-seq reads
  # could observe NAs in p-reads_pauses if 0 pauses
  if (!is.null(repl_na)) {
    res <- res %>%
      mutate(across(
        all_of(repl_na),
        replace_na,
        0
      ))
  }
  
  # Log transform values
  if (!is.null(log_trans)) {
    res <- res %>%
      mutate(across(
        all_of(log_trans),
        log10,
        .names = "log10_{.col}"
      ))
  }
  
  # Format output data.frame
  res <- res %>%
    pivot_longer(
      cols      = -all_of(other_cols),
      names_to  = "type",
      values_to = "counts"
    )
  
  res
}

# Function to add subscripts to plot labels
add_subscript <- function(input_str, pattern = "DN|WT", bold = T) {
  
  # Extract characters and position of pattern
  pos     <- str_locate(input_str, pattern)
  str_len <- str_length(input_str)
  chars   <- str_split(input_str, "") %>% 
    unlist()
  
  # Convert pattern to subscript
  if (str_detect(input_str, pattern)) {
    start_chars <- ""
    pattern     <- chars[pos[1] : pos[2]] %>% 
      str_c(collapse = "")
    
    if (pos[1] > 1) {
      start_chars <- chars[1 : (pos[1] - 1)] %>%
        str_c(collapse = "")
    }
    
    end_chars <- ""
    
    if (pos[2] < str_len) {
      end_chars <- chars[(pos[2] + 1) : str_len] %>%
        str_c(collapse = "")
    }
    
    res <- bquote(.(start_chars) * ""[.(pattern)] * .(end_chars))
    
    if (bold) {
      res <- bquote(bold(.(start_chars) * ""[.(pattern)] * .(end_chars)))
    }
    
  } else {
    start_chars <- chars[1 : str_len] %>%  # This was only way to get facet_wrap labeller working
      str_c(collapse = "")
    
    res <- start_chars
    
    if (bold) {
      res <- bquote(bold(.(start_chars)))
    }
  }
  
  res
}

# Set y-axis scales so signal ratio for strands is equal for metaplots
set_strand_ratio <- function(df_in, df_ref, mtplyr = 3, count_col = "counts") {
  
  # Calculate sense/anti-sense ratio
  df_ref <- df_ref %>%
    mutate(strand = if_else(!!sym(count_col) >= 0, "pos", "neg"))
  
  st_max <- df_ref %>%
    group_by(strand) %>%
    summarize(max = max(abs(!!sym(count_col))), .groups = "drop")
  
  st_max <- set_names(st_max$max, st_max$strand)
  st_rat <- max(st_max) / min(st_max)
  
  # Determine scale range
  sig_rng <- max(pull(df_in, count_col)) * mtplyr
  sig_rng <- c(sig_rng / -st_rat, sig_rng)
  
  # Determine which strand has higher signal
  st_top <- st_max[st_max == max(st_max)] %>%
    names()
  
  if (st_top == "neg") {
    sig_rng <- rev(sig_rng * -1)
  }
  
  sig_rng
}
