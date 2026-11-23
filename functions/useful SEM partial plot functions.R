## ============================================================
## Calculate partial residuals from lavaan SEM
## ============================================================
overlay_sem_lines <- function(residual_list,           # e.g. pr_indirect_SEPS (same structure as plot.res.sem3 expects)
                              Bio_list_unscaled,      # list of unscaled data.frames (names match groups)
                              sem_model,              # lavaan fit object, e.g. fc1_sown_N_indirect_14.0
                              response = "SEPS",
                              predictor = "sta.differential",
                              group_combinations = NULL, # same list of combos used in plot.res.sem3 (or NULL)
                              group_names = NULL,     # optional; default = names(Bio_list_unscaled) or combined names
                              line_col = "red",
                              lwd = 2) {
  
  # Load lavaan if needed
  if (!requireNamespace("lavaan", quietly = TRUE)) stop("lavaan required")
  pe <- lavaan::parameterEstimates(sem_model)
  
  # Prepare groups / combined groups exactly like plot.res.sem3 does
  if (is.null(group_names)) group_names <- names(Bio_list_unscaled)
  
  if (!is.null(group_combinations)) {
    combined_fit_data <- list()
    combined_residuals <- list()
    combined_labels <- c()
    for (comb_idx in seq_along(group_combinations)) {
      groups_to_combine <- group_combinations[[comb_idx]]
      # pooled x (unscaled) for combined group:
      pooled_x <- unlist(lapply(groups_to_combine, function(i) Bio_list_unscaled[[i]][[predictor]]))
      # pooled y (raw response, unscaled)
      pooled_y_raw <- unlist(lapply(groups_to_combine, function(i) Bio_list_unscaled[[i]][[response]]))
      combined_fit_data[[comb_idx]] <- data.frame(x = pooled_x, y_raw = pooled_y_raw)
      combined_residuals[[comb_idx]] <- unlist(lapply(groups_to_combine, function(i) residual_list[[1]][[i]]))
      combined_labels[comb_idx] <- paste(group_names[groups_to_combine], collapse = " + ")
    }
    # Replace with combined
    Bio_comb <- combined_fit_data
    res_comb <- combined_residuals
    groups_to_process <- seq_along(Bio_comb)
    final_group_names <- combined_labels
  } else {
    # no combination: one panel per list element
    Bio_comb <- lapply(seq_along(Bio_list_unscaled), function(i) {
      data.frame(x = Bio_list_unscaled[[i]][[predictor]],
                 y_raw = Bio_list_unscaled[[i]][[response]])
    })
    res_comb <- lapply(seq_along(Bio_list_unscaled), function(i) residual_list[[1]][[i]])
    groups_to_process <- seq_along(Bio_comb)
    final_group_names <- if (!is.null(group_names)) group_names else names(Bio_list_unscaled)
  }
  
  # For each displayed group, compute SEM raw slope and overlay line
  for (i in groups_to_process) {
    # Determine which lavaan group index to read coefficient from.
    # If group_combinations used we pick the first group's index inside that combination,
    # which matches plot.res.sem3 behavior (it used first group's color).
    if (!is.null(group_combinations)) {
      source_groups <- group_combinations[[i]]
      lavaan_group_index <- source_groups[1]
    } else {
      lavaan_group_index <- i
    }
    
    # Extract standardized slope from lavaan (op == "~")
    beta_std_idx <- which(pe$lhs == response & pe$rhs == predictor & pe$op == "~" & pe$group == lavaan_group_index)
    if (length(beta_std_idx) == 0) {
      warning(sprintf("No SEM coefficient found for group %s (group index %s). Skipping line.", 
                      final_group_names[i], lavaan_group_index))
      next
    }
    beta_std <- pe$est[beta_std_idx]
    
    # Raw x and raw response (unscaled) for this displayed group
    df_pair <- Bio_comb[[i]]
    x_un <- df_pair$x
    y_raw <- df_pair$y_raw
    
    # Partial residuals for this displayed group
    y_res <- res_comb[[i]]
    # Safety: ensure lengths align - if not, try to match by length or warn
    if (length(y_res) != length(x_un)) {
      # If lengths differ, we still compute sd on pooled raw data for converting slope,
      # but intercept calculation is computed from y_res mean and x_un mean (works if order differs).
      warning(sprintf("Length mismatch for group '%s': length(x)=%d, length(residuals)=%d. Continuing but check ordering.",
                      final_group_names[i], length(x_un), length(y_res)))
    }
    
    # Compute sd_x and sd_y (use raw/unscaled y from Bio_list_unscaled)
    sd_x <- stats::sd(x_un, na.rm = TRUE)
    sd_y <- stats::sd(y_raw, na.rm = TRUE)
    if (is.na(sd_x) || sd_x == 0) {
      warning(sprintf("sd(x) is NA or 0 for group %s; cannot compute raw slope. Skipping.", final_group_names[i]))
      next
    }
    beta_raw <- beta_std * (sd_y / sd_x)
    
    # Compute intercept so line goes through mean of partial residuals
    intercept <- mean(y_res, na.rm = TRUE) - beta_raw * mean(x_un, na.rm = TRUE)
    
    # Build x range and add line to current plot
    xseq <- seq(min(x_un, na.rm = TRUE), max(x_un, na.rm = TRUE), length.out = 200)
    yline <- intercept + beta_raw * xseq
    
    # Draw the line on CURRENT device / plot
    lines(xseq, yline, col = line_col, lwd = lwd)
    
    # Optionally add text annotation of slope in the top-right corner of the group's plotting area
    # compute reasonable coords:
    x_pos <- median(xseq, na.rm = TRUE)
    y_pos <- median(yline, na.rm = TRUE)
    label <- sprintf("β_std=%.3f\nβ_raw=%.3f", beta_std, beta_raw)
    text(x = x_pos, y = y_pos, labels = label, adj = c(1.1, -0.2), cex = 0.7, col = line_col)
  }
  
  invisible(TRUE)
}

##updated on 06/02/2026
plot.res.sem3_auto1 <- function(fit_data, pred_term, residual_list, cols,
                               alpha = 0.1, xlab = "", ylab = "",
                               xlim = NULL, ylim = NULL,
                               group_labels = NULL,
                               group_combinations = NULL,
                               show_regression = NULL,
                               pch = 21,            ## CHANGED: new arg
                               cex = 1.2,           ## CHANGED: new arg
                               lwd = 0.6) {         ## CHANGED: new arg
  library(scales) # for alpha()
  
  ngrp <- length(fit_data)
  
  if (is.null(group_labels)) {
    group_labels <- names(fit_data)
    if (is.null(group_labels)) {
      group_labels <- paste0("Group", seq_len(ngrp))
    }
  }
  
  # --- Detect if group_combinations means "all groups together" ---
  combine_all <- !is.null(group_combinations) &&
    length(group_combinations) == 1 &&
    length(group_combinations[[1]]) == ngrp
  
  if (combine_all) {
    message("Detected 'combine all groups' mode: fitting one regression across all points.")
    
    # Combine all data
    all_x <- unlist(lapply(seq_len(ngrp), function(i) fit_data[[i]][, pred_term]))
    all_y <- unlist(lapply(seq_len(ngrp), function(i) residual_list[[1]][[i]]))
    
    # Fit one regression across all
    lm_fit <- lm(all_y ~ all_x)
    r2 <- summary(lm_fit)$r.squared
    slope <- coef(lm_fit)[2]
    intercept <- coef(lm_fit)[1]
    
    # Define xlim and ylim
    if (is.null(xlim)) xlim <- range(all_x, na.rm = TRUE)
    if (is.null(ylim)) ylim <- range(all_y, na.rm = TRUE)
    
    # Plot base
    plot(1, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, col = "white", las = 1)
    
    ## CHANGED: remove cols2 <- alpha(cols, alpha=alpha)
    ## We now use bg=alpha(color, alpha) and col=color for ggplot-like points
    
    # Plot points (ggplot-like)
    for (i in seq_len(ngrp)) {
      x <- fit_data[[i]][, pred_term]
      y_res <- residual_list[[1]][[i]]
      points(x, y_res,
             pch = pch, cex = cex, lwd = lwd,                 ## CHANGED
             bg  = scales::alpha(cols[i], alpha),             ## CHANGED
             col = cols[i])                                   ## CHANGED
    }
    
    # Plot one regression line
    x_seq <- seq(min(all_x, na.rm = TRUE), max(all_x, na.rm = TRUE), length.out = 100)
    y_pred <- intercept + slope * x_seq
    lines(x_seq, y_pred, col = "black", lwd = 2)
    
    return(invisible(list(
      slope = slope,
      intercept = intercept,
      R2 = r2
    )))
  }
  
  # Otherwise, default to your original behavior
  message("Using standard plot.res.sem3() behavior.")
  plot.res.sem3_1(
    fit_data, pred_term, residual_list, cols,
    alpha = alpha, xlab = xlab, ylab = ylab,
    xlim = xlim, ylim = ylim,
    group_labels = group_labels,
    group_combinations = group_combinations,
    show_regression = show_regression,
    pch = pch, cex = cex, lwd = lwd      ## CHANGED: pass through
  )
}

plot.res.sem3_1 <- function(fit_data, pred_term, residual_list, cols,
                            alpha = 0.1, xlab = "", ylab = "",
                            xlim = NULL, ylim = NULL,
                            group_labels = NULL,
                            group_combinations = NULL,
                            show_regression = NULL,
                            show_group_labels = TRUE,
                            pch = 21,
                            cex = 1.2,
                            lwd = 0.6,
                            lty = 1,  
                            combined_line_col = "black",
                            min_r2 = 0) {
  
  library(scales)
  
  ngrp <- length(fit_data)
  
  # labels for original groups (points)
  if (is.null(group_labels)) {
    group_labels <- names(fit_data)
    if (is.null(group_labels)) group_labels <- paste0("Group", seq_len(ngrp))
  }
  
  # make sure point colors match group_labels
  cols_pts <- cols
  if (!is.null(names(cols_pts)) && all(group_labels %in% names(cols_pts))) {
    cols_pts <- cols_pts[group_labels]
  } else {
    cols_pts <- as.vector(cols_pts)
  }
  
  # xlim based on all points
  if (is.null(xlim)) {
    xs_all <- unlist(lapply(seq_len(ngrp), function(i) fit_data[[i]][, pred_term]))
    xlim <- range(xs_all, na.rm = TRUE)
  }
  
  # define regression groups
  reg_groups <- if (is.null(group_combinations)) {
    lapply(seq_len(ngrp), function(i) i)
  } else {
    group_combinations
  }
  
  nreg <- length(reg_groups)
  if (length(lty) == 1) {
    lty <- rep(lty, nreg)
  } else if (length(lty) != nreg) {
    stop("lty must have length 1 or match the number of regression groups")
  }
  
  if (is.null(show_regression)) {
    show_regression <- rep(TRUE, nreg)
  } else if (length(show_regression) != nreg) {
    stop("show_regression must match number of regression groups")
  }
  
  # regression line colours
  if (length(combined_line_col) == 1) {
    combined_line_col <- rep(combined_line_col, nreg)
  } else if (length(combined_line_col) != nreg) {
    stop("combined_line_col must have length 1 or nreg")
  }
  
  # regression helper
  get_reg <- function(gidx) {
    
    x <- unlist(lapply(gidx, function(i) fit_data[[i]][, pred_term]))
    y <- unlist(lapply(gidx, function(i) residual_list[[1]][[i]]))
    
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    
    out <- list(x = x, y = y, lm_fit = NULL, r2 = NA, valid = FALSE)
    
    if (length(x) >= 2 && length(unique(x)) >= 2) {
      lm_fit <- lm(y ~ x)
      r2 <- summary(lm_fit)$r.squared
      
      out$lm_fit <- lm_fit
      out$r2 <- r2
      out$valid <- !is.na(r2) && (r2 >= min_r2)
    }
    
    out
  }
  
  reg_results <- lapply(reg_groups, get_reg)
  
  # ylim calculation
  if (is.null(ylim)) {
    
    ys_res_all <- unlist(lapply(seq_len(ngrp),
                                function(i) residual_list[[1]][[i]]))
    
    ys_pred <- c()
    
    for (k in seq_len(nreg)) {
      if (show_regression[k] && reg_results[[k]]$valid) {
        
        xk <- reg_results[[k]]$x
        lm_fit <- reg_results[[k]]$lm_fit
        
        ys_pred <- c(ys_pred,
                     predict(lm_fit, newdata = data.frame(x = xk)))
      }
    }
    
    ylim <- range(c(ys_res_all, ys_pred), na.rm = TRUE)
  }
  
  plot(1,
       xlim = xlim,
       ylim = ylim,
       xlab = xlab,
       ylab = ylab,
       col = "white",
       las = 1)
  
  # ---- points ----
  for (i in seq_len(ngrp)) {
    
    x <- fit_data[[i]][, pred_term]
    y_res <- residual_list[[1]][[i]]
    
    points(x, y_res,
           pch = pch,
           cex = cex,
           lwd = lwd,
           bg  = scales::alpha(cols_pts[i], alpha),
           col = cols_pts[i])
  }
  
  regression_coefs <- vector("list", nreg)
  
  for (k in seq_len(nreg)) {
    
    gidx <- reg_groups[[k]]
    res <- reg_results[[k]]
    
    reg_label <- paste(group_labels[gidx], collapse = " + ")
    
    line_col <- if (length(gidx) == 1) cols_pts[gidx]
    else combined_line_col[k]
    
    regression_coefs[[k]] <- list(
      groups = gidx,
      label = reg_label,
      intercept = if (!is.null(res$lm_fit)) coef(res$lm_fit)[1] else NA,
      slope     = if (!is.null(res$lm_fit)) coef(res$lm_fit)[2] else NA,
      r_squared = res$r2,
      valid     = res$valid,
      show_line = show_regression[k],
      col       = line_col
    )
    
    if (show_regression[k] && res$valid) {
      
      xk <- res$x
      ord <- order(xk)
      
      xf <- xk[ord]
      yf <- predict(res$lm_fit, newdata = data.frame(x = xf))
      
      lines(xf, yf, lwd = 2, col = line_col, lty = lty[k])
      
      if (show_group_labels && nzchar(reg_label)) {
        text(max(xlim),
             tail(yf,1),
             reg_label,
             col = line_col,
             pos = 4,
             cex = 0.8)
      }
    }
  }
  
  names(regression_coefs) <- vapply(regression_coefs, `[[`, "", "label")
  
  invisible(regression_coefs)
}
