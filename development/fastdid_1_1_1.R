#2026-12-17
message('loading fastdid source ver. ver: 1.1.1 date: 2026-12-17')
require(data.table);
 require(stringr);
 require(BMisc);
 require(collapse);
 require(dreamerr);
# high level -------------------------------------------------------------------

#' The second stage and the aggregation of every outcome, one first stage each.
#' @noRd
aggregate_gt <- function(fs_list, p) {
  results <- lapply(fs_list, run_double_did, p)
  return(list(
    est = rbindlist(lapply(results, function(x) {
      x$result
    })),
    inf_func = lapply(results, function(x) {
      x$inf_func
    }),
    agg_weight_matrix = lapply(results, function(x) {
      x$weight_matrix
    }),
    es_weight_matrix = lapply(results, function(x) {
      x$es_weight
    }),
    effect_diag = lapply(results, function(x) {
      x$effect_diag
    })
  ))
}

# scheme ------------------------------------------------------------------------

#' The targets, the weights of the cells (`agg_weights`), and of the missing cells.
#' @noRd
get_agg_sch <- function(group_time, p, missing = NULL) {
  # a share over the estimable cells only would let the cohorts of a target depend on the data,
  # with no error: so the shares are normalized over every cell, the missing ones too
  n_cell <- nrow(group_time)
  if (!is.null(missing) && nrow(missing) > 0) {
    group_time <- rbind(group_time, missing[, names(group_time), with = FALSE])
  }
  # choose the target based on aggregation type
  tg <- get_agg_targets(group_time, p)
  group_time <- tg$group_time
  targets <- tg$targets

  # get aggregation weights, one row per target in the order of the targets
  agg_weights <- matrix(0, length(targets), nrow(group_time))
  for (i in seq_along(targets)) {
    sel <- group_time[, which(target == targets[i] & used)]
    agg_weights[i, sel] <- group_time[sel, pg / sum(pg)]
  }
  group_time[, pg := NULL]
  in_cell <- seq_len(nrow(group_time)) <= n_cell
  return(list(
    agg_weights = agg_weights[, in_cell, drop = FALSE], # the weight of each gt in each target
    miss_weights = agg_weights[, !in_cell, drop = FALSE],
    targets = targets,
    group_time = group_time[in_cell]
  ))
}

#' Get the target parameters.
#' @noRd
get_agg_targets <- function(group_time, p) {
  group_time[, post := as.numeric(ifelse(time >= g1(G), 1, -1))]
  switch(p$result_type,
    dynamic = group_time[, target := time - g1(G)],
    group = group_time[, target := g1(G) * post], # group * treated
    time = group_time[, target := time * post],
    simple = group_time[, target := post],
    group_time = group_time[, target := paste0(g1(G), ".", time)],
    group_group_time = group_time[, target := paste0(G, ".", time)],
    dynamic_stagger = group_time[, target := paste0(time - g1(G), ".", g1(G) - gprime(G))],
    dynamic_event = group_time[, target := e] # the event time of the modeled event
  )

  # allow custom aggregation scheme, this overides other stuff
  if (!is.na(p$exper$aggregate_scheme)) {
    group_time[, target := eval(str2lang(p$exper$aggregate_scheme))]
  }

  targets <- group_time[, unique(target)]

  # for balanced cohort composition in dynamic setting
  # a cohort us only used if it is seen for all dynamic time
  if (p$result_type == "dynamic" && !is.na(p$balanced_event_time)) {
    cohorts <- group_time[, .(
      max_et = max(target), # event time is target if in dynamic
      min_et = min(target)
    ), by = "G"]
    cohorts[, used := max_et >= p$balanced_event_time] # the max
    if (!cohorts[, any(used)]) {
      stop("balanced_comp_range outside available range")
    }
    group_time[, used := G %in% cohorts[used == TRUE, G]]

    min_event_time <- cohorts[used == TRUE, min(min_et)]
    max_event_time <- p$balanced_event_time
    
    if (min_event_time > max_event_time) {
      stop("Invalid balanced_event_time: The minimum available event time (", min_event_time, 
           ") is greater than balanced_event_time (", max_event_time, "). ",
           "Please specify a balanced_event_time >= ", min_event_time, 
           " or use a smaller value that matches your data structure.")
    }
    
    targets <- targets[targets <= p$balanced_event_time & targets >= min_event_time]
  } else {
    group_time[, used := TRUE]
  }

  return(list(group_time = group_time, targets = targets))
}

# influence function ------------------------------------------------------------

#' The influence of the estimated cohort shares in the weights.
#'
#' @param group the cells of the weights, in the order of `att`.
#' @param agg_weights the weights, one row per target.
#' @param fs the first stage: the shares `pg` by cohort, and the cohort labels.
#' @return a matrix of the cohorts times the targets: the influence of a unit is
#'   its weight times the entry of its cohort (see `lin_inf()`).
#' @noRd
get_weight_influence <- function(att, group, agg_weights, fs, p, by_period = FALSE) {
  group <- group |> merge(fs$shares, by = "G", sort = FALSE)

  group[, time := as.integer(time)]

  if (allNA(p$cohortvar2)) {
    group[, G := as.integer(G)]
    setorder(group, time, G)
  } else {
    M <- 1L + length(p$cohortvar2)
    gcol_w <- paste0("G", seq_len(M))
    group[, mg := ming(G)]
    for(d in seq_len(M)){
      group[, (paste0("G", d)) := gd(G, d)]
    }
    sortcols <- c("time", "mg", gcol_w)
    if ("event" %in% names(group)) sortcols <- c(sortcols, "event") # one row per event in a stacked fit
    do.call(setorderv, c(list(group), list(sortcols))) # sort
  }

  n_cohort <- length(fs$cohorts)
  rows <- asplit(agg_weights, 1)
  if (!p$parallel) {
    inf_weights <- vapply(rows, function(x) {
      get_weight_influence_param(x, group, att, fs$cohorts, by_period)
    }, numeric(n_cohort))
  } else {
    inf_weights <- unlist(mclapply(rows, function(x) {
      get_weight_influence_param(x, group, att, fs$cohorts, by_period)
    }))
  }

  return(matrix(inf_weights, n_cohort, nrow(agg_weights)))
}

#' Influence from the weight calculation.
#'
#' The weight of a cell is the cohort share pgi / sum(pgi), so the estimated
#' weight adds a term to the influence function. The plain aggregation weights
#' are positive and share one denominator. The double DiD weights are a signed
#' pair, and each period has its own denominator, so `by_period` splits the sum
#' into one block for each period and keeps the sign.
#'
#' @param agg_weights numeric vector, the weight of each row of `group`.
#' @param group the group-time table, with the cohort share `pg`.
#' @param gt_att the g-t estimates.
#' @param cohorts the cohort labels of the first stage.
#' @param by_period logical, normalize each period on its own.
#' @return the influence of a unit of weight 1 in each cohort.
#' @noRd
get_weight_influence_param <- function(agg_weights, group, gt_att, cohorts, by_period = FALSE) {
  n_cohort <- length(cohorts)
  keepers <- which(agg_weights != 0)
  if (length(keepers) == 0) {
    return(rep(0, n_cohort))
  } # for direct double did
  group <- group[keepers, ]
  signs <- sign(agg_weights[keepers])
  att_keep <- as.vector(gt_att)[keepers]

  # the share of a cell moves with the units of its cohort, so the influence of
  # a unit depends only on its cohort
  cell_cohort <- match(group[, G], cohorts)

  blocks <- if (by_period) group[, time] else rep(1L, nrow(group))

  # one normalized share for each block: d(pgi / sum(pgi))
  inf_weight <- rep(0, n_cohort)
  for (b in unique(blocks)) {
    idx <- which(blocks == b)
    pg_b <- group[idx, pg]
    v <- signs[idx] * att_keep[idx]
    # the sums over the cells of the block that belong to each cohort
    own_v <- tabulate_sum(cell_cohort[idx], v, n_cohort)
    own_n <- tabulate_sum(cell_cohort[idx], rep(1, length(idx)), n_cohort)
    pv <- sum(pg_b * v)
    inf_weight <- inf_weight + (own_v - pv) / sum(pg_b) - (own_n - sum(pg_b)) * pv / sum(pg_b)^2
  }

  inf_weight[abs(inf_weight) < sqrt(.Machine$double.eps) * 10] <- 0 # fill zero
  return(inf_weight)
}

#' The sum of `x` by an integer index in `1..n`, zero for an absent index.
#' @noRd
tabulate_sum <- function(index, x, n) {
  out <- numeric(n)
  agg <- rowsum(x, index)
  out[as.integer(rownames(agg))] <- agg[, 1]
  out
}

# se -------------------------------------------------------------------

#' Aggregated standard error.
#' @noRd
get_se <- function(inf_matrix, aux, p) {
  if (p$boot) {
    cluster <- aux$cluster

    top_quant <- 0.75
    bot_quant <- 0.25
    if (!allNA(p$clustervar)) {
      # take average within the cluster
      cluster_n <- stats::aggregate(cluster, by = list(cluster), length)[, 2]
      inf_matrix <- fsum(inf_matrix, cluster) / cluster_n # the mean without 0 for each cluster of each setting
    }

    boot_results <- BMisc::multiplier_bootstrap(inf_matrix, biters = p$biters) |> as.data.table()

    boot_top <- boot_results[, lapply(.SD, function(x) stats::quantile(x, top_quant, type = 1, na.rm = TRUE))]
    boot_bot <- boot_results[, lapply(.SD, function(x) stats::quantile(x, bot_quant, type = 1, na.rm = TRUE))]

    dt_se <- rbind(boot_bot, boot_top) |> transpose()
    names(dt_se) <- c("boot_bot", "boot_top")

    # get sigma
    se <- dt_se[, (boot_top - boot_bot) / (qnorm(top_quant) - qnorm(bot_quant))]
    se[se < sqrt(.Machine$double.eps) * 10] <- NA
  } else {
    inf_matrix <- inf_matrix |> as.data.table()
    se <- inf_matrix[, lapply(.SD, function(x) sqrt(sum(x^2, na.rm = TRUE) / length(x)^2))] |> as.vector() # divides by n, matching the did package (see TODO.md)
  }

  # get critical value
  crit_val <- NA
  point_crit_val <- qnorm(1 - p$alpha / 2)
  if (p$cband) {
    boot_tv <- apply(boot_results, 1, function(b) {
      max(abs(b / se), na.rm = TRUE)
    })
    boot_tv <- boot_tv[is.finite(boot_tv)]
    crit_val <- quantile(boot_tv, 1 - p$alpha, type = 1, na.rm = TRUE)
  }
  if (is.na(crit_val) || is.infinite(crit_val) || crit_val < point_crit_val) {
    crit_val <- point_crit_val
  }

  return(list(se = unlist(se), crit_val = crit_val))
}

# auxilary steps in the main fastdid function

#' The names of the experimental options of `exper`.
#' @noRd
exper_arg_names <- function() {
  return(c("filtervar", "filtervar_post", "only_balance_2by2", "aggregate_scheme",
           "max_control_cohort_diff", "only_est_min", "only_est_max", "effect_tol", "event_level",
           "fixed_target",
           "overid_by"))
}

get_exper_default <- function(exper, exper_args){
  for(arg in exper_args){
    if(is.null(exper[[arg]])){
      exper[[arg]] <- NA
    }
  }
  
  if(!is.na(exper$only_balance_2by2) && exper$only_balance_2by2){ #will create this col in the get_aux part
    exper$filtervar <- "no_na"
    exper$filtervar_post <- "no_na"
  }
  if(is.na(exper$effect_tol)){
    exper$effect_tol <- 1e-7
  }
  if(is.na(exper$overid_by)){
    exper$overid_by <- "paste(event, e)"
  }
  if(is.na(exper$fixed_target)){
    exper$fixed_target <- FALSE
  }
  
  return(exper)
}

coerce_dt <- function(dt, p){
  
  if(!allNA(p$cohortvar2)){return(coerce_dt_doub(dt, p))} #in doubledid.R

  if(nrow(dt) == 0){
    stop("no data after coercing the dataset")
  }

  #check if there is available never-treated group
  if(!is.infinite(dt[, max(G)])){
    if(p$control_option == "both"){warning("no never-treated available, effectively using not-yet-but-eventually-treated as control")}
    if(p$control_option == "never"){stop("no never-treated available.")}
  }
  
  if(p$allow_unbalance_panel){
    dt_inv_raw <- dt[dt[, .I[1], by = unit]$V1]
    setorder(dt_inv_raw, G)
    dt_inv_raw[, new_unit := seq_len(.N)] #let unit start from 1 .... N, useful for knowing which unit is missing
    dt <- dt |> merge(dt_inv_raw[,.(unit, new_unit)], by = "unit", sort = FALSE)
    dt[, unit := new_unit]
  }
  
  setorder(dt, time, G, unit) #sort the dataset essential for the sort-once-quick-access 
  
  #deal with time, coerice time to 1,2,3,4,5.......
  time_periods <- dt[, unique(time)]

  time_offset <- min(time_periods) - 1 #assume time starts at 1, first is min after sort :)
  if(time_offset != 0){
    dt[, G := G-time_offset]
    
    dt[, time := time-time_offset]
    time_periods <- time_periods - time_offset
  }
  
  time_step <- 1 #time may not jump at 1
  if(length(time_periods) > 1 && any(time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)] != 1)){
    # Calculate all intervals between consecutive time periods
    all_intervals <- time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)]

    
    
    # Check if all intervals are identical (uniform step)
    if(length(unique(all_intervals)) > 1){
      stop("Time step is not uniform. Time periods: ", paste(head(time_periods, 10), collapse = ", "),
           if(length(time_periods) > 10) "..." else "",
           ". Intervals between periods: ", paste(unique(all_intervals), collapse = ", "),
           ". fastdid requires uniformly-spaced time periods.")
    }
    
    time_step <- all_intervals[1]
    time_periods <- (time_periods-1)/time_step+1
    
    # Verify that normalization worked (should always be consecutive integers now)
    if(any(time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)] != 1)){
      stop("Internal error: time normalization failed. Please report this issue.")
    }
    
    dt[G != 1, G := (G-1)/time_step+1]
    dt[time != 1, time := (time-1)/time_step+1]
  }
  
  #add the information to t
  t <- list()
  t$time_step <- time_step
  t$time_offset <- time_offset

  return(list(dt = dt, p = p, t = t))
  
}

get_auxdata <- function(dt, p){
  
  time_periods <- dt[, unique(time)]
  id_size <- dt[, uniqueN(unit)]
  
  # Validate basic data structure
  if(id_size <= 0){
    stop("Invalid data structure: id_size is ", id_size, ". Dataset must contain at least one unit.")
  }
  if(length(time_periods) == 0){
    stop("Invalid data structure: no time periods found in the dataset.")
  }
  
  #construct the outcomes list for fast access later
  #loop for multiple outcome
  outcomes_list <- list()
  for(outcol in p$outcomevar){
    outcomes <- list()
    
    if(!p$allow_unbalance_panel){
      for(i in time_periods){
        start <- (i-1)*id_size+1
        end <- i*id_size
        if(start > end){
          stop("Invalid sequence when extracting outcomes: start (", start, ") > end (", end, ") for time period ", i, 
               ". This suggests an issue with the data structure (id_size=", id_size, ").")
        }
        outcomes[[i]] <- dt[seq(start,end), get(outcol)]
      }
    } else {
      
      for(i in time_periods){
        #populate a outcome vector of length N with outcome data in the right place
        #NA is data gone or missing, will be addressed in estimate_did_rc
        outcome_period <- rep(NA, id_size)
        data_pos <- dt[time == i, unit] #units observed in i
        outcome_period[data_pos] <- dt[time == i, get(outcol)]
        outcomes[[i]] <- outcome_period
      }
      
    }
    
    outcomes_list[[outcol]] <- outcomes
  }
  
  #the time-invariant parts 
  if(!p$allow_unbalance_panel){
    dt_inv <- dt[seq_len(id_size)]
  } else {
    dt_inv <- dt[dt[, .I[1], by = unit]$V1] #the first observation
    setorder(dt_inv, unit) #can't move this outside
  }
  
  cohorts <- dt_inv[, unique(G)]
  cohort_sizes <- dt_inv[, .(cohort_size = .N) , by = G]
  # the per-cell control selection reads these, so the cohort strings are parsed once
  cohort_G <- cohort_sizes[, G]
  cohort_first <- ming(cohort_G)
  cohort_end <- cumsum(cohort_sizes[, cohort_size])
  cohort_dates <- sapply(seq_len(1L + length(stats::na.omit(p$cohortvar2))),
                         function(d) gd(cohort_G, d))
  cohort_dates <- matrix(cohort_dates, nrow = length(cohort_G))
  max_treated_first <- max(cohort_first[is.finite(cohort_first)], -Inf)
  
  # the optional columns
  varycovariates <- list()
  if(!allNA(p$varycovariatesvar)){
    for(i in time_periods){
      start <- (i-1)*id_size+1
      end <- i*id_size
      if(start > end){
        stop("Invalid sequence when extracting varying covariates: start (", start, ") > end (", end, ") for time period ", i, 
             ". This suggests an issue with the data structure (id_size=", id_size, ").")
      }
      varycovariates[[i]] <- dt[seq(start,end, by = 1), .SD, .SDcols = p$varycovariatesvar]
    }
  } else {
    varycovariates <- NA
  }
  
  #create na indicator for filtering
  if(!is.na(p$exper$only_balance_2by2) && p$exper$only_balance_2by2){
    if("no_na" %in% names(dt)){stop("no_na is already in dt, consider using another column name")}
    varnames <- unlist(p[str_ends(names(p), "var")], recursive = TRUE) #get all the argument that ends with "var"
    varnames <- varnames[!varnames %in% c(p$timevar, p$unitvar, p$cohortvar) & !is.na(varnames) & !is.null(varnames)]
    dt[, no_na := TRUE]
    for(col in varnames){
      if(is.na(col)){next}
      dt[is.na(get(col)), no_na := FALSE]
    }
  }
  
  # filters
  filters <- list()
  if(!is.na(p$exper$filtervar)){
    for(t in time_periods){
      filters[[t]] <- unlist(dt[time == t,  .SD, .SDcols = p$exper$filtervar])
      if(p$allow_unbalance_panel){stop("unbalance panel not supported with filtervar")}
    }
  } else {
    filters <- NA
  }
  
  if(!allNA(p$covariatesvar)){
    covariates <- dt_inv[,.SD, .SDcols = p$covariatesvar]
  } else {
    covariates <- NA
  }
  
  if(!is.na(p$clustervar)){
    cluster <- dt_inv[, .SD, .SDcols = p$clustervar] |> unlist()
  } else {
    cluster <- NA
  }
  
  if(!is.na(p$weightvar)){
    weights <- dt_inv[, .SD, .SDcols = p$weightvar] |> unlist()
    weights <- weights/mean(weights) #normalize
  } else {
    weights <- rep(1, id_size)
  }
  
  aux <- as.list(environment())
  aux$dt <- NULL
  aux$p <- NULL
  class(aux) <- "locked"
  
  return(aux)
  
}

convert_targets <- function(results, p, t){
  
  if(!is.na(p$exper$aggregate_scheme)){return(results)}  #no conversion back if use custom
  
  switch(p$result_type,
         dynamic = {
           results[, event_time := target]
           setcolorder(results, "event_time", before = 1)
         },
         group = {
           results[, type := ifelse(target >= 0, "post", "pre")]
           results[, cohort := recover_time(abs(target), t)]
           setcolorder(results, "cohort", before = 1)
         },
         time = {
           results[, type := ifelse(target >= 0, "post", "pre")]
           results[, time := recover_time(abs(target), t)]
           setcolorder(results, "time", before = 1)
         },
         simple = {
           results[, type := ifelse(target >= 0, "post", "pre")]
         },
         group_time = {
           results[, cohort := as.numeric(str_split_i(target, "\\.", 1))]
           results[, time :=  as.numeric(str_split_i(target, "\\.", 2))]
           
           #recover the time
           results[, cohort := recover_time(cohort, t)]
           results[, time := recover_time(time, t)]
           
         },
         group_group_time = {
           results[, cohort := str_split_i(target, "\\.", 1)]
           results[, time :=  as.numeric(str_split_i(target, "\\.", 2))]

           M <- 1L + length(p$cohortvar2)
           for(d in seq_len(M)){
             col_name <- paste0("cohort", d)
             results[, (col_name) := recover_time(gd(cohort, d), t)]
           }

           results[, time := recover_time(time, t)]
           results[, `:=`(cohort = NULL)]
         },
         dynamic_stagger = {
           results[, event_time_1 :=  as.numeric(str_split_i(target, "\\.", 1))]
           results[, event_stagger :=  as.numeric(str_split_i(target, "\\.", 2))]
         },
         dynamic_event = {
           results[, event_time := target]
           setcolorder(results, "event_time", before = 1)
         }
  )
  
  results[, target := NULL]
  
  if(p$add_base_period){
    results <- results |> rbind(data.table(event_time = -1 - p$anticipation, att = 0, se = 0, outcome = p$outcomevar, att_ciub = 0, att_cilb = 0))
  }
  
  return(results)
}

# small stuff ---------

recover_time <- function(time, t){
  return(((time-1)*t$time_step)+1+t$time_offset)
}

#locked list
#from: https://stackoverflow.com/questions/58776481/make-r-function-return-a-locked-immutable-list
.S3method("[[<-", "locked", function(value) {stop("Can't assign into locked object")})
.S3method("[<-", "locked", function(value) {stop("Can't assign into locked object")})
.S3method("$<-", "locked", function(value) {stop("Can't assign into locked object")})



# utils -----------------------------------

g1 <- function(GG){
  if(is.numeric(GG)){return(GG)}
  return(as.numeric(str_split_i(GG, "-", 1)))
}

g2 <- function(GG){
  return(as.numeric(str_split_i(GG, "-", 2)))
}

#' Extract the d-th event timing from the G string.
#' @noRd
gd <- function(GG, d){
  if(is.numeric(GG)){return(GG)}
  return(as.numeric(str_split_i(GG, "-", d)))
}

#' Minimum over all confounding events d != 1 (g' in the paper).
#' @noRd
gprime <- function(GG){
  if(is.numeric(GG)){return(Inf)}
  M <- n_events(GG)
  if(M < 2){return(Inf)}
  result <- gd(GG, 2)
  if(M >= 3){
    for(d in 3:M){
      result <- pmin(result, gd(GG, d))
    }
  }
  result
}

#' Minimum over ALL events (ming = min(g1, gprime)).
#' @noRd
ming <- function(GG){
  if(is.numeric(GG)){return(GG)}
  pmin(g1(GG), gprime(GG))
}

#' Number of events M from a G string vector.
#' @noRd
n_events <- function(GG){
  if(is.numeric(GG)){return(1L)}
  length(str_split(as.character(GG[1]), "-")[[1]])
}

# overridden function -------------------------------------------------

coerce_dt_doub <- function(dt, p){

  M <- 1L + length(p$cohortvar2)      # total number of events
  gcol <- paste0("G", seq_len(M))     # c("G1", "G2", ..., "GM")

  setnames(dt, "G", "G1")
  dt[, mg := Reduce(pmin, .SD), .SDcols = gcol]
  do.call(setorderv, c(list(dt), list(c("time", "mg", gcol, "unit"))))

  #check if there is available never-treated group
  if(!is.infinite(dt[, max(mg)])){
    if(p$control_option == "both"){warning("no never-treated available, effectively using not-yet-but-eventually-treated as control")}
    if(p$control_option == "never"){stop("no never-treated available.")}
  }

  if(p$allow_unbalance_panel){ #let unit start from 1 .... N, useful for knowing which unit is missing
    dt_inv_raw <- dt[dt[, .I[1], by = unit]$V1]
    do.call(setorderv, c(list(dt_inv_raw), list(c("mg", gcol))))
    dt_inv_raw[, new_unit := seq_len(.N)]
    dt <- dt |> merge(dt_inv_raw[,.(unit, new_unit)], by = "unit", sort = FALSE)
    dt[, unit := new_unit]
  }

  #deal with time, coerce time to 1,2,3,4,5.......
  time_periods <- dt[, unique(time)]

  if(length(time_periods) == 0){
    stop("no data after coercing the dataset")
  }

  time_offset <- min(time_periods) - 1 #assume time starts at 1, first is min after sort :)
  if(time_offset != 0){
    dt[, c(gcol) := lapply(.SD, function(x) x - time_offset), .SDcols = gcol]
    dt[, time := time - time_offset]
    time_periods <- time_periods - time_offset
  }

  time_step <- 1 #time may not jump at 1
  if(any(time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)] != 1)){
    # Calculate all intervals between consecutive time periods
    all_intervals <- time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)]

    # Check if all intervals are identical (uniform step)
    if(length(unique(all_intervals)) > 1){
      stop("Time step is not uniform. Time periods: ", paste(head(time_periods, 10), collapse = ", "),
           if(length(time_periods) > 10) "..." else "",
           ". Intervals between periods: ", paste(unique(all_intervals), collapse = ", "),
           ". fastdid requires uniformly-spaced time periods.")
    }

    time_step <- all_intervals[1]
    time_periods <- (time_periods-1)/time_step+1

    # Verify that normalization worked (should always be consecutive integers now)
    if(any(time_periods[2:length(time_periods)] - time_periods[seq_len(length(time_periods)-1)] != 1)){
      stop("Internal error: time normalization failed. Please report this issue.")
    }

    for(g in gcol){
      dt[get(g) != 1, c(g) := (get(g)-1)/time_step+1]
    }

    dt[time != 1, time := (time-1)/time_step+1]
  }
  dt[, mg := Reduce(pmin, .SD), .SDcols = gcol]       # recompute after normalization
  dt[, G := do.call(paste, c(.SD, list(sep="-"))), .SDcols = gcol]   # create G string

  #add the information to t
  t <- list()
  t$time_step <- time_step
  t$time_offset <- time_offset

  if(nrow(dt) == 0){
    stop("no data after coercing the dataset")
  }

  return(list(dt = dt, p = p, t = t))

}

# effect model scheme ----------------------------------------------------------

#' The scheme for a formula-based second stage.
#'
#' A cell equals the pure target effect plus the confounding effect. The user
#' models one component as a linear function of cell features. The model is fit
#' by weighted least squares on the cells where the component is observed alone
#' (the clean cells), and imputed into the confounded cells. A cell is estimable
#' when its regressor row lies in the row space of the fit design. The imputed
#' value is then a linear combination of first-stage cells, so the weights slot
#' into the same contract as `get_es_scheme()`.
#'
#' Fit modes: `"separate"` fits one component on its clean cells. `"joint"`
#' models the sequential marginal effect of every event in the order of the
#' cohort columns and fits on every cell; the cell is the telescoping sum of
#' the marginal effects of its active events, so no additivity is assumed.
#' `"ordered"` is the same for the k-th occurrence of one event kind, and
#' `"state"` models the cell by its state.
#'
#' @param cells the cell table from `get_cell_table()`.
#' @param att the first-stage estimates.
#' @param fs the first stage, for the over-identification test.
#' @return a list: `group_time` (the reported rows), `es_det_weight`,
#'   `es_sto_weight` (zero), `missing` (the rows that are not estimable alone),
#'   `miss` (their design rows and the fits), and `diag` (weights, cells, fit,
#'   overid).
#' @noRd
get_effect_scheme <- function(cells, att, fs, p) {
  tab <- build_effect_table(cells, p)
  K <- nrow(tab)

  # the direct rows: a clean cell is the pure target effect, pre-periods included
  direct <- tab[clean1 == TRUE & is.finite(first)]
  direct[, `:=`(event = 1L, e = t - first, component = "direct", estimable = TRUE,
                leverage = 0, e_gap = 0,
                xi = NA_integer_, dval = 1, xsign = NA_real_)]
  if (p$effect_fit %in% c("ordered", "state")) direct[, `:=`(level = L1, level_prev = 0)]
  rep_rows <- direct
  fits <- list()
  xrows <- list()

  if (p$effect_kind != "unrestricted") {
    long <- switch(p$effect_fit,
                   separate = build_component_rows(tab, p),
                   state = build_state_rows(tab, p),
                   build_event_rows(tab, p))
    long[, lid := .I] # a cell has one row per modeled event, so the cell index is not unique
    if (p$effect_fit == "state") { # the state before event k is the row of event k - 1
      long[, lid_prev := lid[match(paste(cell, event - 1L), paste(cell, event))]]
    }
    X <- build_design(p$effect_model, long)

    # fit each component, and record the design row of each modeled row
    for (comp in unique(long[, component])) {
      in_comp <- long[, component == comp]
      lr <- long[in_comp]
      Xc <- X[in_comp, , drop = FALSE]
      fit_long <- lr[, fit]
      tr <- lr[target == TRUE]
      if (nrow(tr) == 0) next
      # a component with no clean cell identifies nothing
      if (!any(fit_long)) {
        tr <- tr[!duplicated(cell)]
        tr[, `:=`(estimable = FALSE, leverage = NA_real_, e_gap = NA_real_, dval = NA_real_,
                  xsign = NA_real_)]
        if (comp == "confound") tr[, `:=`(event = 1L, e = e1)]
        rep_rows <- rbind(rep_rows, tr, fill = TRUE)
        next
      }
      # a stacked design sums the event rows of a cell
      fit_cells <- sort(unique(lr[fit_long, cell]))
      S <- Matrix::sparseMatrix(i = match(lr[fit_long, cell], fit_cells),
                                j = seq_len(sum(fit_long)), x = 1,
                                dims = c(length(fit_cells), sum(fit_long)))
      Xf <- S %*% Xc[fit_long, , drop = FALSE]
      fit <- wls_fit(Xf, as.vector(att)[fit_cells], tab[fit_cells, pg], p$exper$effect_tol)
      fit$cells <- fit_cells
      fit$component <- comp
      # the bin of a fit cell for the test reads the row of its last active event
      last <- lr[fit_long][order(cell, -event)][!duplicated(cell)]
      fit$bin <- rep_len(as.character(last[, eval(parse(text = p$exper$overid_by))]), nrow(last))
      fits[[comp]] <- fit

      # the event-time gap to the last fit cell of the same cohort and event
      own_max <- lr[fit == TRUE, .(emax = max(e)), by = .(G, event)]
      tr <- merge(tr, own_max, by = c("G", "event"), all.x = TRUE, sort = FALSE)
      tr[, e_gap := pmax(e - emax, 0)]
      Xt <- Xc[match(tr[, lid], lr[, lid]), , drop = FALSE]
      if (comp == "confound") { # the confounding effect of a cell is the sum of its event rows
        tr[, e_gap := max(e_gap), by = cell]
        tr_cells <- unique(tr[, cell])
        St <- Matrix::sparseMatrix(i = match(tr[, cell], tr_cells), j = seq_len(nrow(tr)), x = 1,
                                   dims = c(length(tr_cells), nrow(tr)))
        Xt <- St %*% Xt
        tr <- tr[!duplicated(cell)]
      }
      if (comp == "state") { # the marginal effect of event k is the state after it minus the state before it
        prev <- match(tr[, lid_prev], lr[, lid])
        has_prev <- !is.na(prev)
        Xp <- Matrix::Diagonal(x = as.numeric(has_prev)) %*%
          Xc[fifelse(has_prev, prev, 1L), , drop = FALSE]
        Xt <- Xt - Xp
      }
      tr[, xi := .I]
      xrows[[comp]] <- Xt

      est <- rows_estimable(Xt, fit, p$exper$effect_tol)
      lev <- rep(NA_real_, nrow(tr))
      lev[est] <- rows_leverage(Xt[est, , drop = FALSE], fit)
      # the interacted target effect of a confound row is the cell minus the confounding effect
      confound <- comp == "confound"
      tr[, `:=`(estimable = est, leverage = lev, dval = if (confound) 1 else NA_real_,
                xsign = fifelse(est, if (confound) -1 else 1, NA_real_))]
      # the reported row is the effect of event 1, whichever component was modeled
      if (confound) tr[, `:=`(event = 1L, e = e1)]
      rep_rows <- rbind(rep_rows, tr, fill = TRUE)
    }
  }

  return(finish_effect_scheme(rep_rows, tab, fits, xrows, p, att, fs))
}

#' Order the reported rows, split the rows that are not estimable alone from
#' them, and build the diagnostics.
#' @noRd
finish_effect_scheme <- function(rep_rows, tab, fits, xrows, p, att, fs) {
  M <- 1L + length(p$cohortvar2)
  gcol <- paste0("G", seq_len(M))
  rep_rows[, prio := match(component, c("direct", "target", "confound", "joint", "state"))]
  do.call(setorderv, c(list(rep_rows), list(c("time", "mg", gcol, "event", "prio"))))

  # the effect of event 1 of a cohort with a confounding event in the same period is in no target
  same <- rep_rows[, component != "direct" & event == 1L & first == gp]
  message_same_period(tab[cell %in% rep_rows[same, cell], unique(G)], tab)
  if (anyDuplicated(rep_rows[!same, paste(cell, event)])) {
    stop("a cell has two rows for one event. please report this to the maintainer.")
  }
  keep <- rep_rows[, estimable & !same]
  if (!any(keep)) {
    stop("no cell is estimable under the effect model.")
  }
  if (!rep_rows[keep, any(event == 1L & e >= -p$anticipation)]) {
    warning("no event-specific post-period effect is identified for any cohort. ",
            "check that some cohort has the first event at a different time than the confounding events.")
  }

  weight <- effect_weight(rep_rows[keep], fits, xrows, tab)
  diag <- list(
    weights = weight,
    cells = rep_rows[, .(G, time, event, component, estimable, leverage, e_gap)],
    fit = lapply(fits, function(f) fit_summary(f, att, tab)),
    overid = lapply(fits, function(f) get_effect_overid(f, fs, f$bin))
  )

  # the levels of a switch serve a custom aggregation, for example one target per move
  out_cols <- c("G", "time", "pg", "mg", gcol, "event", "e", "component")
  if (!allNA(p$exper$event_level)) out_cols <- c(out_cols, "level", "level_prev")
  out <- rep_rows[keep, out_cols, with = FALSE]
  missing <- rep_rows[!estimable & !same, c(out_cols, "cell", "xi"), with = FALSE]
  return(list(group_time = out, es_det_weight = weight, es_sto_weight = NULL, missing = missing,
              miss = list(X = xrows, fits = fits), diag = diag))
}

#' The factored weights of the reported rows, from the design row of each one.
#' @noRd
effect_weight <- function(rows, fits, xrows, tab) {
  n <- nrow(rows)
  K <- nrow(tab)
  d <- rows[, which(!is.na(dval))]
  D <- Matrix::sparseMatrix(i = d, j = rows[d, cell], x = rows[d, dval], dims = c(n, K))
  terms <- list()
  for (comp in names(fits)) {
    fit <- fits[[comp]]
    r <- rows[, which(component == comp & !is.na(xsign))]
    if (!length(r)) next
    # a row of the selection matrix carries the sign of the row
    Sel <- Matrix::sparseMatrix(i = r, j = seq_along(r), x = rows[r, xsign], dims = c(n, length(r)))
    tw <- Matrix::summary(fit$XtW)
    C <- Matrix::sparseMatrix(i = tw$i, j = fit$cells[tw$j], x = tw$x, dims = c(ncol(fit$X), K))
    terms[[comp]] <- list(X = Sel %*% xrows[[comp]][rows[r, xi], , drop = FALSE],
                          P = fit$pinv, C = C)
  }
  return(new_effect_weight(D, terms, rows = rows[, paste0(G, ".", time, ".", event)],
                           cols = tab[, paste0(G, ".", time)]))
}

#' Say how many cohorts are out of every target because the first event and a
#' confounding event are in the same period.
#' @noRd
message_same_period <- function(cohorts, cells) {
  if (length(cohorts) == 0) return(invisible(NULL))
  sizes <- unique(cells[is.finite(G1), .(G, pg)])
  share <- sizes[G %in% cohorts, sum(pg)] / sizes[, sum(pg)]
  message(length(cohorts),
          " cohort(s) have the first event and a confounding event in the same period. ",
          "the effects after the event of these cohorts are in no summary. ",
          "their share of the treated units is ", signif(share, 3), ".")
  return(invisible(NULL))
}

# cell features ----------------------------------------------------------------

#' The cell table with the features that a formula can use.
#'
#' Adds the cell index, the event times `e1..eM`, the earliest confounding
#' date `gp`, the confounding profile `gconf`, and the windows: `active1` and
#' `clean1` for the target effect, `activec` and `cleanc` for the confounding
#' effect. The windows use the anticipation of each event. `first` is the date
#' of the target event. With ordered events the target event is the first
#' switch, and `clean1` ends at the second switch.
#' @noRd
build_effect_table <- function(cells, p) {
  tab <- copy(cells)
  M <- 1L + length(p$cohortvar2)
  tab[, cell := .I]
  tab[, ord := .I]
  tab[, gvec := G]
  tab[, t := as.numeric(time)]
  for (d in seq_len(M)) {
    tab[, (paste0("e", d)) := t - get(paste0("G", d))]
  }
  tab[, gp := gprime(G)]
  tab[, gconf := str_split_fixed(G, "-", 2)[, 2]]
  a1 <- p$anticipation
  a2 <- p$anticipation2
  tab[, first := G1]
  if (p$effect_fit %in% c("ordered", "state")) {
    add_switch_columns(tab, M, p$exper$event_level)
    tab[, `:=`(first = S1, gp = S2)]
  }
  tab[, active1 := t >= first - a1]
  tab[, clean1 := t < gp - a2]
  tab[, activec := t >= gp - a2]
  tab[, cleanc := t < first - a1]
  return(tab)
}

#' The switches of an ordered treatment, by reference.
#'
#' Adds the date `S_k` of the k-th switch and the level `L_k` that it moves
#' the treatment to. Without `event_level` the cohort columns are in the order
#' of the switches and the level is the parity, the status of an on-and-off
#' treatment. With `event_level` a cohort column is one event "switch to this
#' level", so the k-th switch of a cohort is its k-th date.
#' @noRd
add_switch_columns <- function(tab, M, event_level) {
  dates <- as.matrix(tab[, paste0("G", seq_len(M)), with = FALSE])
  if (allNA(event_level)) {
    sw <- matrix(seq_len(M), nrow(tab), M, byrow = TRUE)
    event_level <- seq_len(M) %% 2L
  } else {
    sw <- t(apply(dates, 1, order))
  }
  # `set` reads no column of `tab`, so a local name cannot collide with one
  for (k in seq_len(M)) {
    set(tab, j = paste0("S", k), value = dates[cbind(seq_len(nrow(tab)), sw[, k])])
    set(tab, j = paste0("L", k), value = event_level[sw[, k]])
  }
  return(invisible(tab))
}

#' Add the features of switch `k` to its rows, by reference: the date, the
#' event time, the level after the switch and before it, and the history.
#' With `event_level` the history holds the level of each switch as well.
#' @noRd
set_switch_features <- function(r, k, p) {
  r[, `:=`(event = as.integer(k), gown = as.character(get(paste0("S", k))), e = t - get(paste0("S", k)),
           level = get(paste0("L", k)), level_prev = if (k == 1L) 0 else get(paste0("L", k - 1L)))]
  r[, gactive := gown]
  hist <- lapply(seq_len(k), function(j) {
    if (allNA(p$exper$event_level)) return(r[, as.character(get(paste0("S", j)))])
    r[, paste0(get(paste0("S", j)), ":", get(paste0("L", j)))]
  })
  r[, ghist := do.call(paste, c(hist, list(sep = "-")))]
  return(invisible(r))
}

#' One row per cell and modeled component, for the separate fit.
#'
#' The target component has one row per cell where event 1 is active. Its fit
#' set is the clean cells. The confounding component has one row per cell and
#' active confounding event, and the design row of a cell is the sum of them.
#' Its fit set is the cells before event 1.
#' @noRd
build_component_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a2 <- p$anticipation2

  target <- tab[active1 == TRUE & is.finite(G1)]
  target[, `:=`(component = "target", event = 1L, gown = as.character(G1), gactive = as.character(G1),
                ghist = as.character(G1), e = e1)]
  target[, fit := clean1]
  # a cohort treated and confounded in the same period is tried under both components
  target[, target := !clean1 & G1 <= gp]

  confound <- rbindlist(lapply(2:M, function(d) {
    r <- tab[t >= get(paste0("G", d)) - a2]
    if (nrow(r) == 0) return(NULL)
    r[, `:=`(component = "confound", event = as.integer(d),
             gown = as.character(get(paste0("G", d))), e = get(paste0("e", d)))]
    r[, `:=`(gactive = gown, ghist = gown)]
    return(r)
  }))
  confound[, fit := cleanc]
  confound[, target := active1 & G1 >= gp]

  rows <- rbind(target, confound)
  return(rows)
}

#' One row per cell and active event, for the stacked fits.
#'
#' The design row of a cell is the sum of its event rows. `ghist` is the
#' cohort vector truncated at the event, so a formula can stratify on the
#' history of earlier events. In the ordered fit the event is the k-th switch.
#' @noRd
build_event_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a <- c(p$anticipation, rep(p$anticipation2, M - 1))
  rows <- rbindlist(lapply(seq_len(M), function(d) {
    if (p$effect_fit == "ordered") {
      r <- tab[t >= get(paste0("S", d)) - a[d]]
      if (nrow(r) == 0) return(NULL)
      r[, component := "joint"]
      return(set_switch_features(r, d, p))
    }
    r <- tab[t >= get(paste0("G", d)) - a[d]]
    if (nrow(r) == 0) return(NULL)
    r[, `:=`(component = "joint", event = as.integer(d), gown = as.character(get(paste0("G", d))),
             e = get(paste0("e", d)))]
    r[, gactive := gown]
    r[, ghist := do.call(paste, c(lapply(seq_len(d), function(k) as.character(get(paste0("G", k)))), list(sep = "-")))]
    r
  }))
  rows[, fit := TRUE]
  # a clean cell of event 1 is reported as it is
  rows[, target := !(event == 1L & clean1)]
  return(rows)
}

#' One row per cell and number of active events, for the state fit.
#'
#' The cell is a function of its state: the number of active events `nact`,
#' the current `level` of the treatment, the `status` (1 when the level is not
#' zero, the "on" state of an on-and-off treatment), and the time since the
#' last active event `e`. The row of event `k` describes the state after the
#' first `k` events. The actual state of the cell is its fit row, and the
#' marginal effect of event `k` is the difference between the states after `k`
#' and after `k - 1` events.
#' @noRd
build_state_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a <- p$anticipation
  nact <- Reduce(`+`, lapply(seq_len(M), function(d) as.integer(tab[, t >= get(paste0("G", d)) - a])))
  tab[, nact_cell := nact]
  rows <- rbindlist(lapply(seq_len(M), function(k) {
    r <- tab[nact_cell >= k]
    if (nrow(r) == 0) return(NULL)
    r[, `:=`(component = "state", nact = as.integer(k))]
    set_switch_features(r, k, p)
    r[, status := as.integer(level != 0)]
    r
  }))
  rows[, fit := event == nact_cell]
  rows[, target := !(event == 1L & clean1)]
  return(rows)
}

#' The design matrix of the long rows.
#'
#' One `model.matrix()` call over every row, so the factor levels and the
#' polynomial bases are shared between the fit rows and the target rows.
#' @noRd
build_design <- function(formula, long) {
  vars <- all.vars(formula)
  allowed <- names(long)
  bad <- setdiff(vars, allowed)
  if (length(bad) > 0) {
    stop("the effect model uses ", paste(bad, collapse = ", "), ". the available variables are: ",
         "gvec, t, event, e, gown, gactive, ghist, G1..GM, e1..eM, level and level_prev in the ordered ",
         "and the state fit, and status, nact in the state fit.")
  }
  X <- tryCatch({
    mf <- stats::model.frame(formula, data = long, na.action = stats::na.pass)
    Matrix::sparse.model.matrix(formula, mf)
  }, error = function(err) {
    stop("the effect model cannot be built: ", conditionMessage(err),
         ". an event time `e2..eM` is infinite for a cohort without that event; use `e` and `gown`.")
  })
  if (any(!is.finite(X@x))) {
    stop("the effect model has a non-finite regressor. an event time `e2..eM` is infinite for a cohort ",
         "without that event; use `e` and `gown`, which refer to the modeled event.")
  }
  return(X)
}

# linear algebra ---------------------------------------------------------------

#' Weighted least squares through the SVD of the normal matrix.
#' @noRd
wls_fit <- function(X, y, w, tol) {
  XtW <- Matrix::t(X) %*% Matrix::Diagonal(x = w)
  A <- as.matrix(XtW %*% X)
  s <- svd(A)
  keep <- s$d > tol * max(s$d, .Machine$double.eps)
  # the right singular vectors that remain span the row space, which rows_estimable() reads
  V <- s$v[, keep, drop = FALSE]
  pinv <- V %*% (t(V) / s$d[keep])
  coef <- as.vector(pinv %*% as.vector(XtW %*% y))
  fitted <- as.vector(X %*% coef)
  return(list(pinv = pinv, rank = sum(keep), V = V, X = X, w = w, XtW = XtW, y = y,
              coef = stats::setNames(coef, colnames(X)), fitted = fitted, resid = y - fitted))
}

#' Is the regressor row in the row space of the fit design?
#' @noRd
is_estimable <- function(x, fit, tol) {
  return(rows_estimable(matrix(x, nrow = 1), fit, tol))
}

#' Is each row of `X` in the row space of the fit design?
#'
#' The columns of `V` are orthonormal, so the squared distance of a row to the
#' row space is its squared norm minus the squared norm of its projection. The
#' rows go in chunks, because `X V` is dense.
#' @noRd
rows_estimable <- function(X, fit, tol) {
  out <- logical(nrow(X))
  for (i in row_chunks(nrow(X))) {
    x <- X[i, , drop = FALSE]
    nx <- Matrix::rowSums(x^2)
    r2 <- pmax(nx - rowSums(as.matrix(x %*% fit$V)^2), 0)
    out[i] <- sqrt(r2) <= sqrt(tol) * pmax(1, sqrt(nx))
  }
  return(out)
}

#' The leverage `x' P x` of each row of `X`, in chunks.
#' @noRd
rows_leverage <- function(X, fit) {
  out <- numeric(nrow(X))
  for (i in row_chunks(nrow(X))) {
    x <- X[i, , drop = FALSE]
    out[i] <- Matrix::rowSums(as.matrix(x %*% fit$pinv) * x)
  }
  return(out)
}

#' The row indices in chunks of at most `size`.
#' @noRd
row_chunks <- function(n, size = 20000L) {
  return(split(seq_len(n), ceiling(seq_len(n) / size)))
}

#' The weight of each fit cell in the imputed value `x' beta`.
#' @noRd
impute_weights <- function(x, fit) {
  return(as.vector(crossprod(fit$pinv %*% as.vector(x), fit$XtW)))
}

#' The weights on the K cells of a sum of rows not estimable alone, or NULL.
#' @noRd
impute_sum <- function(miss, rows, a, K, tol) {
  # the sum is estimable when each component's weighted design row is in its fit row space
  out <- numeric(K)
  for (comp in unique(rows[, component])) {
    fit <- miss$fits[[comp]]
    if (is.null(fit)) return(NULL)
    i <- which(rows[, component] == comp)
    x <- Matrix::colSums(miss$X[[comp]][rows[i, xi], , drop = FALSE] * a[i])
    if (!is_estimable(x, fit, tol)) return(NULL)
    w <- impute_weights(x, fit)
    # the interacted target effect is the cell minus the confounding effect
    if (comp == "confound") {
      out[fit$cells] <- out[fit$cells] - w
      out <- out + tabulate_sum(rows[i, cell], a[i], K)
    } else {
      out[fit$cells] <- out[fit$cells] + w
    }
  }
  return(out)
}

# diagnostics ------------------------------------------------------------------

#' A summary of one fit: the formula, the size, the rank, the coefficients,
#' and the residual of every fit cell.
#' @noRd
fit_summary <- function(fit, att, tab) {
  list(
    component = fit$component,
    n_fit = length(fit$cells),
    rank = fit$rank,
    coef = fit$coef,
    residuals = data.table(G = tab[fit$cells, G], time = tab[fit$cells, time],
                           att = fit$y, fitted = fit$fitted, resid = fit$resid)
  )
}

#' The over-identification test of one fit.
#'
#' The residual of the fit cells is a linear combination of first-stage cells,
#' so its variance comes from the first stage. The statistic is the
#' residual quadratic form in the pseudo-inverse of that variance, with the
#' degrees of freedom of the null space. The bootstrap does not cover it.
#' @noRd
get_effect_overid <- function(fit, fs) {
  n <- length(fit$cells)
  H <- fit$X %*% fit$pinv %*% fit$XtW
  R <- diag(n) - H
  W <- matrix(0, n, nrow(fs$cells))
  W[, fit$cells] <- R
  V <- lin_vcov(fs, list(W = W))
  r <- fit$resid
  df <- n - fit$rank
  if (df <= 0) return(list(stat = 0, df = 0, pvalue = NA_real_))
  s <- svd(V)
  keep <- s$d > 1e-10 * max(s$d)
  Vinv <- s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
  stat <- as.numeric(t(r) %*% Vinv %*% r)
  list(stat = stat, df = df, pvalue = stats::pchisq(stat, df, lower.tail = FALSE))
}

# the weights of an effect model ------------------------------------------------

#' The factored weights of the reported rows of an effect model on the cells.
#' @noRd
new_effect_weight <- function(D, terms, rows, cols) {
  # the weights are D + sum over the terms of X P C: see agent/ISSUES.md, entry 13
  return(structure(list(D = D, terms = terms, rows = rows, cols = cols),
                   class = "fastdid_effect_weight"))
}

#' The weights applied to the first-stage estimates, one row per reported row.
#' @noRd
ew_apply <- function(ew, v) {
  out <- as.vector(ew$D %*% v)
  for (tm in ew$terms) {
    out <- out + as.vector(tm$X %*% (tm$P %*% as.vector(tm$C %*% v)))
  }
  return(matrix(out, ncol = 1))
}

#' A dense matrix of targets times reported rows, times the weights.
#' @noRd
ew_left <- function(A, ew) {
  out <- as.matrix(A %*% ew$D)
  for (tm in ew$terms) out <- out + as.matrix(((A %*% tm$X) %*% tm$P) %*% tm$C)
  dimnames(out) <- list(rownames(A), ew$cols)
  return(out)
}

#' The weights of a subset of the reported rows.
#' @noRd
ew_rows <- function(ew, i) {
  terms <- lapply(ew$terms, function(tm) {
    tm$X <- tm$X[i, , drop = FALSE]
    return(tm)
  })
  return(new_effect_weight(ew$D[i, , drop = FALSE], terms, ew$rows[i], ew$cols))
}

#' The product of a weight matrix and the dense or factored weights of an earlier step.
#' @noRd
w_mult <- function(A, W) {
  if (inherits(W, "fastdid_effect_weight")) return(ew_left(A, W))
  return(A %*% W)
}

#' The number of reported rows and of first-stage cells.
#' @export
dim.fastdid_effect_weight <- function(x) {
  return(c(length(x$rows), length(x$cols)))
}

#' The dense matrix of the weights.
#' @export
as.matrix.fastdid_effect_weight <- function(x, ...) {
  out <- as.matrix(x$D)
  for (tm in x$terms) out <- out + as.matrix((tm$X %*% tm$P) %*% tm$C)
  dimnames(out) <- list(x$rows, x$cols)
  return(out)
}

#' A one-line summary of the weights.
#' @export
print.fastdid_effect_weight <- function(x, ...) {
  cat("<fastdid_effect_weight>", length(x$rows), "reported rows x", length(x$cols),
      "first-stage cells, in", length(x$terms),
      "fit component(s). as.matrix() gives the dense matrix.\n")
  return(invisible(x))
}

# the test of the effect model ------------------------------------------------

#' The over-identification test of one fit, on the mean residual of the bins `bin`.
#' @noRd
get_effect_overid <- function(fit, fs, bin) {
  ub <- sort(unique(bin))
  bi <- match(bin, ub)
  wb <- fit$w / rowsum(fit$w, bi)[bi]
  A <- Matrix::sparseMatrix(i = bi, j = seq_along(bin), x = wb,
                            dims = c(length(ub), length(bin)))
  # the mean residual of a bin is A (I - H) y, with H the fit
  M <- as.matrix(A - ((A %*% fit$X) %*% fit$pinv) %*% fit$XtW)
  W <- matrix(0, nrow(M), nrow(fs$cells))
  W[, fit$cells] <- M
  V <- lin_vcov(fs, list(W = W))
  r <- as.vector(M %*% fit$y)
  # a spanned bin has a mean residual of zero, so the cut is relative to A, not to M
  sm <- svd(M, nu = 0, nv = 0)$d
  df <- sum(sm > 1e-8 * max(svd(as.matrix(A), nu = 0, nv = 0)$d))
  bins <- data.table(bin = ub, n_cells = tabulate(bi, length(ub)), mean_resid = r,
                     se = sqrt(pmax(diag(V), 0)))
  if (df == 0) return(list(stat = 0, df = 0, pvalue = NA_real_, bins = bins))
  e <- eigen(V, symmetric = TRUE)
  keep <- seq_len(df)
  stat <- sum(as.vector(crossprod(e$vectors[, keep, drop = FALSE], r))^2 / e$values[keep])
  return(list(stat = stat, df = df, pvalue = stats::pchisq(stat, df, lower.tail = FALSE),
              bins = bins))
}

estimate_did <- function(dt_did, covvars, p, cache){
  # a direct call: do.call() would put the data into the call stack of every warning
  if(!p$allow_unbalance_panel){
    result <- estimate_did_bp(dt_did, covvars, p, cache)
  } else {
    result <- estimate_did_rc(dt_did, covvars, p, cache)
  }
  return(result)
}

# the 2x2 runs once per cell, so it reads plain vectors: data.table costs more than the arithmetic
estimate_did_bp <- function(dt_did, covvars, p, cache){
  
  # preprocess --------
  oldn <- nrow(dt_did)
  data_pos <- which(!is.na(dt_did[["D"]]))
  D <- dt_did[["D"]][data_pos]
  weights <- dt_did[["weights"]][data_pos]
  n <- length(data_pos)
  
  if(is.matrix(covvars)){
    ipw <- p$control_type %in% c("ipw", "dr") 
    or <- p$control_type %in% c("reg", "dr")
    covvars <- covvars[data_pos,] 
  } else {
    ipw <- FALSE
    or <- FALSE
  }
  
  # ipw --------

  if(ipw){
    if(is.null(cache)){ #if no cache, calcuate ipw
      #estimate the logit
      prop_score_est <- suppressWarnings(parglm::parglm.fit(covvars, D,
                                                    family = stats::binomial(),
                                                    weights = weights,
                                                    control = parglm::parglm.control(nthreads = ifelse(p$parallel, 1, getDTthreads())),
                                                    intercept = FALSE))
      class(prop_score_est) <- "glm" #trick the vcov function to think that this is a glm object to dispatch the write method
      #const is implicitly put into the ipw formula, need to incorporate it manually

      logit_coef <-  prop_score_est$coefficients
      
      if(anyNA(logit_coef)){
        warning("some propensity score estimation resulted in NA coefficients, likely cause by perfect colinearity")
      }
      
      prop_score_fit <- fitted(prop_score_est)
      if(max(prop_score_fit) >= 1-1e-10){warning(paste0("extreme propensity score: ", max(prop_score_fit), ", support overlap is likely to be violated"))} #<=0 (only in control) is fine for ATT since it is just not used 
      prop_score_fit <- pmin(1-1e-10, prop_score_fit) #for the ipw
      hess <- stats::vcov(prop_score_est) * n #for the influence function
      hess[is.na(hess)|abs(hess) > 1e10] <- 0
      
      cache <- list(hess = hess, ps = prop_score_fit)

    } else { #when using multiple outcome, ipw cache can be reused
      hess <- cache$hess
      prop_score_fit <- cache$ps
      logit_coef <- NA #won't be needing the approximate cache
    }

    ps <- prop_score_fit
    treat_ipw_weight <- weights*D
    cont_ipw_weight <- weights*ps*(1-D)/(1-ps)
    if(max(cont_ipw_weight) > 100){warning("extreme IPW weights detected (max: ",
                                           round(max(cont_ipw_weight), 2),
                                           "), estimates may be unstable")}

  } else {

    prop_score_fit <- rep(1,n)
    logit_coef <- NA
    hess <- NA

    treat_ipw_weight <- weights*D
    cont_ipw_weight <- weights*(1-D)

  }

  #delta y is needed for PR
  delta_y <- dt_did[["post.y"]][data_pos]-dt_did[["pre.y"]][data_pos]

  # or --------

  if(or){


    control_bool <- D==0
    reg_coef <- stats::coef(stats::lm.wfit(x = covvars[control_bool,], y = delta_y[control_bool],
                                           w = weights[control_bool]))

    if(anyNA(reg_coef)){
      stop("some outcome regression resulted in NA coefficients, likely cause by perfect colinearity")
    }

    #the control function from outcome regression
    or_delta <- as.vector(tcrossprod(reg_coef, covvars))
  } else {
    or_delta <- rep(0, n)
  }

  #did --------

  att_treat <- treat_ipw_weight*(delta_y-or_delta) #minus the OR adjust
  att_cont <- cont_ipw_weight*(delta_y-or_delta)

  weighted_treat_delta <- sum(att_treat)/sum(treat_ipw_weight)
  weighted_cont_delta <- sum(att_cont)/sum(cont_ipw_weight)

  att <- weighted_treat_delta - weighted_cont_delta
  
  # influence --------

  # influence from ipw
  if(ipw){

    M2 <- colMeans(cont_ipw_weight*(delta_y-weighted_cont_delta-or_delta) * covvars)

    score_ps <- weights*(D-ps) * covvars
    
    asym_linear_ps <- score_ps %*% hess

    #ipw for control
    inf_cont_ipw <- asym_linear_ps %*% as.matrix(M2)

  } else {inf_cont_ipw <- 0}

  if(or){

    M1 <- colMeans(treat_ipw_weight * covvars)
    M3 <- colMeans(cont_ipw_weight * covvars)

    or_x <- weights*(1-D) * covvars
    or_ex <- weights*(1-D)*(delta_y - or_delta) * covvars
    XpX <- crossprod(or_x, covvars)/n

    #calculate alrw = eX (XpX)^-1 by solve XpX*alrw = ex, much faster since avoided inv
    asym_linear_or <- t(solve(XpX, t(or_ex)))

    #or for treat
    inf_treat_or <- -asym_linear_or %*% M1 #a negative sign here, since or_delta is subtracted from the att

    #or for control
    inf_cont_or <- -asym_linear_or %*% M3

  } else {
    inf_treat_or <- 0
    inf_cont_or <- 0
  }

  # influence from did
  inf_cont_did <- att_cont - cont_ipw_weight*weighted_cont_delta
  inf_treat_did <- att_treat - treat_ipw_weight*weighted_treat_delta

  # the residuals are centered on the estimated group means, which deflates the
  # plug-in variance by (m-1)/m for a group of m effective units. inflate by the
  # Kish effective size of each group, else small cells under-cover.
  ess_treat <- sum(treat_ipw_weight)^2/sum(treat_ipw_weight^2)
  ess_cont <- sum(cont_ipw_weight)^2/sum(cont_ipw_weight^2)

  # a group of one effective unit has a zero residual, so its variance is not
  # estimable and the cell must be skipped
  if(!is.finite(ess_treat) || !is.finite(ess_cont) || ess_treat < 2 || ess_cont < 2){
    stop("a group has fewer than 2 effective units, the variance is not estimable")
  }
  inf_treat_did <- inf_treat_did * sqrt(ess_treat/(ess_treat-1))
  inf_cont_did <- inf_cont_did * sqrt(ess_cont/(ess_cont-1))

  #get overall influence function
  inf_cont <- (inf_cont_did+inf_cont_ipw+inf_cont_or)/mean(cont_ipw_weight)
  inf_treat <- (inf_treat_did+inf_treat_or)/mean(treat_ipw_weight)
  inf_func_no_na <- inf_treat - inf_cont

  #post process (fill zeros for irrelevant ones)
  inf_func <- rep(0, oldn) #the default needs to be 0 for the matrix multiplication
  inf_func_no_na <- inf_func_no_na * oldn / n #adjust the value such that mean over the whole id size give the right result
  inf_func[data_pos] <- inf_func_no_na
  
  return(list(att = att, inf_func = inf_func, cache = list(ps = prop_score_fit, hess = hess))) #for next outcome
}

estimate_did_rc <- function(dt_did, covvars, p, cache){

  
  # preprocess --------
   
  oldn <- dt_did[, .N]
  data_pos <-  which(dt_did[, !is.na(D)])
  dt_did <- dt_did[data_pos]
  n <- dt_did[, .N]
  
  #separate the dataset into pre and post
  dt_did[, inpre := as.numeric(!is.na(pre.y))]
  dt_did[, inpost := as.numeric(!is.na(post.y))]
  n_pre <- dt_did[, sum(!is.na(pre.y))]
  n_post <- dt_did[, sum(!is.na(post.y))]

  if(n_pre == 0 || n_post == 0){
    warning("No observations in pre or post period; skipping this 2x2 DiD")
    return(list(att = NA, inf_func = rep(0, oldn), cache = NULL))
  }

  # check for enough treated and control observations in each period
  any_zero <- dt_did[, sum(D == 0 & inpre)==0] | dt_did[, sum(D == 0 & inpost)==0] | dt_did[, sum(D == 1 & inpre)==0] | dt_did[, sum(D == 1 & inpost)==0]
  if(any_zero){
    stop("Not enough treated or control observations in pre or post period")
  }

  if(is.matrix(covvars)){
    ipw <- p$control_type %in% c("ipw", "dr") 
    or <- p$control_type %in% c("reg", "dr")
    covvars <- covvars[data_pos,] 
  } else {
    ipw <- FALSE
    or <- FALSE
  }
  
  # ipw --------
  
  if(ipw){
    
    #no caching since composition changes by period
    
    #estimate the logit
    prop_score_est <- suppressWarnings(parglm::parglm.fit(covvars, dt_did[, D],
                                                  family = stats::binomial(),
                                                  weights = dt_did[, weights*(inpre+inpost)*n/(n_pre+n_post)], #when seen in both pre and post have double weight
                                                  control = parglm::parglm.control(nthreads = ifelse(p$parallel, 1, getDTthreads())),
                                                  intercept = FALSE)) #*(inpre+inpost)
    class(prop_score_est) <- "glm" #trick the vcov function to think that this is a glm object to dispatch the write method
    #const is implicitly put into the ipw formula, need to incorporate it manually
    
    #for the influence, will be cached
    hess <- stats::vcov(prop_score_est) * n #for the influence function
    
    logit_coef <-  prop_score_est$coefficients 
    prop_score_fit <- fitted(prop_score_est)
    if(max(prop_score_fit) >= 1-1e-10){warning(paste0("extreme propensity score: ", max(prop_score_fit), ", support overlap is likely to be violated"))}
    prop_score_fit <- pmin(1-1e-10, prop_score_fit) #for the ipw
    
    #get the results into the main did dt
    dt_did[, ps := prop_score_fit]
    dt_did[, treat_ipw_weight := weights*D]
    dt_did[, cont_ipw_weight := weights*ps*(1-D)/(1-ps)]
    if(max(dt_did[, cont_ipw_weight]) > 100){warning("extreme IPW weights detected (max: ", round(max(dt_did[, cont_ipw_weight]), 2), "), estimates may be unstable")}
    
  } else {
    
    prop_score_fit <- rep(1,n)
    logit_coef <- NA
    hess <- NA
    dt_did[, treat_ipw_weight := weights*D]
    dt_did[, cont_ipw_weight := weights*(1-D)]
    
  }
  
  # or --------
  
  if(or){

    control_bool_post <- dt_did[, D==0 & inpost] #control group and have obs in post period
    control_bool_pre <- dt_did[, D==0 & inpre]

    # ensure sufficient observations for outcome regression
    if(sum(control_bool_post) <= ncol(covvars) || sum(control_bool_pre) <= ncol(covvars)){
      stop("Not enough control observations to estimate outcome regression")
    }
    reg_coef_post <- stats::coef(stats::lm.wfit(x = covvars[control_bool_post,], y = dt_did[control_bool_post,post.y],
                                                w = dt_did[control_bool_post,weights]))

    reg_coef_pre <- stats::coef(stats::lm.wfit(x = covvars[control_bool_pre,], y = dt_did[control_bool_pre,pre.y],
                                               w = dt_did[control_bool_pre,weights]))

    if(anyNA(reg_coef_post) || anyNA(reg_coef_pre)){
      stop("some outcome regression resulted in NA coefficients, likely cause by perfect colinearity")
    }

    #the control function from outcome regression
    dt_did[, or_delta_post := as.vector(tcrossprod(reg_coef_post, covvars))]
    dt_did[, or_delta_pre := as.vector(tcrossprod(reg_coef_pre, covvars))]
    
  } else {
    dt_did[, or_delta_post := 0]
    dt_did[, or_delta_pre := 0]
  }
  
  #did --------
  
  #mean weight
  mean_wcpo <-  dt_did[,sum(cont_ipw_weight*inpost)/n_post]
  mean_wtpo <-  dt_did[,sum(treat_ipw_weight*inpost)/n_post]
  mean_wcpr <-  dt_did[,sum(cont_ipw_weight*inpre)/n_pre]
  mean_wtpr <-  dt_did[,sum(treat_ipw_weight*inpre)/n_pre]
  
  #delta y is needed for PR
  dt_did[, att_treat_post := treat_ipw_weight*(post.y-or_delta_post)/mean_wtpo] #minus the OR adjust
  dt_did[, att_cont_post :=  cont_ipw_weight*(post.y-or_delta_post)/mean_wcpo]
  dt_did[, att_treat_pre := treat_ipw_weight*(pre.y-or_delta_pre)/mean_wtpr] #minus the OR adjust
  dt_did[, att_cont_pre := cont_ipw_weight*(pre.y-or_delta_pre)/mean_wcpr]
  
  weighted_treat_post <- dt_did[,mean(att_treat_post, na.rm = TRUE)]
  weighted_cont_post <- dt_did[,mean(att_cont_post, na.rm = TRUE)]
  weighted_treat_pre <- dt_did[,mean(att_treat_pre, na.rm = TRUE)]
  weighted_cont_pre <- dt_did[,mean(att_cont_pre, na.rm = TRUE)]
  
  att <- (weighted_treat_post - weighted_treat_pre) - (weighted_cont_post - weighted_cont_pre)
  
  # influence --------
  
  # influence from ipw
  if(ipw){
    
    # a bit unsure about this part
    M2_post <- colSums(dt_did[, inpost*cont_ipw_weight*(post.y-weighted_cont_post-or_delta_post)/n] * covvars, na.rm = TRUE) / mean_wcpo
    M2_pre <- colSums(dt_did[, inpre*cont_ipw_weight*(pre.y-weighted_cont_pre-or_delta_pre)/n] * covvars, na.rm = TRUE) / mean_wcpr
    
    score_ps <- dt_did[, weights*(inpre+inpost)*n/(n_pre+n_post)*(D-ps)] * covvars#weight is doubled for observed in both post and pre
    asym_linear_ps <- score_ps %*% hess 
    
    #ipw for control
    inf_cont_ipw_post <- asym_linear_ps %*% M2_post 
    inf_cont_ipw_pre  <- asym_linear_ps %*% M2_pre
    
    
  } else {
    inf_cont_ipw_post <- 0
    inf_cont_ipw_pre <- 0
  }
  
  
  if(or){

    M1_post <- colSums(dt_did[, inpost*treat_ipw_weight/n] * covvars, na.rm = TRUE) / mean_wtpo
    M1_pre <- colSums(dt_did[, inpre*treat_ipw_weight/n] * covvars, na.rm = TRUE) / mean_wtpr
    M3_post <- colSums(dt_did[, inpost*cont_ipw_weight/n] * covvars, na.rm = TRUE) / mean_wcpo
    M3_pre <- colSums(dt_did[, inpre*cont_ipw_weight/n] * covvars, na.rm = TRUE) / mean_wcpr

    or_x_post <- dt_did[, inpost*weights*(1-D)] * covvars
    or_x_pre <- dt_did[, inpre*weights*(1-D)] * covvars
    or_ex_post <- dt_did[, inpost*weights*(1-D)*(post.y - or_delta_post)] * covvars
    or_ex_pre <- dt_did[, inpre*weights*(1-D)*(pre.y - or_delta_pre)] * covvars
    XpX_post <- crossprod(or_x_post, covvars)/n_post
    XpX_pre <- crossprod(or_x_pre, covvars)/n_pre

    #calculate alrw = eX (XpX)^-1 by solve XpX*alrw = ex, much faster since avoided inv
    asym_linear_or_post <- t(solve(XpX_post, t(or_ex_post)))
    asym_linear_or_pre <- t(solve(XpX_pre, t(or_ex_pre)))

    #or for treat
    inf_treat_or_post <- -asym_linear_or_post %*% M1_post #a negative sign here, since or_delta is subtracted from the att, THE PROBLEM
    inf_treat_or_pre <- -asym_linear_or_pre %*% M1_pre

    #or for control
    inf_cont_or_post <- -asym_linear_or_post %*% M3_post
    inf_cont_or_pre <- -asym_linear_or_pre %*% M3_pre
    
  } else {
    inf_treat_or_post <- 0
    inf_treat_or_pre <- 0
    inf_cont_or_post <- 0
    inf_cont_or_pre <- 0
  }
  
  # influence from did
  inf_cont_did_post <- dt_did[, att_cont_post - cont_ipw_weight*inpost*weighted_cont_post/mean_wcpo]
  inf_treat_did_post <-  dt_did[, att_treat_post - treat_ipw_weight*inpost*weighted_treat_post/mean_wtpo]
  inf_cont_did_pre <- dt_did[, att_cont_pre - cont_ipw_weight*inpre*weighted_cont_pre/mean_wcpr]
  inf_treat_did_pre <-  dt_did[, att_treat_pre -  treat_ipw_weight*inpre*weighted_treat_pre/mean_wtpr]

  # small-group inflation, see estimate_did_bp: each group-period mean deflates
  # the plug-in variance by (m-1)/m for m effective units. a group-period of one
  # effective unit has a zero residual, so the cell must be skipped
  ess_all <- sapply(list(dt_did[, treat_ipw_weight*inpost], dt_did[, cont_ipw_weight*inpost],
                         dt_did[, treat_ipw_weight*inpre], dt_did[, cont_ipw_weight*inpre]),
                    function(w) sum(w)^2/sum(w^2))
  if(any(!is.finite(ess_all)) || any(ess_all < 2)){
    stop("a group-period has fewer than 2 effective units, the variance is not estimable")
  }
  inf_treat_did_post <- inf_treat_did_post * sqrt(ess_all[1]/(ess_all[1]-1))
  inf_cont_did_post <- inf_cont_did_post * sqrt(ess_all[2]/(ess_all[2]-1))
  inf_treat_did_pre <- inf_treat_did_pre * sqrt(ess_all[3]/(ess_all[3]-1))
  inf_cont_did_pre <- inf_cont_did_pre * sqrt(ess_all[4]/(ess_all[4]-1))
  
  #fill zero to avoid NA from addition
  inf_cont_did_post[is.na(inf_cont_did_post)] <- 0
  inf_treat_did_post[is.na(inf_treat_did_post)] <- 0
  inf_cont_did_pre[is.na(inf_cont_did_pre)] <- 0
  inf_treat_did_pre[is.na(inf_treat_did_pre)] <- 0
  
  #get overall influence function
  inf_cont_post <- inf_cont_did_post+inf_cont_ipw_post+inf_cont_or_post
  inf_treat_post <- inf_treat_did_post+inf_treat_or_post
  inf_cont_pre <- inf_cont_did_pre+inf_cont_ipw_pre+inf_cont_or_pre
  inf_treat_pre <- inf_treat_did_pre+inf_treat_or_pre
  
  #post process
  inf_func_no_na_post <- (inf_treat_post - inf_cont_post) * oldn / n_post #adjust the value such that mean over the whole id size give the right result
  inf_func_no_na_post[is.na(inf_func_no_na_post)] <- 0 #fill 0 for NA part (no influce if not in this gt)
  
  inf_func_no_na_pre <- (inf_treat_pre - inf_cont_pre) * oldn / n_pre #adjust the value such that mean over the whole id size give the right result
  inf_func_no_na_pre[is.na(inf_func_no_na_pre)] <- 0
  
  inf_func <- rep(0, oldn) #the default needs to be 0 for the matrix multiplication
  inf_func[data_pos] <- inf_func_no_na_post - inf_func_no_na_pre

  return(list(att = att, inf_func = inf_func, cache = list(ps = prop_score_fit, hess = hess))) #for next outcome
}



estimate_gtatt <- function(aux, p){
  caches <- list()
  outcome_results <- list()
  # the strata path shares the units, the cohorts, and the strata across outcomes
  sx <- if(p$control_type == "strata") get_strata_setup(aux, p) else NULL
  for(outcol in p$outcomevar){
    y <- aux$outcomes_list[[outcol]]
    if(!is.null(sx)){
      out_result <- list(est = estimate_gtatt_outcome_strata(y, sx, aux, p), caches = caches)
    } else {
      out_result <- estimate_gtatt_outcome(y, aux, p, caches)
    }
    out_result$est$outname <- outcol
    outcome_results[[outcol]] <- out_result$est
    caches <- out_result$caches
  }
  return(outcome_results)
}

#' gtatt for each outcome.
#' @noRd
estimate_gtatt_outcome <- function(y, aux, p, caches) {
    
    treated_cohort <- aux$cohorts[!is.infinite(ming(aux$cohorts))] #otherwise would try to calculate the pre-period of nevertreated in varying base period lol
    gt_all <- expand.grid(g = treated_cohort, t = aux$time_periods, stringsAsFactors = FALSE) |> transpose() |> as.list() #first loop t then g
    
    #main estimation 
    if(!p$parallel){
      gt_results <- lapply(gt_all, estimate_gtatt_outcome_gt, y, aux, p, caches)
    } else {
      gt_results <- mclapply(gt_all, estimate_gtatt_outcome_gt, y, aux, p, caches)
    }
    
    #post process
    gt_results <- gt_results[which(!sapply(gt_results, is.null))] #remove the ones with no valid didsetup

    # cells skipped for a too-small group are reported once, not one warning per cell
    ess_skip <- vapply(gt_results, function(x) isTRUE(x$skip_ess), logical(1))
    if(any(ess_skip)){
      warning(sum(ess_skip), " group-time(s) skipped: a group has fewer than 2 effective units, so the variance is not estimable")
      gt_results <- gt_results[!ess_skip]
    }
    if(length(gt_results) == 0){stop("no valid group-times att to compute")}
    
    gt <- lapply(gt_results, function(x) {x$gt}) |> as.data.table() |> transpose()
    names(gt) <- c("G", "time")
    gt[, time := as.integer(time)]
    
    gt_att <- lapply(gt_results, function(x) {x$result$att})
    gt_inf_func <- lapply(gt_results, function(x) {x$result$inf_func})
    caches <- lapply(gt_results, function(x) {x$result$cache})
    
    gt_names <- gt[,paste0(G,".",time)]
    names(gt_att) <- gt_names
    names(gt_inf_func) <- gt_names
    names(caches) <- gt_names
    
    gt_inf_func <- do.call(cbind, gt_inf_func)
    gt_att <- do.call(cbind, gt_att) |> t()

  return(list(est = list(gt = gt, att = gt_att, inf_func = gt_inf_func), caches = caches))    
}

#' gtatt for each outcome, each gt.
#' @noRd
estimate_gtatt_outcome_gt <- function(gt, y, aux, p, caches){
  
  g <- gt[1]
  t <- as.numeric(gt[2])
  
  # skip g-t outside requested event-time range
  event_time <- t - ming(g)
  if (!is.na(p$exper$only_est_min) && event_time < p$exper$only_est_min) return(NULL)
  if (!is.na(p$exper$only_est_max) && event_time > p$exper$only_est_max) return(NULL)

  #find base time
  gt_name <- paste0(g,".",t)
  base_period <- get_base_period(g,t,p)
  if(t == base_period || #no treatment effect for the base period
     !base_period %in% aux$time_periods){ #base period out of bounds
    return(NULL)
  } 
  #find treatment and control group
  did_setup <- get_did_setup(g,t, base_period, aux, p)
  valid_tc_groups <- any(did_setup == 1) && any(did_setup == 0) #if takes up too much time, consider use collapse anyv, but right now quite ok
  if(!isTRUE(valid_tc_groups)){return(NULL)} #no treatment group or control group #isTRUE for na as false
  
  #covariates matrix
  covvars <- get_covvars(base_period, t, aux, p)
  
  #the 2x2 dataset
  cohort_did <- data.table(did_setup, y[[t]], y[[base_period]], aux$weights)
  names(cohort_did) <- c("D", "post.y", "pre.y", "weights")

  # skip if no valid observation in either period when allowing for
  # unbalanced panels
  if(sum(!is.na(cohort_did$pre.y)) == 0 || sum(!is.na(cohort_did$post.y)) == 0){
    return(NULL)
  }

  # estimate --------------------
  result <- tryCatch(estimate_did(dt_did = cohort_did, covvars, p, caches[[gt_name]]),
                     error = function(e){
                       # small-group skips are counted and reported once by the caller
                       if(grepl("fewer than 2 effective units", e$message, fixed = TRUE)){
                         return("skip_ess")
                       }
                       warning("Skipping group-time ", g, "-", t,
                               ": ", e$message)
                       return(NULL)
                     })
  if(is.null(result)){return(NULL)}
  if(identical(result, "skip_ess")){return(list(gt = gt, skip_ess = TRUE))}
  return(list(gt = gt, result = result))
  
}


get_base_period <- function(g,t,p){
  g <- ming(g) #for two period
  if(p$base_period == "universal"){
    base_period <- g-1-p$anticipation
  } else {
    base_period <- ifelse(t>=g, g-1-p$anticipation, t-1)
  }
  return(base_period)
}

get_did_setup <- function(g, t, base_period, aux, p){

  range <- get_control_range(ming(g), t, base_period, aux, p)
  min_control_cohort <- range$min
  max_control_cohort <- range$max
  
  #select the control and treated cohorts
  did_setup <- rep(NA, aux$id_size)
  if(allNA(p$cohortvar2) || p$anticipation == p$anticipation2){
    # one horizon for every event, so the cohorts in range are contiguous after the sort
    control_pos <- get_control_pos(aux, min_control_cohort, max_control_cohort)
  } else {
    # each event has its own horizon, so screen the cohorts one by one
    control_pos <- get_control_pos_event(aux, t, base_period, max_control_cohort, p)
  }
  did_setup[control_pos] <- 0
  #treated cannot be controls, assign treated after control to overwrite
  did_setup[get_treat_pos(aux, g)] <- 1
  
  if(!is.na(p$exper$filtervar)){
    did_setup[!aux$filters[[base_period]]] <- NA #only use units with filter == TRUE at base period
   
  }
  if(!is.na(p$exper$filtervar_post)){
    did_setup[!aux$filters[[t]]] <- NA #only use units with filter == TRUE at target period
  }
  
  if(length(did_setup) != aux$id_size){stop("internal bug: something wrong with did setup (again?)")}
  
  return(did_setup)
}

#' The range of the first event of the control cohorts.
#'
#' A cohort is a control of the cell if its first event lies in
#' `[min, max]`. The 2x2 path and the strata path both read the range. The
#' arguments can be vectors, one element per cell.
#'
#' @param g_first the first event of the treated cohort.
#' @param t,base_period the two periods of the 2x2.
#' @return a list: `min` and `max`.
#' @noRd
get_control_range <- function(g_first, t, base_period, aux, p){
  min_control_cohort <- if(p$control_option == "never") rep(Inf, length(t)) else pmax(t, base_period)+p$anticipation+1
  max_control_cohort <- rep(if(p$control_option == "notyet") aux$max_treated_first else Inf,
                            length(t))
  if(!is.na(p$exper$max_control_cohort_diff)){
    max_control_cohort <- pmin(g_first+p$exper$max_control_cohort_diff, max_control_cohort)
  }
  return(list(min = min_control_cohort, max = max_control_cohort))
}

get_control_pos <- function(aux, start_cohort, end_cohort = start_cohort){
  size <- aux$cohort_sizes[["cohort_size"]]
  start <- sum(size[aux$cohort_first < start_cohort])+1
  end <- sum(size[aux$cohort_first <= end_cohort])
  
  # Validate sequence parameters
  if(start > end || start <= 0 || end <= 0){
    return(c())  # Return empty vector when no valid control cohorts
  }
  return(start:end)
}

#' Control positions when the events have different anticipation horizons.
#'
#' A cohort is a valid not-yet-treated control only if every event is further
#' away than the horizon of that event. The first event uses `anticipation`, the
#' confounding events use `anticipation2`. The cohorts in range are not
#' contiguous after the sort, so screen them one by one.
#'
#' @param aux the aux data: the cohort dates and the end of each cohort block.
#' @param t,base_period the two periods of the 2x2.
#' @param max_control_cohort the not-yet-treated upper bound.
#' @return the positions of the control units in the unit array.
#' @noRd
get_control_pos_event <- function(aux, t, base_period, max_control_cohort, p){
  last <- max(t, base_period)

  if(p$control_option == "never"){
    keep <- is.infinite(aux$cohort_first)
  } else {
    keep <- aux$cohort_dates[, 1] > last + p$anticipation
    M <- 1L + length(p$cohortvar2)
    for(d in 2:M){
      keep <- keep & (aux$cohort_dates[, d] > last + p$anticipation2)
    }
  }
  keep <- keep & (aux$cohort_first <= max_control_cohort)
  if(!any(keep)){return(c())}

  # each cohort is one contiguous block of the unit array
  end <- aux$cohort_end
  start <- end - aux$cohort_sizes[["cohort_size"]] + 1
  return(unlist(lapply(which(keep), function(i) start[i]:end[i])))
}

get_treat_pos <- function(aux, treat_cohort){ #need to separate for double did to match exact g-g-t
  index <- which(aux$cohort_G == treat_cohort)
  if(length(index) == 0){
    stop("Cohort ", treat_cohort, " not found in cohort_sizes")
  }
  end <- aux$cohort_end[index]
  start <- end - aux$cohort_sizes[["cohort_size"]][index] + 1
  
  # Validate sequence parameters
  if(start > end || start <= 0 || end <= 0){
    return(c())  # Return empty vector when no valid treat positions
  }
  return(start:end)
}

get_covvars <- function(base_period, t, aux, p){
  
  if(allNA(p$covariatesvar) && allNA(p$varycovariatesvar)){return(NA)}
  covvars <- data.table()
  
  #add time-varying covariates
  if(!allNA(p$varycovariatesvar)){
    
    precov <- aux$varycovariates[[base_period]]
    names(precov) <- paste0("pre_", names(precov))
    postcov <- aux$varycovariates[[t]]-aux$varycovariates[[base_period]]
    names(postcov) <- paste0("post_", names(aux$varycovariates[[t]]))
    covvars <- cbind(covvars, cbind(precov, postcov))
  }
  
  #add time-invariant covariates
  if(!allNA(p$covariatesvar)){
    covvars <- cbind(aux$covariates, covvars)
  }
  
  #add constant
  covvars <- as.matrix(cbind(const = -1, covvars))
  return(covvars)
}

#' Fast Staggered DID Estimation
#'
#' Performs Difference-in-Differences (DID) estimation.
#'
#' @param data data.table, the dataset.
#' @param timevar character, name of the time variable.
#' @param cohortvar character, name of the cohort (group) variable.
#' @param unitvar character, name of the unit (id) variable.
#' @param outcomevar character vector, name(s) of the outcome variable(s).
#' @param control_option character, control units used for the DiD estimates, options are "both", "never", or "notyet".
#' @param result_type character, type of result to return, options are "group_time", "time", "group", "simple", "dynamic" (time since event), "group_group_time", "dynamic_stagger", or "dynamic_event" (the average effect of every event at each event time, for `effect_fit = "ordered"`).
#' @param balanced_event_time number, max event time to balance the cohort composition.
#' @param control_type character, estimator for controlling for covariates, options are "ipw" (inverse probability weighting), "reg" (outcome regression), "dr" (doubly-robust), or "strata" (the DiD within each value of `covariatesvar`, averaged with the shares of the treated cohort; it equals "reg" with one dummy for each value, and it computes every cell from the means by cohort, value, and period, so it stores no influence function per cell and serves a large panel with many cohorts. Use [combine_cells()] for a target with its own weights).
#' @param allow_unbalance_panel logical, allow unbalance panel as input or coerce dataset into one.
#' @param boot logical, whether to use bootstrap standard error.
#' @param biters number, bootstrap iterations. Default is 1000.
#' @param cband logical, whether to use uniform confidence band or point-wise.
#' @param alpha number, the significance level. Default is 0.05.
#' @param weightvar character, name of the weight variable.
#' @param clustervar character, name of the cluster variable.
#' @param covariatesvar character vector, names of time-invariant covariate variables.
#' @param varycovariatesvar character vector, names of time-varying covariate variables.
#' @param copy logical, whether to copy the dataset.
#' @param validate logical, whether to validate the dataset.
#' @param anticipation number, periods with anticipation.
#' @param anticipation2 number, periods with anticipation for the second event.
#' @param exper list, arguments for experimental features. Supported options:
#'   \describe{
#'     \item{`only_est_min`}{numeric scalar, minimum event time to estimate (`result_type == "dynamic"` only, not compatible with double DiD).}
#'     \item{`only_est_max`}{numeric scalar, maximum event time to estimate (`result_type == "dynamic"` only, not compatible with double DiD).}
#'     \item{`filtervar`}{character, name of a logical column; only units with TRUE at the base period are used.}
#'     \item{`filtervar_post`}{character, name of a logical column; only units with TRUE at the post period are used.}
#'     \item{`only_balance_2by2`}{logical, keep only units observed in both periods of each 2x2 DiD.}
#'     \item{`aggregate_scheme`}{character, a custom aggregation expression evaluated as `group_time[, target := <expr>]`.}
#'     \item{`max_control_cohort_diff`}{numeric, maximum cohort difference between treated and control groups.}
#'     \item{`effect_tol`}{numeric, the relative tolerance of the rank and estimability checks of an effect model. Default is 1e-7.}
#'     \item{`overid_by`}{character, an expression on the row of the last active event of each fit cell (for example `event`, `e`, `t`, `G1`), evaluated as `rows[, <expr>]`. It gives the bins of the over-identification test of an effect model. The test asks whether the weighted mean residual of each bin is zero. A bin that the columns of the model span adds no restriction. Default is `"paste(event, e)"`.}
#'     \item{`fixed_target`}{logical, for a summary of the second stage that needs a cohort with no comparison. With `FALSE`, the default, the summary is the average over the cohorts that have a comparison, and a warning names the cohorts that it leaves out. With `TRUE`, the summary keeps its cohorts and is `NA`.}
#'     \item{`event_level`}{numeric vector, for a multi-valued treatment with `effect_fit = "ordered"` or `"state"`. Each cohort column is one event "switch to this level", and `event_level` gives that level, first for `cohortvar`, then for each column of `cohortvar2`. Every unit starts at level 0. The k-th switch of a unit is its k-th date, so the cohort columns need no order. A path that visits a level twice needs one column per visit. It needs `result_type = "dynamic_event"` or an `aggregate_scheme`, which can use `level` and `level_prev`.}
#'   }
#' @param base_period character, type of base period in pre-preiods, options are "universal", or "varying".
#' @param full logical, whether to return the full result (influence function, call, weighting scheme, etc,.).
#' @param parallel logical, whether to use parallization on unix system.
#' @param cohortvar2 character or character vector, name(s) of the confounding event cohort variable(s). For M>2 events, provide a vector of length M-1 (e.g., `c("G2", "G3")` for M=3 events).
#' @param event_specific logical, whether to recover target treatment effect or use combined effect.
#' @param double_control_option character, control units used for the double DiD, options are "both", "never", or "notyet". "notyet" keeps a control cohort only if every confounding event is finite and later than the period, so the control must be confounded eventually by all of them. With M >= 3 events this can leave very few control cohorts, and "both" is the recommended option.
#' @param add_base_period logical, whether to add a placeholder base period in dynamic results.
#' @param effect_model the second-stage model of the treatment effects, for multiple events. `"parallel"` (the default) is the parallel treatment effects estimator. `"unrestricted"` reports the clean cells only. A one-sided formula models one component of the cell as a linear function of the cell features, see Details.
#' @param effect_fit character, how a formula is fit. `"separate"` models one block (the target effect, or the confounding bundle) and leaves the other unmodeled, so the fit set is that block's clean cells; both orders are tried. `"joint"` models the sequential marginal effect of every event, in the order of the cohort columns, and fits on every cell; the cell is the sum of the marginal effects of its active events, so no additivity is assumed. `"ordered"` is the same fit for the k-th occurrence of one event kind, and checks that the cohort dates increase. `"state"` models the cell as a function of its state (the number of active events `nact`, its parity `status`, and the time since the last event `e`), and reports the marginal effect of event k as the state after k events minus the state after k-1 events; the dates must increase.
#'
#' @import data.table stringr dreamerr ggplot2
#' @importFrom stats quantile vcov sd binomial fitted qnorm rnorm as.formula weighted.mean model.frame model.matrix na.pass pchisq setNames
#' @importFrom parglm parglm.fit parglm.control
#' @importFrom collapse allNA fnrow whichNA fnunique fsum na_insert
#' @importFrom parallel mclapply
#' @importFrom BMisc multiplier_bootstrap
#' @importFrom utils head
#' @importFrom Matrix sparseMatrix
#' @return A data.table containing the estimated treatment effects and standard errors or a list of all results when `full == TRUE`.
#' @export
#'
#' @details
#' `balanced_event_time`, `add_base_period`, and the `exper` options `only_est_min`/`only_est_max` are only meaningful when `result_type == "dynamic"`.
#'
#' `result_type` as `"group_group_time"` and `"dynamic_stagger"` are only meaningful when using double DiD (`cohortvar2` is set).
#'
#' `cohortvar2` accepts a character vector of length M-1 to support M>2 treatment events.
#'
#' `biters` and `clustervar` are only used when `boot == TRUE`.
#'
#' **Effect models.** With multiple events, a first-stage cell (cohort vector, period) identifies the combined effect of every active event. The second stage recovers the effect of event 1. An `effect_model` formula states a linear model for one component of the cell, fit by weighted least squares on the cells where that component is observed alone, and imputed into the other cells. A cell is reported only when it is estimable: its regressor row lies in the row space of the fit design. The formula can use these cell features:
#'   \describe{
#'     \item{`gvec`}{the cohort vector, as the string `"g1-g2-...-gM"`}
#'     \item{`t`}{the period}
#'     \item{`G1`, ..., `GM`, `e1`, ..., `eM`}{the date and the event time of each event}
#'     \item{`event`}{the modeled event: 1 for the target, d for confounding event d in the separate fit, k in the stacked fits}
#'     \item{`gown`}{the date of the modeled event}
#'     \item{`gactive`}{the dates of the modeled events that are active at `t`}
#'     \item{`ghist`}{the cohort vector truncated at the modeled event}
#'     \item{`e`}{the event time of the modeled event}
#'     \item{`level`, `level_prev`}{in the ordered and the state fit: the level of the treatment after the modeled switch and before it. Without `event_level` the level is the parity of the switch, the status of an on-and-off treatment}
#'     \item{`nact`, `status`}{in the state fit: the number of active events, and the status (1 when the level is not zero, the "on" state of an on-and-off treatment)}
#'   }
#' The model `~ factor(gvec) + factor(gactive):factor(t)` is the parallel treatment effects assumption of `"parallel"`, fit on every clean cell at once. `~ factor(gvec) + poly(e, 2)` is a quadratic profile in event time with a cohort level. With `effect_fit = "separate"`, the target component is modeled for cohorts treated before they are confounded, and the confounding component for cohorts confounded before they are treated, as the sum of one row per active confounding event, so use `~ 0 + factor(gvec):factor(event) + factor(event):factor(gown):factor(t)` for one level and one trend per event; the reported effect is the pure effect in the first case and the interacted effect in the second. With `effect_fit = "joint"` or `"ordered"`, each event block models the marginal effect of that event given the events before it, the design row of a cell is the sum over its active events, and a formula can share parameters across events, for example `~ 0 + factor(gvec):factor(event) + factor(e)`. Use `~ 0 + ...` in a stacked fit, because an intercept counts once per active event. An on-and-off treatment is the ordered case with alternating switches: `effect_fit = "state"` with `~ 0 + factor(status):factor(e)` gives one profile in time since the switch for the on state and one for the off state, and the reported effect of switch k is the change of state that it causes. `result_type = "dynamic_event"` averages the effect of every event at each event time, with cohort-size weights. The weights of the fit are treated as fixed in the influence function. In a stacked fit (`effect_fit = "state"` or `"ordered"`), the influence of the cohort shares in the aggregation is taken from the fitted cells, so the standard error assumes the model: under a cohort-level misspecification the point estimate stays unbiased when the columns of the model span the indicator of the fit cells (the fit is then a weighted projection), but the standard error can understate. `double_control_option` and `control_option = "notyet"` do not restrict the fit set of a formula. With `full = TRUE`, `effect_diag` returns the weight of every first-stage cell in every reported cell, the estimability of every candidate cell, the fit residuals, and an over-identification test on the bins of `exper$overid_by`. The weights are an object of class `fastdid_effect_weight`, and `as.matrix()` gives the dense matrix.
#'
#' @examples
#' # simulated data
#' simdt <- sim_did(1e+02, 10, cov = "cont", second_cov = TRUE, second_outcome = TRUE, seed = 1)
#' dt <- simdt$dt
#'
#' # basic call
#' result <- fastdid(
#'   data = dt, timevar = "time", cohortvar = "G",
#'   unitvar = "unit", outcomevar = "y",
#'   result_type = "group_time"
#' )
#'
#' @keywords difference-in-differences fast computation panel data estimation did
fastdid <- function(data,
                    timevar, cohortvar, unitvar, outcomevar,
                    control_option = "both", result_type = "group_time", balanced_event_time = NA,
                    control_type = "ipw", allow_unbalance_panel = FALSE, boot = FALSE, biters = 1000, cband = FALSE, alpha = 0.05,
                    weightvar = NA, clustervar = NA, covariatesvar = NA, varycovariatesvar = NA,
                    copy = TRUE, validate = TRUE,
                    anticipation = 0, anticipation2 = 0, base_period = "universal",
                    exper = NULL, full = FALSE, parallel = FALSE,
                    cohortvar2 = NA, event_specific = TRUE, double_control_option = "both", add_base_period = FALSE,
                    effect_model = "parallel", effect_fit = "separate") {
  # preprocess --------------------------------------------------------

  if (!is.data.table(data)) {
    warning("coercing input into a data.table.")
    data <- as.data.table(data)
  }
  if (copy) {
    dt <- copy(data)
  } else {
    dt <- data
  }

  # the presets are matched here, so that the rest of the code reads one value
  if (is.character(effect_model)) {
    effect_model <- match.arg(effect_model, c("parallel", "unrestricted"))
  }
  effect_kind <- if (is.character(effect_model)) effect_model else "formula"

  # validate arguments
  p <- as.list(environment()) # collect everything besides data
  p$data <- NULL
  p$dt <- NULL

  p$exper <- get_exper_default(p$exper, exper_arg_names())
  class(p) <- "locked" # no more changes!
  validate_argument(dt, p)

  # change name for main columns
  setnames(dt, c(timevar, cohortvar, unitvar), c("time", "G", "unit"))
  if (!allNA(p$cohortvar2)) {
    new_names <- paste0("G", seq(2L, 1L + length(p$cohortvar2)))
    setnames(dt, p$cohortvar2, new_names)
  }

  # validate and throw away not legal data
  dt <- validate_dt(dt, p)

  # make dt conform to the WLOG assumptions of fastdid
  coerce_result <- coerce_dt(dt, p) # also changed dt

  # get auxiliary data
  aux <- get_auxdata(coerce_result$dt, p)

  # main estimation  -------------------------------------------------

  gt_result_list <- estimate_gtatt(aux, p)
  fs_list <- lapply(gt_result_list, new_first_stage, aux, p, coerce_result$t)
  names(fs_list) <- vapply(gt_result_list, \(x) x$outname, character(1))
  agg_result <- aggregate_gt(fs_list, p)

  # post process -------------------------------------------

  # convert "targets" back to meaningful parameters
  est_results <- convert_targets(agg_result$est, p, coerce_result$t)

  if (!p$full) {
    return(est_results)
  } else {
    full_result <- list(
      call = p,
      estimate = est_results,
      gt_estimate = gt_result_list,
      first_stage = fs_list,
      agg_inf_func = agg_result$inf_func,
      agg_weight_matrix = agg_result$agg_weight_matrix,
      es_weight_matrix = agg_result$es_weight_matrix,
      effect_diag = agg_result$effect_diag,
      time_info = coerce_result$t
    )
    class(full_result) <- c("fastdid_result", class(full_result))
    return(full_result)
  }
}

# the first stage ----------------------------------------------------------------

#' Build the first stage of one outcome from the cells of `estimate_gtatt()`.
#'
#' The first stage is the only input of the second stage and the aggregation:
#' the cell table, the cell estimates, the cohort shares, and the uncertainty
#' of the estimates. The uncertainty is one of four classes:
#' - `unit_inf`: the influence functions of the units, one column per cell
#' - `strata_inf`: the strata path, which forms the influence function of a
#'   combination from the means (`strata.R`)
#' - `strata_vcov`: the strata path with a factor of the group moments in
#'   place of the units (`first_stage()`)
#' - a matrix: the covariance of the estimates (`as_first_stage()`)
#'
#' @param gt_result the first-stage result of one outcome: `gt`, `att`, `inf_func`.
#' @param t the time information of `coerce_dt()`.
#' @return a `fastdid_first_stage` object.
#' @noRd
new_first_stage <- function(gt_result, aux, p, t) {
  cells <- get_cell_table(gt_result, aux, p)
  cohorts <- aux$cohort_sizes[, G]
  shares <- data.table(w = aux$weights / sum(aux$weights), G = aux$dt_inv[, G])
  shares <- shares[, .(pg = sum(w)), by = "G"]
  unc <- gt_result$inf_func
  if (!inherits(unc, "strata_inf")) {
    unc <- structure(list(inf = unc, cohort = match(aux$dt_inv[, G], cohorts), w = aux$weights,
                          cluster = aux$cluster), class = "unit_inf")
  }
  evs <- c(p$cohortvar, if (!allNA(p$cohortvar2)) p$cohortvar2)
  xcols <- if (allNA(p$covariatesvar)) character(0) else p$covariatesvar
  # lab is the cohort label of fastdid, apart from the cohort columns of the data
  est <- data.table(kind = "cell", id = seq_len(nrow(cells)), lab = cells$G,
                    tt = as.integer(cells$time), estimate = as.vector(gt_result$att))
  if (inherits(unc, "strata_inf")) {
    # the means of each group: a cohort row r and a stratum x
    sx <- unc$sx
    n_k <- as.vector(sx$n_rs)
    means <- CJ(k = seq_len(sx$R * sx$S), tt = seq_len(ncol(unc$sum_y)))[n_k[k] > 0]
    means[, `:=`(kind = "mean", id = k, lab = cohorts[(k - 1L) %% sx$R + 1L],
                 estimate = unc$sum_y[cbind(k, tt)] / n_k[k])]
    if (length(xcols)) means <- cbind(means, sx$strata[(means$k - 1L) %/% sx$R + 1L])
    est <- rbind(est, means[, k := NULL], use.names = TRUE, fill = TRUE)
  }
  est <- cbind(est, data_keys(est$lab, est$tt, evs, p$timevar, t))
  fs <- list(cells = cells, att = gt_result$att, unc = unc, shares = shares, cohorts = cohorts,
             estimates = est, call = p, time_info = t, outname = gt_result$outname,
             cohortvar = evs, timevar = p$timevar, covariatesvar = xcols)
  return(structure(fs, class = "fastdid_first_stage"))
}

#' The cohort columns and the period on the scale of the data.
#' @noRd
data_keys <- function(G, tt, evs, timevar, t) {
  out <- data.table(tt = recover_time(rep_len(tt, length(G)), t))
  setnames(out, "tt", timevar)
  for (d in seq_along(evs)) set(out, j = evs[d], value = recover_time(gd(G, d), t))
  return(out)
}

#' The first stage of a fastdid result
#'
#' Returns the first stage of `fastdid(full = TRUE)`: the cells, their
#' uncertainty, and the cohort shares. `double_did()` runs the second stage
#' and the aggregation on it. On the strata path the first stage also holds
#' the means of the outcome by cohort, stratum, and period, and its
#' uncertainty is a factor of the moments within each group, so it holds no
#' unit data. On the other paths it holds the influence functions of the
#' units.
#'
#' @param result the output of `fastdid(full = TRUE)`.
#' @param outcome the outcome, a name or a position.
#' @return a `fastdid_first_stage` object. Its `estimates` table has `kind`
#'   ("cell" or "mean"), the cohort columns, the period column, the covariate
#'   columns (for a mean), and `estimate`.
#' @examples
#' dt <- sim_did(1e+03, 5, seed = 1)$dt
#' res <- fastdid(dt, "time", "G", "unit", "y", control_type = "strata", full = TRUE)
#' fs <- first_stage(res)
#' @export
first_stage <- function(result, outcome = 1) {
  check_arg(outcome, "integer scalar GE{1}")
  if (!inherits(result, "fastdid_result")) {
    stop("first_stage needs the output of fastdid(full = TRUE).")
  }
  fs <- result$first_stage[[outcome]]
  if (inherits(fs$unc, "strata_inf")) fs$unc <- strata_factor(fs$unc)
  return(fs)
}

#' A first stage from the cells of another estimator
#'
#' Builds a first stage from cell estimates and their uncertainty, so that
#' `double_did()` runs the second stage of fastdid on the cells of another
#' first-stage estimator. Give the uncertainty either as a covariance matrix
#' or as the influence functions of the units. Without the cohort of each
#' unit, the cohort shares are fixed in the standard errors.
#'
#' @param cells a data.table with the cohort columns, the period column, and
#'   `estimate`: one row per cell.
#' @param shares a data.table with the cohort columns and `share`: the share
#'   of each cohort in the population, for every cohort of `cells`.
#' @param cohortvar the names of the cohort columns: the event of interest
#'   first, then the confounding events.
#' @param timevar the name of the period column.
#' @param vcov the covariance matrix of the estimates, in the order of the
#'   rows of `cells`.
#' @param inf_func the influence functions of the units, one column per row
#'   of `cells`, with the convention `estimate - truth = mean(inf_func)`.
#' @param unit_cohort optional, with `inf_func`: a data.table with the cohort
#'   columns of each unit, in the order of the rows of `inf_func`. It gives
#'   the influence of the estimated shares.
#' @return a `fastdid_first_stage` object.
#' @export
as_first_stage <- function(cells, shares, cohortvar, timevar, vcov = NULL,
                           inf_func = NULL, unit_cohort = NULL) {
  check_arg(cells, shares, "data.frame")
  check_arg(cohortvar, "character vector no na")
  check_arg(timevar, "character scalar")
  check_arg(vcov, "NULL matrix")
  check_arg(inf_func, "NULL matrix")
  check_arg(unit_cohort, "NULL data.frame")
  if (is.null(vcov) == is.null(inf_func)) stop("give one of vcov and inf_func.")
  cells <- as.data.table(cells)
  shares <- as.data.table(shares)
  miss <- setdiff(c(cohortvar, timevar, "estimate"), names(cells))
  if (length(miss)) stop("cells needs the columns ", paste(miss, collapse = ", "), ".")
  miss <- setdiff(c(cohortvar, "share"), names(shares))
  if (length(miss)) stop("shares needs the columns ", paste(miss, collapse = ", "), ".")
  C <- nrow(cells)
  if (!is.null(vcov) && !all(dim(vcov) == C)) {
    stop("vcov must be a square matrix with one row per cell.")
  }
  if (!is.null(inf_func) && ncol(inf_func) != C) stop("inf_func must have one column per cell.")

  # the periods on the scale 1, 2, ... of coerce_dt()
  periods <- sort(unique(cells[[timevar]]))
  step <- if (length(periods) > 1) min(diff(periods)) else 1
  t <- list(time_offset = min(periods) - 1, time_step = step)
  norm <- function(x) (x - 1 - t$time_offset) / t$time_step + 1
  label <- function(x) {
    g <- lapply(cohortvar, \(v) norm(x[[v]]))
    if (length(g) == 1) return(g[[1]])
    return(do.call(paste, c(g, list(sep = "-"))))
  }

  M <- length(cohortvar)
  tab <- data.table(G = label(cells), time = as.integer(round(norm(cells[[timevar]]))),
                    pos = seq_len(C))
  for (d in seq_len(M)) set(tab, j = paste0("G", d), value = norm(cells[[cohortvar[d]]]))
  tab[, mg := Reduce(pmin, .SD), .SDcols = paste0("G", seq_len(M))]
  sh <- data.table(G = label(shares), pg = shares$share)
  if (!all(tab$G %in% sh$G)) stop("shares has no share for some cohorts of cells.")
  tab <- merge(tab, sh, by = "G", sort = FALSE)
  setorderv(tab, c("time", "mg", paste0("G", seq_len(M))))
  ord <- tab$pos
  att <- matrix(cells$estimate[ord], ncol = 1, dimnames = list(paste0(tab$G, ".", tab$time), NULL))

  cohorts <- sh$G
  if (!is.null(vcov)) {
    unc <- as.matrix(vcov)[ord, ord, drop = FALSE]
  } else {
    unit <- if (is.null(unit_cohort)) NULL else match(label(as.data.table(unit_cohort)), cohorts)
    if (anyNA(unit)) stop("unit_cohort names a cohort that is not in shares.")
    unc <- structure(list(inf = as.matrix(inf_func)[, ord, drop = FALSE], cohort = unit,
                          w = rep(1, nrow(inf_func)), cluster = NULL), class = "unit_inf")
  }
  p <- default_params(cohortvar, timevar)
  est <- data.table(kind = "cell", id = seq_len(C), lab = tab$G, tt = tab$time,
                    estimate = as.vector(att))
  est <- cbind(est, data_keys(est$lab, est$tt, cohortvar, timevar, t))
  fs <- list(cells = tab[, c("G", "time", "pg", "mg", paste0("G", seq_len(M))), with = FALSE],
             att = att, unc = unc, shares = sh, cohorts = cohorts, estimates = est, call = p,
             time_info = t, outname = "estimate", cohortvar = cohortvar, timevar = timevar,
             covariatesvar = character(0))
  return(structure(fs, class = "fastdid_first_stage"))
}

#' The dense covariance matrix of the cells of a first stage
#'
#' @param object a `fastdid_first_stage` object.
#' @param ... unused.
#' @return a matrix with one row and one column per cell.
#' @export
vcov.fastdid_first_stage <- function(object, ...) {
  nc <- nrow(object$cells)
  return(lin_vcov(object, list(W = diag(nc))))
}

# the parameters of the second stage ---------------------------------------------

#' The parameters of a first stage that no fastdid() call made: the defaults of fastdid().
#' @noRd
default_params <- function(cohortvar, timevar) {
  f <- formals(fastdid)
  p <- lapply(f, \(x) if (is.symbol(x) && !nzchar(as.character(x))) NULL else eval(x))
  p$cohortvar <- cohortvar[1]
  p$cohortvar2 <- if (length(cohortvar) > 1) cohortvar[-1] else NA
  p$timevar <- timevar
  return(second_stage_params(p, list()))
}

#' The parameters of the first stage, with the arguments of the second stage in place.
#' @noRd
second_stage_params <- function(base, args) {
  allowed <- c("result_type", "balanced_event_time", "event_specific", "effect_model",
               "effect_fit", "double_control_option", "anticipation2", "control_option",
               "exper", "boot", "biters", "cband", "alpha", "parallel")
  bad <- setdiff(names(args), allowed)
  if (length(bad)) {
    stop("double_did() does not take the arguments ", paste(bad, collapse = ", "), ".")
  }
  p <- unclass(base)
  p[names(args)] <- args
  if (is.character(p$effect_model)) {
    p$effect_model <- match.arg(p$effect_model, c("parallel", "unrestricted"))
  }
  p$effect_kind <- if (is.character(p$effect_model)) p$effect_model else "formula"
  p$exper <- get_exper_default(p$exper, exper_arg_names())
  class(p) <- "locked"
  return(p)
}

# the second stage on the first stage ----------------------------------------------

#' The second stage and the targets of a first stage
#'
#' Runs the second stage of fastdid on a first stage, then the targets: the
#' aggregation of `result_type`, or the linear combinations of `w_cell` and
#' `w_mean`. `fastdid()` calls the same code on its own first stage.
#'
#' @param fs a `fastdid_first_stage` object, from `first_stage()` or
#'   `as_first_stage()`.
#' @param ... the arguments of `fastdid()` for the second stage and the
#'   targets: `result_type`, `balanced_event_time`, `event_specific`,
#'   `effect_model`, `effect_fit`, `double_control_option`, `anticipation2`,
#'   `control_option`, `exper`, `boot`, `biters`, `cband`, `alpha`, and
#'   `parallel`. An argument that is not given keeps the value of the first
#'   stage.
#' @param w_cell an optional data.table of targets with their own weights,
#'   with the columns `target`, the cohort columns, the period column, and
#'   `w`. The weights apply to the cells after the second stage. A weight on
#'   a cell before the first event of its cohort has no effect: that cell is
#'   zero by no anticipation. A weight on a cell that is not estimable alone
#'   is valid if the weighted sum of the target is estimable under the effect
#'   model.
#' @param w_mean an optional data.table with the same columns, and the
#'   covariate columns of the call: the weight of each target on a mean of
#'   the first stage.
#' @return with `w_cell` or `w_mean`, a data.table with `target`, `estimate`,
#'   and `se`, with the covariance matrix of the targets as the attribute
#'   `vcov`. Else the estimates of `result_type`, as `fastdid()` returns them.
#'   With an effect model, the attribute `effect_diag` holds the diagnostics of
#'   the second stage, as in `fastdid(full = TRUE)`.
#'   A target that is not estimable is `NA`, with a warning that names the
#'   cohorts that have no comparison.
#' @export
double_did <- function(fs, ..., w_cell = NULL, w_mean = NULL) {
  check_arg(w_cell, w_mean, "NULL data.frame")
  if (!inherits(fs, "fastdid_first_stage")) {
    stop("double_did needs a first stage: see first_stage().")
  }
  p <- second_stage_params(fs$call, list(...))
  out <- run_double_did(fs, p, w_cell, w_mean)
  res <- if (!is.null(w_cell) || !is.null(w_mean)) {
    out$result
  } else {
    convert_targets(out$result, p, fs$time_info)
  }
  setattr(res, "effect_diag", out$effect_diag)
  return(res)
}

#' The second stage, then the targets, on one first stage.
#'
#' @return a list: the result table, the influence functions of the targets
#'   (NULL without unit data), the aggregation weights, the second-stage
#'   weights, and the diagnostics of the effect model.
#' @noRd
run_double_did <- function(fs, p, w_cell = NULL, w_mean = NULL) {
  cells <- fs$cells
  att <- fs$att
  lin <- list()
  es_weight <- NULL
  effect_diag <- NULL
  ms <- list(cells = cells[0], design = NULL)
  if (p$event_specific && !allNA(p$cohortvar2)) {
    ss <- second_stage(fs, p)
    cells <- ss$cells # some gt may not have an identified effect (ex: g1 == g2)
    att <- ss$att
    es_weight <- ss$weight
    effect_diag <- ss$diag
    ms <- list(cells = ss$missing, design = ss$miss)
    lin <- lin_compose(lin, ss$weight, ss$cc)
  }
  if (!is.null(w_cell) || !is.null(w_mean)) {
    return(custom_targets(fs, cells, att, lin, p, w_cell, w_mean, ms))
  }

  agg_sch <- get_agg_sch(cells, p, ms$cells)
  imp <- impute_targets(agg_sch$miss_weights, ms, fs, p)
  labels <- target_labels(agg_sch$targets, p, fs$time_info)
  # a target with no estimable cell has no cohort to average, so it stays NA
  kept_share <- rowSums(agg_sch$agg_weights)
  restrict <- imp$fail & kept_share > 0 & !p$exper$fixed_target
  agg_sch$agg_weights[restrict, ] <- agg_sch$agg_weights[restrict, , drop = FALSE] /
    kept_share[restrict]
  imp$fail <- imp$fail & !restrict
  warn_targets(restrict, agg_sch$miss_weights, ms$cells, labels, fs, "share",
               "summaries leave out a cohort that has no comparison, so their cohorts differ from the other summaries")
  warn_targets(imp$fail, agg_sch$miss_weights, ms$cells, labels, fs, "share", na_target_text())
  if (all(imp$fail)) stop("no target is estimable: each one needs a cohort that has no comparison.")
  if (any(imp$sum_only)) {
    warning(sum(imp$sum_only), " summaries are estimable only as a sum of their cells. ",
            "the standard errors of these summaries hold the cohort shares fixed.")
  }
  agg_att <- as.vector(agg_sch$agg_weights %*% att + imp$extra %*% fs$att)
  cc <- get_weight_influence(att, agg_sch$group_time, agg_sch$agg_weights, fs, p)
  cc[, imp$sum_only] <- 0
  lin <- lin_compose(lin, agg_sch$agg_weights, cc)
  lin$W <- lin$W + imp$extra
  s <- lin_se_ok(fs, lin, p, !imp$fail)
  agg_att[imp$fail] <- NA

  result <- data.table(agg_sch$targets, agg_att, s$se)
  names(result) <- c("target", "att", "se")
  result[, `:=`(
    outcome = fs$outname,
    att_ciub = att + se * s$crit_val,
    att_cilb = att - se * s$crit_val
  )]
  return(list(result = result, inf_func = s$inf, weight_matrix = agg_sch$agg_weights,
              es_weight = es_weight, effect_diag = effect_diag))
}

# the targets that need a cell that is not estimable alone ---------------------------

#' Test each target that has a weight on a cell that is not estimable alone.
#'
#' @param Wmiss the weights of the targets on the cells of `ms$cells`.
#' @param ms the cells that are not estimable alone, and their design.
#' @return a list: `extra`, the weights of the first-stage cells that give the
#'   missing part of each target, `fail`, the targets that are not estimable,
#'   and `sum_only`, the targets that are estimable only as a sum.
#' @noRd
impute_targets <- function(Wmiss, ms, fs, p) {
  J <- nrow(Wmiss)
  K <- nrow(fs$cells)
  out <- list(extra = matrix(0, J, K), fail = logical(J), sum_only = logical(J))
  for (j in which(rowSums(Wmiss != 0) > 0)) {
    i <- which(Wmiss[j, ] != 0)
    # the parallel second stage has no design, so a sum of its cells has no test
    w <- if (is.null(ms$design)) NULL else impute_sum(ms$design, ms$cells[i], Wmiss[j, i], K,
                                                      p$exper$effect_tol)
    if (is.null(w)) {
      out$fail[j] <- TRUE
    } else {
      out$extra[j, ] <- w
      out$sum_only[j] <- TRUE
    }
  }
  return(out)
}

#' The start of the warning about the targets that are NA.
#' @noRd
na_target_text <- function() {
  return("target(s) are not estimable and are NA, because a cohort has no comparison")
}

#' Warn once about the targets in `flag`, with their cohorts that have no comparison.
#' @noRd
warn_targets <- function(flag, Wmiss, miss_cells, labels, fs, weight_name, text) {
  if (!any(flag)) return(invisible(NULL))
  cohort <- data_keys(miss_cells$G, 1L, fs$cohortvar,
                      fs$timevar, fs$time_info)[, fs$cohortvar, with = FALSE]
  cohort <- do.call(paste, c(unname(as.list(cohort)), list(sep = "-")))
  failed <- which(flag)
  detail <- vapply(utils::head(failed, 10), function(j) {
    w <- rowsum(Wmiss[j, ], cohort)[, 1]
    w <- w[w != 0]
    paste0(labels[j], " (",
           paste0("cohort ", names(w), ", ", weight_name, " ", signif(w, 3), collapse = "; "),
           ")")
  }, character(1))
  more <- if (length(failed) > 10) paste0(", and ", length(failed) - 10, " more") else ""
  warning(length(failed), " of ", length(labels), " ", text, ": ", paste(detail, collapse = ", "),
          more, ".")
  return(invisible(NULL))
}

#' The label of each target on the scale of the data.
#' @noRd
target_labels <- function(targets, p, t) {
  stub <- data.table(target = targets, att = 0, se = 0, outcome = "", att_ciub = 0, att_cilb = 0)
  out <- convert_targets(stub, p, t)[seq_along(targets)]
  keys <- setdiff(names(out), c("att", "se", "outcome", "att_ciub", "att_cilb"))
  parts <- lapply(keys, \(k) paste(k, out[[k]]))
  return(do.call(paste, c(parts, list(sep = " "))))
}

#' The standard errors of the targets in `ok`, and NA for the other targets.
#' @noRd
lin_se_ok <- function(fs, lin, p, ok) {
  if (all(ok)) return(lin_se(fs, lin, p))
  sub <- list(W = lin$W[ok, , drop = FALSE],
              Wm = if (is.null(lin$Wm)) NULL else lin$Wm[ok, , drop = FALSE],
              cc = if (is.null(lin$cc)) NULL else lin$cc[, ok, drop = FALSE])
  s <- lin_se(fs, sub, p)
  J <- length(ok)
  se <- rep(NA_real_, J)
  se[ok] <- s$se
  V <- matrix(NA_real_, J, J)
  V[ok, ok] <- s$vcov
  inf <- NULL
  if (!is.null(s$inf)) {
    inf <- matrix(NA_real_, nrow(s$inf), J)
    inf[, ok] <- s$inf
  }
  return(list(se = se, crit_val = s$crit_val, inf = inf, vcov = V))
}

#' The targets of user weights on the cells and on the means.
#' @noRd
custom_targets <- function(fs, cells, att, lin, p, w_cell, w_mean, ms) {
  evs <- fs$cohortvar
  tv <- fs$timevar
  map <- function(w, keys, cols, what) {
    miss <- setdiff(c("target", cols, "w"), names(w))
    if (length(miss)) stop("the weights need the columns ", paste(miss, collapse = ", "), ".")
    w <- merge(as.data.table(w)[, c("target", cols, "w"), with = FALSE], keys, by = cols,
               all.x = TRUE, sort = FALSE)
    if (anyNA(w$pos)) stop(sum(is.na(w$pos)), " weights name ", what, ".")
    return(w)
  }
  targets <- unique(c(w_cell$target, w_mean$target))
  J <- length(targets)
  dense <- function(w, n) {
    w <- w[, .(w = sum(w)), by = .(j = match(target, targets), pos)]
    out <- matrix(0, J, n)
    out[cbind(w$j, w$pos)] <- w$w
    return(out)
  }

  # the cells that are not estimable alone come after the cells of the second stage
  n_cell <- nrow(cells)
  keys <- data_keys(c(cells$G, ms$cells$G), c(cells$time, ms$cells$time), evs, tv,
                    fs$time_info)[, pos := .I]
  if (is.null(w_cell)) {
    wc <- keys[0, c(evs, tv), with = FALSE][, `:=`(target = character(0), w = numeric(0))]
  } else {
    wc <- as.data.table(w_cell)
  }
  # a cohort that is not in the data stops before the cells before the first event drop
  coh <- unique(data_keys(fs$cohorts, 1L, evs, tv, fs$time_info)[, evs, with = FALSE])[, ok := TRUE]
  bad <- merge(wc[, evs, with = FALSE], coh, by = evs, all.x = TRUE)[is.na(ok)]
  if (nrow(bad)) stop(nrow(bad), " weights name a cohort that is not in the data.")
  wc <- wc[wc[[tv]] >= do.call(pmin, unname(as.list(wc[, evs, with = FALSE])))]
  Wall <- dense(map(wc, keys, c(evs, tv),
                    paste("a cell that is not in the data, or a cell that holds no",
                          "effect of the first event")), nrow(keys))
  Wt <- Wall[, seq_len(n_cell), drop = FALSE]
  Wmiss <- Wall[, -seq_len(n_cell), drop = FALSE]
  imp <- impute_targets(Wmiss, ms, fs, p)
  warn_targets(imp$fail, Wmiss, ms$cells, targets, fs, "weight", na_target_text())
  if (all(imp$fail)) stop("no target is estimable: each one needs a cohort that has no comparison.")
  estimate <- as.vector(Wt %*% att + imp$extra %*% fs$att)
  lin <- lin_compose(lin, Wt)
  lin$W <- lin$W + imp$extra

  if (!is.null(w_mean)) {
    means <- fs$estimates[fs$estimates$kind == "mean"]
    if (!nrow(means)) stop("the first stage has no means: only the strata path has them.")
    mkeys <- means[, c(evs, tv, fs$covariatesvar), with = FALSE][, pos := .I]
    Wm <- dense(map(w_mean, mkeys, c(evs, tv, fs$covariatesvar), "a mean that is not in the data"),
                nrow(means))
    estimate <- estimate + as.vector(Wm %*% means$estimate)
    lin$Wm <- Wm
  }
  s <- lin_se_ok(fs, lin, p, !imp$fail)
  estimate[imp$fail] <- NA
  V <- s$vcov
  dimnames(V) <- list(targets, targets)
  out <- data.table(target = targets, estimate = estimate, se = s$se)
  setattr(out, "vcov", V)
  inf <- s$inf
  if (!is.null(inf)) colnames(inf) <- targets
  return(list(result = out, inf_func = inf))
}

# linear maps of the first stage ---------------------------------------------------

#' Compose a linear map of the first stage with the weights `W2`.
#'
#' A map gives each target as `W` times the first-stage cells, plus `Wm`
#' times the first-stage means, plus `cc`, the influence of the estimated
#' cohort shares, which is constant within a cohort (cohorts times targets).
#' An empty map is the identity on the cells. The influence function of the
#' targets is formed once, at the end, so no step builds a matrix of the
#' units times the cells.
#'
#' @param lin a map: a list with `W`, `Wm`, and `cc`, each NULL if absent.
#' @param W2 the weights of the new targets on the targets of `lin`.
#' @param cc2 the share influence of the new targets, or NULL.
#' @return the composed map.
#' @noRd
lin_compose <- function(lin, W2, cc2 = NULL) {
  out <- list(W = if (is.null(lin$W)) W2 else w_mult(W2, lin$W),
              Wm = if (is.null(lin$Wm)) NULL else W2 %*% lin$Wm,
              cc = if (is.null(lin$cc)) cc2 else lin$cc %*% t(W2))
  if (!is.null(lin$cc) && !is.null(cc2)) out$cc <- out$cc + cc2
  return(out)
}

#' The influence functions of the targets of a map, one column per target.
#' @noRd
lin_inf <- function(fs, lin) {
  unc <- fs$unc
  if (inherits(unc, "unit_inf")) {
    out <- if (is.null(lin$W)) unc$inf else unc$inf %*% t(lin$W)
    if (!is.null(lin$cc) && !is.null(unc$cohort)) {
      out <- out + unc$w * lin$cc[unc$cohort, , drop = FALSE]
    }
    return(out)
  }
  if (inherits(unc, "strata_inf")) {
    means <- fs$estimates[fs$estimates$kind == "mean"]
    J <- nrow(lin$W)
    out <- vapply(seq_len(J), \(j) strata_unit_eval(unc, strata_lin_coef(unc, lin, j, means)),
                  numeric(unc$N))
    return(matrix(out, unc$N, J))
  }
  stop("the first stage holds no influence function of the units.")
}

#' The covariance matrix of the targets of a map.
#' @noRd
lin_vcov <- function(fs, lin) {
  unc <- fs$unc
  if (inherits(unc, c("unit_inf", "strata_inf"))) {
    inf <- lin_inf(fs, lin)
    return(crossprod(inf) / nrow(inf)^2)
  }
  if (inherits(unc, "strata_vcov")) {
    means <- fs$estimates[fs$estimates$kind == "mean"]
    thetas <- lapply(seq_len(nrow(lin$W)), function(j) {
      cf <- strata_lin_coef(unc, lin, j, means)
      return(cbind(cf$B, cf$A))
    })
    return(moment_quad(unc$L, thetas, unc$N))
  }
  # a covariance matrix holds no units, so the shares are fixed
  if (!is.null(lin$Wm)) stop("the first stage has no means.")
  return(lin$W %*% unc %*% t(lin$W))
}

#' The standard errors of the targets of a map.
#'
#' With the influence functions of the units, `get_se()` gives the standard
#' errors, with the bootstrap and the clusters. Without them, the standard
#' errors are the square roots of the diagonal of the covariance.
#'
#' @return a list: `se`, `crit_val`, `inf` (NULL without units), and `vcov`.
#' @noRd
lin_se <- function(fs, lin, p) {
  if (inherits(fs$unc, c("unit_inf", "strata_inf"))) {
    inf <- lin_inf(fs, lin)
    s <- get_se(inf, list(cluster = fs$unc$cluster), p)
    return(list(se = s$se, crit_val = s$crit_val, inf = inf, vcov = crossprod(inf) / nrow(inf)^2))
  }
  if (p$boot) {
    stop("the bootstrap needs the influence functions of the units, ",
         "which this first stage does not hold.")
  }
  V <- lin_vcov(fs, lin)
  return(list(se = sqrt(diag(V)), crit_val = stats::qnorm(1 - p$alpha / 2), inf = NULL, vcov = V))
}

#' The coefficients of target j of a map on the strata path.
#'
#' @param obj a `strata_inf` or `strata_vcov` object.
#' @param means the mean rows of the estimates, with `id` (the group) and `tt`.
#' @return the coefficients of `strata_coef()`, with the share influence in `B`.
#' @noRd
strata_lin_coef <- function(obj, lin, j, means) {
  wc <- lin$W[j, ]
  idx <- which(wc != 0)
  wm <- NULL
  if (!is.null(lin$Wm)) {
    m <- which(lin$Wm[j, ] != 0)
    wm <- data.table(k = means$id[m], tt = means$tt[m], w = lin$Wm[j, m])
  }
  cf <- strata_coef(obj, idx, wc[idx], wm)
  # a group is a cohort row and a stratum, and the share influence is by cohort row
  if (!is.null(lin$cc)) cf$B <- cf$B + rep(lin$cc[, j], obj$sx$S)
  return(cf)
}

# the factored covariance of the strata path ------------------------------------------

#' The strata uncertainty without the units: a factor of the group moments.
#' @noRd
strata_factor <- function(obj) {
  out <- list(cells = obj$cells, sx = obj$sx[c("R", "S", "first", "n_rs", "pn")],
              sum_y = obj$sum_y, py = obj$py, N = obj$N, L = strata_moments(obj))
  return(structure(out, class = "strata_vcov"))
}

#' A factor of the moments of the outcome within each group of the strata path.
#'
#' For a group k, the moments are `Q_k = sum_i z_i z_i'` over its units, with
#' `z = (1, Y_1 - M_k1, ..., Y_T - M_kT)` and `M_k` the means of the group.
#' The factor stacks one block `F_k` per group with `F_k' F_k = Q_k`, from the
#' eigenvectors of the nonzero eigenvalues, so a group has at most
#' `min(n_k, T + 1)` rows.
#'
#' @param obj a `strata_inf` object.
#' @return a list: `F`, the stacked factor (`T + 1` columns), `k`, the group
#'   of each row, and `M`, the means by group and period.
#' @noRd
strata_moments <- function(obj) {
  K <- obj$sx$R * obj$sx$S
  uk <- obj$sx$unit_k
  # the uncentered moments lose the digits of the variance to the level of the outcome
  mean_y <- obj$sum_y / pmax(as.vector(obj$sx$n_rs), 1)
  z <- c(list(rep(1, obj$N)), lapply(seq_along(obj$y), \(t) obj$y[[t]] - mean_y[uk, t]))
  M <- length(z)
  Q <- array(0, c(K, M, M))
  for (a in seq_len(M)) {
    for (b in a:M) {
      q <- tabulate_sum(uk, z[[a]] * z[[b]], K)
      Q[, a, b] <- q
      Q[, b, a] <- q
    }
  }
  blocks <- lapply(which(as.vector(obj$sx$n_rs) > 0), function(k) {
    e <- eigen(Q[k, , ], symmetric = TRUE)
    keep <- e$values > max(e$values) * 1e-12
    f <- t(e$vectors[, keep, drop = FALSE] %*% diag(sqrt(e$values[keep]), sum(keep)))
    return(list(F = f, k = rep(k, nrow(f))))
  })
  return(list(F = do.call(rbind, lapply(blocks, `[[`, "F")),
              k = unlist(lapply(blocks, `[[`, "k")), M = mean_y))
}

#' The covariance of influence functions that are linear in z within each group.
#'
#' The influence of a unit of group k on target j is `theta_kj' z_i`, so the
#' sum over the units of the products of two targets is
#' `sum_k theta_kj' F_k' F_k theta_kl`. Each row of the factor acts as one
#' pseudo unit, and the covariance divides by `N^2`, as `get_se()` does.
#'
#' @param L the factor of `strata_moments()`.
#' @param thetas a list, one `K x (T + 1)` coefficient matrix for each target.
#' @return the covariance matrix of the targets.
#' @noRd
moment_quad <- function(L, thetas, N) {
  psi <- vapply(thetas, function(th) {
    # the constant absorbs the means, because z holds the centered outcome
    th[, 1] <- th[, 1] + rowSums(th[, -1, drop = FALSE] * L$M)
    return(rowSums(L$F * th[L$k, , drop = FALSE]))
  }, numeric(nrow(L$F)))
  psi <- matrix(psi, nrow(L$F))
  return(crossprod(psi) / N^2)
}

#' Plot event study
#'
#' Plot event study results.
#'
#' @param x A data table generated with [fastdid] with one-dimensional index.
#' @param margin character, the x-axis of the plot
#'
#' @return A ggplot2 object
#' @examples
#'
#' # simulated data
#' simdt <- sim_did(1e+02, 10, seed = 1)
#' dt <- simdt$dt
#'
#' # estimation
#' result <- fastdid(
#'   data = dt, timevar = "time", cohortvar = "G",
#'   unitvar = "unit", outcomevar = "y",
#'   result_type = "dynamic"
#' )
#'
#' # plot
#' plot_did_dynamics(result)
#'
#' @export
plot_did_dynamics <- function(x, margin = "event_time") {
  # find the base_period
  if (margin == "event_time") {
    et_range <- min(x[, event_time]):max(x[, event_time])
    base_time <- et_range[!et_range %in% x[, unique(event_time)]]
    if (length(base_time) > 1) {
      stop("missing more than one period")
    }

    # add the base period; a result with post periods only has none to add
    if (length(base_time) == 1) {
      if ("outcome" %in% names(x)) {
        base_row <- data.table(att = 0, se = 0, event_time = base_time, outcome = x[, unique(outcome)], att_ciub = 0, att_cilb = 0)
      } else {
        base_row <- data.table(att = 0, se = 0, event_time = base_time, att_ciub = 0, att_cilb = 0)
      }
      x <- x |> rbind(base_row, fill = TRUE)
    }
  } else {
    x <- x[type == "post"]
  }

  plot <- x |>
    ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", col = "red") +
    geom_point(aes(x = eval(str2lang(margin)), y = att), color = "black") + # point est
    geom_errorbar(aes(x = eval(str2lang(margin)), ymin = att_cilb, ymax = att_ciub),
      width = 0.1, linetype = "dashed"
    ) + # CI
    labs(x = margin)

  if (margin == "event_time") {
    plot <- plot + geom_line(aes(x = eval(str2lang(margin)), y = att), color = "black") # point est
  }

  return(plot)
}

NULL

# quiets concerns of R CMD check re: the .'s that appear in pipelines and data.table variables
utils::globalVariables(c(
    ".", "agg_weight", "att", "att_cont", "att_treat", "attgt", "cohort", "cohort_size", "conf_lwb", "conf_upb",
    "const", "cont_ipw_weight", "count", "delta_y", "element_rect", "element_text", "event_time", "pg", "placeholder",
    "post.y", "pre.y", "ps", "s", "se", "target", "tau", "time_fe",
    "treat_ipw_weight", "treat_latent", "type", "unit", "unit_fe", "weight", "x", "x2",
    "x_trend", "y", "y0", "y1", "y2", "time", "weights", "outcome", "G", "D", "xvar",
    "V1", "att_cont_post", "att_cont_pre", "att_treat_post", "att_treat_pre", "inpost", "inpre", "max_et", "min_et", "new_unit", "or_delta", "or_delta_post", "or_delta_pre", "targeted", "used",
    "timevar", "cohortvar", "unitvar", "outcomevar", "control_option", "result_type", "balanced_event_time", "control_type",
    "allow_unbalance_panel", "boot", "biters", "weightvar", "clustervar", "covariatesvar", "varycovariatesvar", "filtervar",
    "copy", "validate", "max_control_cohort_diff", "anticipation", "anticipation2", "min_control_cohort_diff", "base_period", "post", "att_ciub", "att_cilb", "cband", "alpha",
    "G2", "G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10",
    "mg", "cohort1", "cohort2", "cohort3", "cohort4", "cohort5", "event_time_1", "event_time_2",
    "D2", "attgt2", "event", "atu2", "y01", "y10", "y11", "tau2", "parallel",
    "tp", "cp", "tb", "cb", "no_na", "event_stagger", "double_control_option",
    "det_weight", "sto_weight", "add_base_period", "cohortvar2", "exper",
    "effect_model", "effect_fit", "effect_kind", "cell", "ord", "gvec", "t", "gp", "gconf",
    "active1", "clean1", "activec", "cleanc", "component", "estimable", "leverage", "e_gap",
    "gown", "gactive", "ghist", "e", "e1", "fit", "emax", "resid", "ri", "prio", "keep", "lid", "lid_prev", "nact", "nact_cell", "status", "event_specific",
    "r", "b", "ra", "rb", "excl", "n_g", "n_c", "overlap", "first", "tt", "k", "i.cell", "w"
))

# cell table -------------------------------------------------------------------

#' Build the cell table from the first-stage result.
#'
#' One row per first-stage cell, in the order of the first-stage estimates. The
#' table carries the cohort share `pg`, the first event `mg`, and one column per
#' event date `G1..GM`. The second stage and the aggregation read the cells from
#' this table only.
#'
#' @param gt_result the first-stage result of one outcome: `gt`, `att`, `inf_func`.
#' @return the cell table.
#' @noRd
get_cell_table <- function(gt_result, aux, p) {
  id_dt <- data.table(weight = aux$weights / sum(aux$weights), G = aux$dt_inv[, G])
  pg_dt <- id_dt[, .(pg = sum(weight)), by = "G"]
  cells <- gt_result$gt |> merge(pg_dt, by = "G", sort = FALSE)
  cells[, mg := ming(G)]
  M <- if (allNA(p$cohortvar2)) 1L else 1L + length(p$cohortvar2)
  gcol <- paste0("G", seq_len(M))
  for (d in seq_len(M)) {
    cells[, (paste0("G", d)) := gd(G, d)]
  }
  do.call(setorderv, c(list(cells), list(c("time", "mg", gcol)))) # match order in gtatt
  if (!all(names(gt_result$att) == cells[, paste0(G, ".", time)])) {
    stop("some bug makes gt misaligned, please report this to the maintainer. Thanks.")
  }
  return(cells)
}

# second stage -----------------------------------------------------------------

#' Apply the second stage to the first-stage cells.
#'
#' The second stage is a linear combination of first-stage cells. The scheme
#' gives one weight row per identified cell, split into a deterministic part and
#' a part that depends on the estimated cohort shares. The estimate is the
#' weighted sum. Its influence function is the same combination of the
#' first-stage influence functions plus the influence of the shares, which
#' `lin_compose()` carries to the targets.
#'
#' @param fs the first stage, from `new_first_stage()` or `as_first_stage()`.
#' @return a list: the identified cells, their `att`, the weight matrix over
#'   the first-stage cells, the share influence `cc` (cohorts times cells, or
#'   NULL), `missing` (the cells with an effect of the first event that are
#'   not estimable alone), `miss` (their design rows, NULL without a design),
#'   and the diagnostics.
#' @noRd
second_stage <- function(fs, p) {
  cells <- fs$cells
  att <- fs$att
  # the share weights are signed, and each period is normalized on its own
  cc <- NULL
  if (p$effect_kind == "parallel") {
    sch <- get_es_scheme(cells, p)
    sto_weight <- as.matrix(sch$es_sto_weight)
    es_weight <- as.matrix(sch$es_det_weight) + sto_weight
    if (any(sto_weight != 0)) {
      pre_cells <- copy(cells)
      pre_cells[, pg := NULL] # get_weight_influence merges the shares itself
      cc <- get_weight_influence(att, pre_cells, sto_weight, fs, p, by_period = TRUE)
    }
    att <- es_weight %*% att
  } else {
    # the weights of an effect model are factored and have no share part
    sch <- get_effect_scheme(cells, att, fs, p)
    es_weight <- sch$es_det_weight
    att <- ew_apply(es_weight, att)
  }

  out_cells <- sch$group_time
  missing <- sch$missing

  # a stacked fit reports every event; the event-1 rows serve the other result types
  if ("event" %in% names(out_cells) && p$result_type != "dynamic_event" && is.na(p$exper$aggregate_scheme)) {
    keep <- out_cells[, event == 1L]
    out_cells <- out_cells[keep]
    att <- att[keep, , drop = FALSE]
    es_weight <- if (inherits(es_weight, "fastdid_effect_weight")) {
      ew_rows(es_weight, keep)
    } else {
      es_weight[keep, , drop = FALSE]
    }
    if (!is.null(cc)) cc <- cc[, keep, drop = FALSE]
    missing <- missing[event == 1L]
  }

  return(list(
    cells = out_cells,
    att = att,
    weight = es_weight,
    cc = cc,
    missing = missing,
    miss = sch$miss,
    diag = sch$diag
  ))
}

# parallel treatment effects scheme -------------------------------------------

#' The scheme for the event-specific effect.
#' @noRd
get_es_scheme <- function(group_time, p){

  es_group_time <- copy(group_time) #group_time with available es effect
  #create lookup (columns already populated by get_cell_table)
  es_weight_list <- list()

  ggt <- as.list(seq_len(nrow(group_time)))
  if(!p$parallel){
    es_weight_list <- lapply(ggt, get_es_ggt_weight, group_time, p)
  } else {
    es_weight_list <- mclapply(ggt, get_es_ggt_weight, group_time, p, mc.cores = getDTthreads())
  }

  valid <- !sapply(es_weight_list, is.null)
  valid_ggt <- which(valid)
  # the theorem gives no effect after the event to a cohort with g1 == g'
  same <- group_time[, is.finite(G1) & G1 == gprime(G)]
  message_same_period(group_time[same, unique(G)], group_time)
  missing <- group_time[!valid & !same & is.finite(G1) & time >= G1 - p$anticipation]
  if (!any(valid)) {
    stop("no cell is estimable under the parallel treatment effects model.")
  }
  es_group_time <- es_group_time[valid_ggt] #remove the ones without
  es_weight_list <- es_weight_list[valid_ggt]

  # a cohort with g1 == g' carries no separable effect, so the post-periods can all be gone
  if(nrow(es_group_time) == 0 || !es_group_time[, any(time >= G1 - p$anticipation)]){
    warning("no event-specific post-period effect is identified for any cohort. ",
            "check that some cohort has the first event at a different time than the confounding events.")
  }

  es_det_weight <- do.call(rbind, lapply(es_weight_list, \(x){x$det}))
  es_sto_weight <- do.call(rbind, lapply(es_weight_list, \(x){x$sto}))

  return(list(group_time = es_group_time, es_det_weight = es_det_weight,
              es_sto_weight = es_sto_weight,
              missing = missing, miss = NULL))

}

#' Keep the control cohorts that are available at both periods.
#'
#' A first-stage cell can be missing, for example after an estimation failure or
#' with an unbalanced panel. The two periods then normalize over different
#' populations. This function restricts both to the common cohorts.
#'
#' @param group_time the group-time table.
#' @param cp,cb logical vectors, the control rows at t and at the base period.
#' @param gg,t,base_period the target cohort and the two periods, for the message.
#' @return a list with the two restricted logical vectors, or NULL if no cohort is common.
#' @noRd
intersect_control <- function(group_time, cp, cb, gg, t, base_period){
  common <- intersect(group_time[cp, G], group_time[cb, G])
  if(length(common) == 0){
    warning("the control cohorts at ", t, " and at ", base_period,
            " do not overlap for cohort ", gg, ". fastdid skips the cell.")
    return(NULL)
  }
  in_common <- group_time[, G %in% common]
  return(list(cp = cp & in_common, cb = cb & in_common))
}

#' The scheme for the group-group-time estimates.
#' Implements Theorem 3 of Tsai (2026) for M >= 2 events.
#' @noRd
get_es_ggt_weight <- function(ggt, group_time, p){

  group_time <- copy(group_time) #avoid accidental modification

  group_time[, det_weight := 0] #reset
  group_time[, sto_weight := 0] #reset
  t     <- group_time[ggt, time]
  g1_val <- group_time[ggt, G1]
  gg    <- group_time[ggt, G]

  if(is.infinite(g1_val)){return(NULL)}

  M_val <- 1L + length(p$cohortvar2)   # total number of events
  gp    <- gprime(gg)                  # g' = min_{d!=1}(g^d), earliest confounding event

  # the anticipation of the confounding event contaminates the periods before g', so
  # the direct case stops one anticipation horizon earlier
  if(t < gp - p$anticipation2){ # Case 1: direct pure effect (before any confounding event)

    group_time[ggt, det_weight := 1]

  } else if(g1_val < gp) { # Case 2: imputation (treated before confounded)
    # C^imp = {h : h^1 = g^1, for all d!=1, h^d > t}

    base_period <- gp - 1 - p$anticipation2
    if(base_period == t){return(NULL)}
    min_control_cohort <- ifelse(p$double_control_option == "never", Inf, max(t,base_period)+p$anticipation2+1)

    tb <- group_time[, G == gg & time == base_period]

    # control: same G1, and ALL confounding events not yet occurred (each h^d >= min_control_cohort)
    c <- group_time[, G1 == g1_val]
    for(d in 2:M_val){
      Gd_vals <- group_time[[paste0("G", d)]]
      c <- c & (Gd_vals >= min_control_cohort)
    }
    if(p$control_option == "notyet"){
      # exclude never-confounded units: require each h^d < Inf
      for(d in 2:M_val){
        Gd_vals <- group_time[[paste0("G", d)]]
        c <- c & !is.infinite(Gd_vals)
      }
    }
    cp <- group_time[, c & time == t]
    cb <- group_time[, c & time == base_period]

    #if any group have no available cohort, skip
    if(sum(tb) == 0 | sum(cp) == 0 | sum(cb) == 0){return(NULL)}

    common <- intersect_control(group_time, cp, cb, gg, t, base_period)
    if(is.null(common)){return(NULL)}
    cp <- common$cp
    cb <- common$cb

    #assign the weights
    group_time[tb, det_weight := 1]
    group_time[cp, sto_weight := pg/sum(pg)]
    group_time[cb, sto_weight := -pg/sum(pg)]

  } else if (g1_val > gp) { # Case 3: double DiD (confounded before treated)
    # C^did = {h : h^1 > t, h^d = g^d if g^d <= t, h^d > max(t, base) if g^d > t}

    # the theorem covers the post-period of the first event only
    if(t < g1_val - p$anticipation){return(NULL)}

    base_period <- g1_val - 1 - p$anticipation
    if(base_period == t){return(NULL)}
    # a confounding event that starts after the base period has its own level and no pre-period cell
    for(d in 2:M_val){
      start_d <- gd(gg, d) - p$anticipation2
      if(start_d <= t && start_d > base_period){return(NULL)}
    }
    min_control_cohort <- ifelse(p$double_control_option == "never", Inf, max(t,base_period)+p$anticipation+1)
    min_conf_cohort <- max(t, base_period) + p$anticipation2 + 1

    tp <- group_time[,.I == ggt]
    tb <- group_time[,G == gg & time == base_period]

    # control: h^1 not yet treated, and for every confounding event either the same
    # timing as the target (g^d <= t), or no event at all yet (g^d > t). without the
    # second rule a control can carry an event the target does not have.
    c <- group_time[, G1 >= min_control_cohort & G1 != g1_val]
    for(d in 2:M_val){
      g_d <- gd(gg, d)
      Gd_vals <- group_time[[paste0("G", d)]]
      if(g_d <= t){  # this confounding event has already occurred for the target cohort
        c <- c & (Gd_vals == g_d)
      } else {       # the target is not confounded by it, so the control must not be either
        c <- c & (Gd_vals >= min_conf_cohort)
      }
    }
    if(p$control_option == "notyet"){
      c[group_time[, is.infinite(G1)]] <- FALSE
    }
    cp <- group_time[, c & time == t]
    cb <- group_time[, c & time == base_period]

    #if any group have no available cohort, skip
    if(sum(tp) == 0 || sum(tb) == 0 || sum(cp) == 0 || sum(cb) == 0){return(NULL)}

    common <- intersect_control(group_time, cp, cb, gg, t, base_period)
    if(is.null(common)){return(NULL)}
    cp <- common$cp
    cb <- common$cb

    #assign the weights
    group_time[tp, det_weight := 1]
    group_time[tb, det_weight := -1]
    group_time[cp, sto_weight := -pg/sum(pg)]
    group_time[cb, sto_weight := pg/sum(pg)]

  }

  if(all(group_time[, det_weight+sto_weight] == 0)){return(NULL)} #not redundant!
  return(list(det = group_time[, det_weight], sto = group_time[, sto_weight]))

}

#' Simulate a Difference-in-Differences (DiD) dataset
#'
#' Simulates a dataset for a Difference-in-Differences analysis with various customizable options.
#'
#' @param sample_size The number of units in the dataset.
#' @param time_period The number of time periods in the dataset.
#' @param untreated_prop The proportion of untreated units.
#' @param epsilon_size The standard deviation for the error term in potential outcomes.
#' @param cov The type of covariate to include ("no", "int", or "cont").
#' @param hetero The type of heterogeneity in treatment effects ("all" or "dynamic").
#' @param second_outcome Whether to include a second outcome variable.
#' @param second_cov Whether to include a second covariate.
#' @param na Whether to generate missing data ("none", "y", "x", or "both").
#' @param balanced Whether to balance the dataset by random sampling.
#' @param seed Seed for random number generation.
#' @param stratify Whether to stratify the dataset based on a binary covariate.
#' @param treatment_assign The method for treatment assignment ("latent" or "uniform").
#' @param vary_cov include time-varying covariates
#' @param second_cohort include confounding events
#' @param confound_ratio extent of event confoundedness
#' @param second_het heterogeneity of the second event
#'
#' @return A list containing the simulated dataset (dt) and the treatment effect values (att).
#'
#' @examples
#' # Simulate a DiD dataset with default settings
#' data <- sim_did(sample_size = 100, time_period = 5)
#'
#' @export
sim_did <- function(sample_size, time_period, untreated_prop = 0.3, epsilon_size = 0.001,
                    cov = "no", hetero = "all", second_outcome = FALSE, second_cov = FALSE, vary_cov = FALSE, na = "none",
                    balanced = TRUE, seed = NA, stratify = FALSE, treatment_assign = "latent", second_cohort = FALSE, confound_ratio = 1, second_het = "all") {
  if (!is.na(seed)) {
    set.seed(seed)
  }

  # unit  -------------
  dt_i <- data.table(unit = 1:sample_size)
  if (cov == "int") {
    dt_i[, x := sample.int(5, sample_size, replace = TRUE)]
  } else if (cov == "no") {
    dt_i[, x := 1]
  } else if (cov == "cont") {
    dt_i[, x := rnorm(sample_size)]
  }

  if (second_cov) {
    dt_i[, x2 := rnorm(sample_size)]
  } else {
    dt_i[, x2 := 1]
  }

  if (stratify) {
    dt_i[, s := fifelse(rnorm(sample_size) > 0, 1, 2)]
  } else {
    dt_i[, s := 1]
  }

  # treatment assignment ---------------------

  # assign treated group based on a latent related to X

  if (treatment_assign == "latent") {
    ep1 <- rnorm(sample_size)
    dt_i[, treat_latent := x * 0.2 + x2 * 0.2 + ep1] # unit with larger X tend to be treated and treated earlier
    untreated_thres <- quantile(dt_i$treat_latent, untreated_prop)
    dt_i[treat_latent <= untreated_thres, G := Inf] # unit with low latent is never treated

    cohort_prop <- (1 - untreated_prop) / (time_period - 1)
    last_treat_thres <- untreated_thres
    for (t in time_period:2) { # unit start getting treated in t = 2
      treat_thres <- quantile(dt_i$treat_latent, untreated_prop + cohort_prop * (time_period - t + 1))
      dt_i[treat_latent <= treat_thres & treat_latent > last_treat_thres, G := t]
      last_treat_thres <- treat_thres
    }
    rm(t)
  } else if (treatment_assign == "uniform") {
    # when treatment is set to 'uniform', untreated propensity is fixed
    dt_i[, G := floor((unit - 1) / (sample_size / time_period))]
    dt_i[G < 2, G := Inf]
  }

  if (second_cohort) {
    setnames(dt_i, "G", "G2")
    if (treatment_assign == "latent") {
      dt_i[, treat_latent := x * 0.2 + x2 * 0.2 + ep1 * confound_ratio + rnorm(sample_size)] # unit with larger X tend to be treated and treated earlier
      untreated_thres <- quantile(dt_i$treat_latent, untreated_prop)
      dt_i[treat_latent <= untreated_thres, G := Inf] # unit with low latent is never treated

      cohort_prop <- (1 - untreated_prop) / (time_period - 1)
      last_treat_thres <- untreated_thres
      for (t in time_period:2) { # unit start getting treated in t = 2
        treat_thres <- quantile(dt_i$treat_latent, untreated_prop + cohort_prop * (time_period - t + 1))
        dt_i[treat_latent <= treat_thres & treat_latent > last_treat_thres, G := t]
        last_treat_thres <- treat_thres
      }
      rm(t)
    } else if (treatment_assign == "uniform") {
      # when treatment is set to 'uniform', untreated propensity is fixed
      dt_i[, G := floor((unit - 1) / (sample_size / time_period))]
      dt_i[G < 2, G := Inf]
    }
  }

  # assign unit FE
  dt_i[, unit_fe := rnorm(sample_size)]

  # time ------------------

  dt_t <- data.table(time = 1:time_period)
  dt_t[, time_fe := rnorm(time_period)]
  dt_t[, x_trend := rnorm(time_period)]

  # panel --------------------------
  dt <- CJ(unit = 1:sample_size, time = 1:time_period)
  dt <- dt |> merge(dt_i, by = "unit")
  dt <- dt |> merge(dt_t, by = "time")

  # add time_varying covariates
  if (vary_cov) {
    dt[, xvar := pmin(G, time_period + 4) * time^(1 / 3) * 0.1 + rnorm(sample_size * time_period, 0, 10)]
  } else {
    dt[, xvar := 1]
  }

  # untreated potential outcomes
  dt[, y0 := unit_fe + time_fe + (x + x2) * x_trend + xvar + rnorm(sample_size * time_period, sd = epsilon_size)]

  dt[, D := as.integer(time >= G)]
  # generate gtatt
  att <- CJ(G = 1:time_period, time = 1:time_period)
  if (hetero == "all") {
    att[, attgt := rnorm(time_period * time_period, mean = 2, sd = 1)]
  } else if (hetero == "dynamic") {
    for (event_t in 0:max(att[, time - G])) {
      att[time - G == event_t, attgt := rnorm(1, mean = 2, sd = 1)]
    }
  }
  att[time < G, attgt := 0] # no anticipation
  dt <- dt |> merge(att, by = c("time", "G"), all.x = TRUE, all.y = FALSE)
  dt[is.na(attgt), attgt := 0]
  dt[, tau := attgt * s]

  if (second_cohort) {
    dt[, D2 := as.integer(time >= G2)]
    # generate gtatt
    att2 <- CJ(G2 = 1:time_period, time = 1:time_period)
    if (second_het == "no") {
      att2[, attgt2 := 10]
    } else {
      if (hetero == "all") {
        att2[, attgt2 := rnorm(time_period * time_period, mean = 2, sd = 1)]
      } else if (hetero == "dynamic") {
        for (event_t in 0:max(att2[, time - G2])) {
          att2[time - G2 == event_t, attgt2 := rnorm(1, mean = 2, sd = 1)]
        }
      }
    }
    att2[time < G2, attgt2 := 0] # no anticipation

    # add att2 to att
    att[, event := 1]
    att2[, event := 2]
    att <- rbind(att, att2, fill = TRUE)

    dt <- dt |> merge(att2, by = c("time", "G2"), all.x = TRUE, all.y = FALSE)
    dt[is.na(attgt2), attgt2 := 0]
    dt[, tau2 := attgt2 * s]

    # potential outcome
    dt[, y10 := y0 + tau]
    dt[, y01 := y0 + tau2]
    dt[, y11 := y0 + tau + tau2]
    dt[, y := y0 * (1 - D) * (1 - D2) + y10 * D * (1 - D2) + y01 * (1 - D) * D2 + y11 * D * D2]
    cols <- c("time", "G", "G2", "unit", "x", "x2", "y", "s", "xvar")
  } else {
    # potential outcome
    dt[, y1 := y0 + tau]
    dt[, y := y1 * D + y0 * (1 - D)]
    cols <- c("time", "G", "unit", "x", "x2", "y", "s", "xvar")
  }

  dt <- dt[, .SD, .SDcols = cols]

  # additional -----------------

  if (na == "y") {
    dt[, y := na_insert(y)]
  } else if (na == "x") {
    dt[, x := na_insert(x)]
  } else if (na == "both") {
    dt[, y := na_insert(y)]
    dt[, x := na_insert(x)]
  }

  if (balanced == FALSE) {
    size <- fnrow(dt)
    dt <- dt[sample(1:size, size * 0.99)]
  }
  if (second_outcome == TRUE) {
    dt[, y2 := y + 1 + rnorm(fnrow(dt), 0, 0.1)]
  }

  return(list(dt = dt, att = att))
}

# the strata first stage --------------------------------------------------------

#' The units, the cohorts, and the strata of the strata path.
#'
#' `control_type = "strata"` computes every cell from the means of the outcome
#' by cohort, stratum, and period. A stratum is one value of `covariatesvar`
#' (one combination, for several columns), and without covariates every unit is
#' in one stratum. A group is a cohort row of `aux$cohort_sizes` and a stratum.
#' The cohort rows are sorted by the first event, so the control cohorts of a
#' cell are a contiguous range of rows, as in `get_control_pos()`.
#'
#' @return a list: the number of rows `R` and strata `S`, the first event of
#'   each row, the group of each unit (`r + (x - 1) R`), the group sizes as an
#'   `R x S` matrix, and their prefix sums over the rows.
#' @noRd
get_strata_setup <- function(aux, p) {
  cs <- aux$cohort_sizes
  R <- nrow(cs)
  unit_row <- match(aux$dt_inv[, G], cs[, G])
  if (allNA(p$covariatesvar)) {
    unit_x <- rep(1L, aux$id_size)
  } else {
    unit_x <- GRP(aux$covariates, sort = TRUE)$group.id
  }
  S <- max(unit_x)
  unit_k <- unit_row + (unit_x - 1L) * R
  n_rs <- matrix(tabulate(unit_k, R * S), R, S)
  strata <- if (allNA(p$covariatesvar)) NULL else GRP(aux$covariates, sort = TRUE)$groups
  list(R = R, S = S, first = ming(cs[, G]), unit_k = unit_k, n_rs = n_rs,
       pn = rbind(0, col_cumsum(n_rs)), strata = as.data.table(strata))
}

#' The cells of one outcome from the stratified means.
#'
#' A cell is the DiD within each stratum, averaged with the stratum shares of
#' the treated cohort,
#' \deqn{ATT(g, t) = \sum_x \pi_{gx} [\Delta\bar Y_{gx} - \Delta\bar Y_{Cx}],}
#' where `C` is the control set of `get_control_range()`. This equals
#' `control_type = "reg"` with one dummy for each stratum. The cells follow
#' the rules of `estimate_gtatt_outcome()`: the same base periods, the same
#' cells skipped, and the same order.
#'
#' @param y the outcome, a list of one vector per period.
#' @param sx the output of `get_strata_setup()`.
#' @return a list: `gt`, `att`, and `inf_func`, a `strata_inf` object that
#'   stores no influence function per cell (see `lin_inf()`).
#' @noRd
estimate_gtatt_outcome_strata <- function(y, sx, aux, p) {
  R <- sx$R
  S <- sx$S
  TT <- length(aux$time_periods)

  # the sums of the outcome by group and period, and their prefix sums over the rows
  sum_y <- vapply(seq_len(TT), function(tt) tabulate_sum(sx$unit_k, y[[tt]], R * S), numeric(R * S))
  sum_y <- matrix(sum_y, R * S, TT)
  py <- rbind(0, col_cumsum(matrix(sum_y, R, S * TT)))

  # every cohort and period, first loop t then g, as in estimate_gtatt_outcome()
  treated <- which(is.finite(sx$first))
  cells <- CJ(t = aux$time_periods, r = treated, sorted = FALSE)
  setorder(cells, t, r)
  cells[, first := sx$first[r]]
  cells[, b := get_base_period(first, t, p)]
  cells <- cells[t != b & b %in% aux$time_periods]
  event_time <- cells[, t - first]
  if (!is.na(p$exper$only_est_min)) cells <- cells[event_time >= p$exper$only_est_min]
  event_time <- cells[, t - first]
  if (!is.na(p$exper$only_est_max)) cells <- cells[event_time <= p$exper$only_est_max]

  # the control cohorts: rows ra to rb, less the treated cohort if it is in range
  range <- get_control_range(cells$first, cells$t, cells$b, aux, p)
  cells[, ra := findInterval(range$min, sx$first, left.open = TRUE) + 1L]
  cells[, rb := findInterval(range$max, sx$first)]
  cells[, excl := r >= ra & r <= rb]

  parts <- strata_cell_parts(cells, sx, sum_y, py)
  cells[, `:=`(att = parts$att, n_g = parts$n_g, n_c = parts$n_c, overlap = parts$overlap)]

  # the rules of the 2x2 path: no treated or no control unit, then a treated
  # stratum with no control unit (a coefficient of the regression is NA), then
  # a group of fewer than 2 units
  cells <- cells[n_g > 0 & n_c > 0]
  if (any(!cells$overlap)) {
    warning(sum(!cells$overlap), " group-time(s) skipped: a stratum of the treated cohort has no control unit")
    cells <- cells[overlap == TRUE]
  }
  small <- cells[, n_g < 2 | n_c < 2]
  if (any(small)) {
    warning(sum(small), " group-time(s) skipped: a group has fewer than 2 effective units, so the variance is not estimable")
    cells <- cells[!small]
  }
  if (nrow(cells) == 0) stop("no valid group-times att to compute")

  G <- aux$cohort_sizes[, G][cells$r]
  gt <- data.table(G = G, time = as.integer(cells$t))
  att <- matrix(cells$att, ncol = 1, dimnames = list(paste0(G, ".", cells$t), NULL))
  inf_func <- structure(list(cells = cells[, .(r, t, b, ra, rb, excl, att, n_g, n_c)],
                             y = y, sx = sx, sum_y = sum_y, py = py, N = aux$id_size,
                             cohorts = aux$cohort_sizes[, G], cluster = aux$cluster),
                        class = "strata_inf")
  list(gt = gt, att = att, inf_func = inf_func)
}

#' The stratum parts of a set of cells.
#'
#' @param cells a table with the treated row `r`, the periods `t` and `b`, and
#'   the control rows `ra`, `rb`, `excl`.
#' @param keep_strata keep the `m x S` matrices, else only the vectors.
#' @return a list: the vectors `att`, `n_g`, `n_c`, and `overlap` (every
#'   treated stratum has a control unit), and with `keep_strata` the `m x S`
#'   matrices `n_gx` (treated units), `n_cx` (control units), `d` (the change of
#'   the treated), and `c` (the change of the controls).
#' @noRd
strata_cell_parts <- function(cells, sx, sum_y, py, keep_strata = FALSE) {
  # chunks of about a million stratum cells keep the index vectors small
  size <- max(1L, floor(1e6 / sx$S))
  chunks <- split(seq_len(nrow(cells)), ceiling(seq_len(nrow(cells)) / size))
  out <- lapply(chunks, function(i) strata_cell_parts_chunk(cells[i], sx, sum_y, py, keep_strata))
  vec <- c("att", "n_g", "n_c", "overlap")
  res <- lapply(setNames(vec, vec), function(v) unlist(lapply(out, `[[`, v), use.names = FALSE))
  if (keep_strata) {
    mat <- c("n_gx", "n_cx", "d", "c")
    res <- c(res, lapply(setNames(mat, mat), function(v) do.call(rbind, lapply(out, `[[`, v))))
  }
  res
}

#' @noRd
strata_cell_parts_chunk <- function(cells, sx, sum_y, py, keep_strata) {
  R <- sx$R
  S <- sx$S
  m <- nrow(cells)
  xs <- rep(seq_len(S), each = m)
  r <- rep(cells$r, S)
  ra <- rep(cells$ra, S)
  rb <- rep(cells$rb, S)
  excl <- rep(cells$excl, S)
  k <- r + (xs - 1L) * R

  n_gx <- sx$n_rs[cbind(r, xs)]
  n_cx <- sx$pn[cbind(rb + 1L, xs)] - sx$pn[cbind(ra, xs)] - excl * n_gx
  # the sum of the controls at a period: the prefix sums of the range, less the treated
  csum <- function(tt) {
    tt <- rep(tt, S)
    col <- xs + (tt - 1L) * S
    py[cbind(rb + 1L, col)] - py[cbind(ra, col)] - excl * sum_y[cbind(k, tt)]
  }
  d <- (sum_y[cbind(k, rep(cells$t, S))] - sum_y[cbind(k, rep(cells$b, S))]) / n_gx
  cc <- (csum(cells$t) - csum(cells$b)) / n_cx

  n_gx <- matrix(n_gx, m, S)
  n_cx <- matrix(n_cx, m, S)
  d <- matrix(d, m, S)
  cc <- matrix(cc, m, S)
  n_g <- rowSums(n_gx)
  # a stratum with no treated unit has no weight in the cell
  gap <- ifelse(n_gx > 0, n_gx * (d - cc), 0)
  out <- list(att = rowSums(gap) / n_g, n_g = n_g, n_c = rowSums(n_cx),
              overlap = rowSums(n_gx > 0 & n_cx == 0) == 0)
  if (keep_strata) out <- c(out, list(n_gx = n_gx, n_cx = n_cx, d = d, c = cc))
  out
}

#' The cumulative sums of the columns of a matrix.
#' @noRd
col_cumsum <- function(x) {
  if (nrow(x) == 1L) return(x)
  apply(x, 2, cumsum)
}

# the influence function without a column per cell ------------------------------

#' The coefficients of the influence function of one linear combination.
#'
#' For the cell of the treated cohort g, a unit i of the cohort in stratum x
#' has the influence `(N / n_g) infl_g (dY_i - dY_Cx - ATT)`, and a control unit
#' j in stratum x has `-N [pi_gx / n_Cx + (infl_C - 1) / n_C] (dY_j - dY_Cx)`.
#' These are the terms of the regression path of `estimate_did_bp()` with one
#' dummy for each stratum, with its small-group inflation `infl`. The influence
#' of a unit is then linear in its outcomes, with coefficients that depend only
#' on its group, so the function builds the coefficients by group and period.
#' The control coefficients cover a range of rows,
#' so they go through a difference array over the rows.
#'
#' @param obj a `strata_inf` object.
#' @param idx,w the cells of the combination and their weights.
#' @param wm an optional weight on the group means: a table with the group `k`,
#'   the period `tt`, and `w`.
#' @return a list: `A`, the coefficient on the outcome by group and period
#'   (a `K x TT` matrix), and `B`, the constant by group. They read no unit
#'   data, so the moments of the groups give the variance (`strata_vcov`).
#' @noRd
strata_coef <- function(obj, idx, w, wm = NULL) {
  sx <- obj$sx
  R <- sx$R
  S <- sx$S
  K <- R * S
  TT <- ncol(obj$sum_y)
  N <- obj$N
  A <- numeric(K * TT)       # the coefficient on the outcome, by group and period
  B <- numeric(K)            # the constant, by group
  DA <- numeric((R + 1) * S * TT)
  DB <- numeric((R + 1) * S)

  if (length(idx) > 0) {
    cs <- obj$cells[idx]
    pr <- strata_cell_parts(cs, sx, obj$sum_y, obj$py, keep_strata = TRUE)
    m <- nrow(cs)
    xs <- rep(seq_len(S), each = m)
    k <- rep(cs$r, S) + (xs - 1L) * R
    t_ <- rep(cs$t, S)
    b_ <- rep(cs$b, S)
    cx <- as.vector(pr$c)

    # the treated cohort, in each stratum with a treated unit
    a <- rep(w * N * sqrt(cs$n_g / (cs$n_g - 1)) / cs$n_g, S)
    has_g <- as.vector(pr$n_gx) > 0
    A <- add_at(A, c(k + (t_ - 1L) * K, k + (b_ - 1L) * K)[c(has_g, has_g)], c(a, -a)[c(has_g, has_g)])
    B <- add_at(B, k[has_g], (-a * (cx + rep(cs$att, S)))[has_g])

    # the control cohorts, rows ra to rb in each stratum with a control unit
    infl_c <- sqrt(cs$n_c / (cs$n_c - 1))
    q <- -rep(w, S) * N * (as.vector(pr$n_gx / cs$n_g / pr$n_cx) + rep((infl_c - 1) / cs$n_c, S))
    has_c <- as.vector(pr$n_cx) > 0
    q[!has_c] <- 0
    cx[!has_c] <- 0
    ra <- rep(cs$ra, S)
    rb1 <- rep(cs$rb, S) + 1L
    da <- function(row, tt) row + (xs - 1L) * (R + 1L) + (tt - 1L) * (R + 1L) * S
    DA <- add_at(DA, c(da(ra, t_), da(rb1, t_), da(ra, b_), da(rb1, b_)), c(q, -q, -q, q))
    db <- function(row) row + (xs - 1L) * (R + 1L)
    DB <- add_at(DB, c(db(ra), db(rb1)), c(-q * cx, q * cx))
    # the treated cohort is not its own control
    ex <- rep(cs$excl, S) & has_c
    A <- add_at(A, c(k + (t_ - 1L) * K, k + (b_ - 1L) * K)[c(ex, ex)], c(-q, q)[c(ex, ex)])
    B <- add_at(B, k[ex], (q * cx)[ex])
  }

  # a weight on the group means: (N / n_k) (Y_it - M_kt)
  if (!is.null(wm) && nrow(wm) > 0) {
    n_k <- as.vector(sx$n_rs)[wm$k]
    v <- wm$w * N / n_k
    A <- add_at(A, wm$k + (wm$tt - 1L) * K, v)
    B <- add_at(B, wm$k, -v * obj$sum_y[cbind(wm$k, wm$tt)] / n_k)
  }

  A <- A + as.vector(col_cumsum(matrix(DA, R + 1L, S * TT))[seq_len(R), , drop = FALSE])
  B <- B + as.vector(col_cumsum(matrix(DB, R + 1L, S))[seq_len(R), , drop = FALSE])
  return(list(A = matrix(A, K, TT), B = B))
}

#' The influence function of one linear combination on the strata path.
#'
#' The influence of a unit in group k is `B_k + sum_t A_kt Y_it`.
#'
#' @param obj a `strata_inf` object.
#' @param cf the coefficients of `strata_coef()`.
#' @return the influence function, one value per unit.
#' @noRd
strata_unit_eval <- function(obj, cf) {
  A <- cf$A
  unit_k <- obj$sx$unit_k
  # read the outcomes once, in the periods with a coefficient
  psi <- cf$B[unit_k]
  for (tt in which(colSums(A != 0) > 0)) {
    psi <- psi + A[unit_k, tt] * obj$y[[tt]]
  }
  return(psi)
}

#' Add the values `val` at the positions `idx` of `vec`, duplicates summed.
#' @noRd
add_at <- function(vec, idx, val) {
  if (length(idx) == 0) return(vec)
  vec + tabulate_sum(idx, val, length(vec))
}

# linear combinations of the cells ----------------------------------------------

#' Linear combinations of the cells of the strata path
#'
#' Estimates targets that are linear in the cells of
#' `fastdid(control_type = "strata", full = TRUE)`, and in the means of the
#' outcome by cohort, stratum, and period, with their influence functions.
#' It is `double_did()` with `w_cell` and `w_mean` on the first stage of the
#' call with its units, so it can also return the influence functions. The
#' weights are fixed.
#'
#' @param result the output of `fastdid(control_type = "strata", full = TRUE)`.
#' @param w_cell a data.table with the columns `target`, the cohort columns of
#'   the call (`cohortvar` and `cohortvar2`), the period column (`timevar`),
#'   and `w`, all on the scale of the data. A weight on a cell before the first
#'   event of its cohort has no effect: that cell is zero by no anticipation.
#' @param w_mean an optional data.table with the same columns, and the columns
#'   of `covariatesvar` if the call has strata: the weight of each target on the
#'   mean of a cohort and a stratum at a period.
#' @param outcome the outcome, a name or a position.
#' @param return_if if `TRUE`, also return the influence functions, one column
#'   per target, with the convention `estimate - truth = mean(psi)`.
#' @return a data.table with `target`, `estimate`, and `se`; with `return_if`,
#'   a list of that table and the matrix `inf_func`.
#' @examples
#' dt <- sim_did(1e+03, 5, seed = 1)$dt
#' res <- fastdid(dt, "time", "G", "unit", "y", control_type = "strata", full = TRUE)
#' w <- data.table::data.table(target = "sum", G = 3, time = 3:4, w = 1)
#' combine_cells(res, w)
#' @importFrom collapse GRP
#' @export
combine_cells <- function(result, w_cell, w_mean = NULL, outcome = 1, return_if = FALSE) {
  fs <- if (inherits(result, "fastdid_result")) result$first_stage[[outcome]] else NULL
  if (is.null(fs) || !inherits(fs$unc, "strata_inf")) {
    stop("combine_cells needs the output of fastdid(control_type = \"strata\", full = TRUE).")
  }
  p <- second_stage_params(fs$call, list(event_specific = FALSE))
  out <- run_double_did(fs, p, w_cell, w_mean)
  res <- out$result[, .(target, estimate, se)]
  if (return_if) return(list(estimates = res, inf_func = out$inf_func))
  return(res)
}

validate_argument <- function(dt, p) {
  if (!p$validate) {
    return(NULL)
  }

  dt_names <- names(dt)

  # release p
  for (name in names(p)) {
    assign(name, p[[name]])
  }

  name_message <- "__ARG__ must be a character scalar and a name of a column from the dataset."
  check_set_arg(timevar, unitvar, cohortvar, "match", .choices = dt_names, .message = name_message, .up = 1)

  covariate_message <- "__ARG__ must be NA or a character vector which are all names of columns from the dataset."
  check_set_arg(varycovariatesvar, covariatesvar, outcomevar,
    "NA | multi match",
    .choices = dt_names, .message = covariate_message, .up = 1
  )

  checkvar_message <- "__ARG__ must be NA or a character scalar if a name of columns from the dataset."
  check_set_arg(weightvar, clustervar, "NA | match", .choices = dt_names, .message = checkvar_message, .up = 1)

  check_set_arg(control_option, double_control_option, "match", .choices = c("both", "never", "notyet"), .up = 1) # kinda bad names since did's notyet include both notyet and never
  check_set_arg(control_type, "match", .choices = c("ipw", "reg", "dr", "strata"), .up = 1)
  check_set_arg(base_period, "match", .choices = c("varying", "universal"), .up = 1)
  check_arg(copy, validate, boot, allow_unbalance_panel, cband, parallel, add_base_period, "scalar logical", .up = 1)
  check_arg(anticipation, anticipation2, alpha, "scalar numeric", .up = 1)
  
  if (anticipation < 0) {
    stop("anticipation must be non-negative (>= 0), got: ", anticipation)
  }
  if (anticipation2 < 0) {
    stop("anticipation2 must be non-negative (>= 0), got: ", anticipation2)
  }

  if (!is.na(balanced_event_time)) {
    if (result_type != "dynamic") {
      stop("balanced_event_time is only meaningful with result_type == 'dynamic'")
    }
    check_arg(balanced_event_time, "numeric scalar", .up = 1)
    if (balanced_event_time < 0) {
      stop("balanced_event_time must be non-negative (>= 0), got: ", balanced_event_time)
    }
  }

  if (add_base_period == TRUE) {
    if (!result_type %in% c("dynamic", "dynamic_event")) {
      stop("add_base_period is only possible with result_type == 'dynamic' or 'dynamic_event'")
    }
  }

  # the effect model of the second stage
  check_set_arg(effect_model, "os formula | match", .choices = c("parallel", "unrestricted"), .up = 1)
  check_set_arg(effect_fit, "match", .choices = c("separate", "joint", "ordered", "state"), .up = 1)
  if (effect_kind != "parallel") {
    if (allNA(cohortvar2)) {
      stop("effect_model needs multiple events: set cohortvar2.")
    }
    if (!event_specific) {
      stop("effect_model needs event_specific = TRUE.")
    }
    if (base_period != "universal") {
      stop("effect_model needs base_period = 'universal'. a varying base period makes the pre-period cells short differences.")
    }
    if (double_control_option != "both" || control_option == "notyet") {
      warning("effect_model does not restrict the fit set: double_control_option and control_option = 'notyet' do not apply to the second stage.")
    }
  }
  if (effect_fit != "separate") {
    if (effect_kind != "formula") {
      stop("effect_fit = '", effect_fit, "' needs a formula in effect_model.")
    }
  }
  if (effect_fit %in% c("ordered", "state") && anticipation != anticipation2) {
    stop("effect_fit = '", effect_fit, "' models ordered events, so anticipation and anticipation2 must be equal.")
  }
  if (result_type == "dynamic_event" && !effect_fit %in% c("ordered", "state")) {
    stop("result_type 'dynamic_event' needs effect_fit = 'ordered' or 'state'.")
  }

  # a multi-valued treatment: one level per cohort column
  if (!allNA(exper$event_level)) {
    if (!effect_fit %in% c("ordered", "state")) {
      stop("event_level needs effect_fit = 'ordered' or 'state'.")
    }
    if (!is.numeric(exper$event_level) || anyNA(exper$event_level) || length(exper$event_level) != 1L + length(cohortvar2)) {
      stop("event_level must be a numeric vector with one level for cohortvar and one for each column of cohortvar2.")
    }
    # the other result types read the target event from the first cohort column
    if (result_type != "dynamic_event" && is.na(exper$aggregate_scheme)) {
      stop("event_level needs result_type = 'dynamic_event' or an aggregate_scheme.")
    }
  }
  
  # Validate only_est_min / only_est_max
  has_est_min <- !is.na(exper$only_est_min)
  has_est_max <- !is.na(exper$only_est_max)
  if (has_est_min || has_est_max) {
    if (result_type != "dynamic") {
      stop("only_est_min/only_est_max can only be used with result_type == 'dynamic'")
    }
    if (!allNA(cohortvar2)) {
      stop("only_est_min/only_est_max cannot be used with double DiD (cohortvar2)")
    }
    if (has_est_min && (!is.numeric(exper$only_est_min) || length(exper$only_est_min) != 1))
      stop("only_est_min must be a numeric scalar")
    if (has_est_max && (!is.numeric(exper$only_est_max) || length(exper$only_est_max) != 1))
      stop("only_est_max must be a numeric scalar")
    if (has_est_min && has_est_max && exper$only_est_min > exper$only_est_max) {
      stop("only_est_min (", exper$only_est_min, ") must be <= only_est_max (", exper$only_est_max, ")")
    }
  }

  # Validate result_type for double DiD
  check_set_arg(result_type, "match", .choices = c("group_time", "time", "group", "simple", "dynamic", "group_group_time", "dynamic_stagger", "dynamic_event"), .up = 1)
  if (result_type %in% c("group_group_time", "dynamic_stagger", "dynamic_event")) {
    if (allNA(cohortvar2)) {
      stop("result_type '", result_type, "' can only be used with double DiD (cohortvar2 must be specified)")
    }
  }
  
  # the strata path reads the means of a balanced panel, with equal unit weights
  if (control_type == "strata") {
    if (allow_unbalance_panel) stop("control_type = 'strata' needs a balanced panel.")
    if (!is.na(weightvar)) stop("control_type = 'strata' does not support weightvar.")
    if (!allNA(varycovariatesvar)) stop("control_type = 'strata' does not support varycovariatesvar.")
    if (!is.na(exper$filtervar) || !is.na(exper$filtervar_post)) stop("control_type = 'strata' does not support filtervar.")
    if (!allNA(cohortvar2) && anticipation != anticipation2) {
      stop("control_type = 'strata' needs anticipation and anticipation2 to be equal.")
    }
  }

  if (allow_unbalance_panel == TRUE && control_type == "dr") {
    stop("fastdid does not support DR when allowing for unbalanced panels.")
  }

  if(allow_unbalance_panel == TRUE & !allNA(varycovariatesvar)){
     stop("fastdid currently only supports time varying covariates when not allowing for unbalanced panels.")
  }
  
  if (any(covariatesvar %in% varycovariatesvar) && !allNA(varycovariatesvar) && !allNA(covariatesvar)) {
    stop("time-varying var and invariant var have overlaps.")
  }
  if (!boot && (!allNA(clustervar) || cband == TRUE)) {
    stop("clustering and uniform confidence interval only available with bootstrap")
  }

  if (parallel) {
    if (.Platform$OS.type != "unix") {
      stop("parallel option only available on unix systems")
    }
    if (!requireNamespace("parallel")) {
      stop("parallel requires the parallel package")
    }
  }

  # varname collision
  varnames <- unlist(p[str_subset(names(p), "var")])
  varnames <- varnames[!is.na(varnames)]
  if (any(duplicated(varnames))) {
    stop("-var arguments can not have duplicated names. (no need to specify cluster on unit-level, it is automatically done.)")
  }
}

validate_dt <- function(dt, p) {
  varnames <- unlist(p[str_ends(names(p), "var")], recursive = TRUE) # get all the argument that ends with "var"
  varnames <- varnames[!varnames %in% c(p$timevar, p$unitvar, p$cohortvar) & !is.na(varnames) & !is.null(varnames)]

  # the confounding events of double did, already renamed to G2 ... GM
  gcol2 <- character(0)
  if (!allNA(p$cohortvar2)) {
    gcol2 <- paste0("G", seq(2L, 1L + length(p$cohortvar2)))
  }

  # screen the confounding cohorts: a missing value silently drops a unit from the
  # control sets, and a fractional value corrupts the cohort labels
  for (col in gcol2) {
    if (!dt[, is.numeric(get(col))]) {
      stop(col, " needs to be numeric.")
    }
    na_units <- dt[is.na(get(col)), unique(unit)]
    if (length(na_units) > 0) {
      warning(length(na_units), " units have a missing value in ", col, ". fastdid drops them.")
      dt <- dt[!unit %in% na_units]
    }
    frac <- dt[!is.infinite(get(col)) & get(col) %% 1 != 0, .N]
    if (frac > 0) {
      stop(col, " must be a whole number or Inf. ", frac, " observations are not.")
    }
  }
  if (length(gcol2) > 0 && nrow(dt) == 0) {
    stop("no observations remain after the confounding cohorts are screened.")
  }

  # a multi-valued treatment: the k-th switch of a unit is its k-th date
  if (!allNA(p$exper$event_level)) {
    validate_level_path(dt, c("G", gcol2), p$exper$event_level)
  } else if (p$effect_fit %in% c("ordered", "state")) { # the k-th occurrence of one event: the dates must increase, and Inf is a suffix
    gcols <- c("G", gcol2)
    for (k in seq_len(length(gcols) - 1)) {
      a <- dt[[gcols[k]]]
      b <- dt[[gcols[k + 1]]]
      ok <- is.infinite(b) | (is.finite(a) & b > a)
      if (any(!ok)) {
        stop("effect_fit = '", p$effect_fit, "' needs g1 < g2 < ... for every unit, with Inf only after every finite date. ",
             dt[!ok, uniqueN(unit)], " units break the order between event ", k, " and event ", k + 1, ".")
      }
    }
  }

  # change to int
  uniquecols <- c("G", "time", "unit", gcol2)
  for (col in uniquecols) {
    if (!dt[, is.numeric(get(col))]) {
      stop(col, " needs to be numeric.")
    }
    dt[!is.infinite(get(col)), c(col) := as.integer(get(col))] # yeah sometimes floating point can be annoying
  }

  raw_unit_size <- dt[, uniqueN(unit)]
  raw_time_size <- dt[, uniqueN(time)]

  # Validate balanced_event_time against actual data
  if (!is.na(p$balanced_event_time)) {
    # Early check: ensure balanced_event_time doesn't exceed max possible event time in data
    max_event_time <- dt[, max(time - G)]
    if (p$balanced_event_time > max_event_time) {
      stop("balanced_event_time (", p$balanced_event_time, 
           ") is larger than the maximum event time in the data (", max_event_time, "). ",
           "Please specify a value between 0 and ", max_event_time, ".")
    }
  }

  # doesn't allow missing value
  if (is.na(p$exper$only_balance_2by2) || !p$exper$only_balance_2by2) {
    for (col in varnames) {
      na_obs <- whichNA(dt[, get(col)])
      if (length(na_obs) != 0) {
        warning("missing values detected in ", col, ", removing ", length(na_obs), " observation.")
        # whichNA returns integer row indices; remove those rows with negative indexing
        dt <- dt[-na_obs]
      }
    }
  }

  if (!allNA(p$covariatesvar) && uniqueN(dt, by = c("unit", p$covariatesvar)) > raw_unit_size) {
    warning("some covariates is time-varying, fastdid only use the first observation for covariates.")
  }

  if (!is.na(p$weightvar) && dt[,.(uniqueN(get(p$weightvar))), by = "unit"] [V1>1,] |> nrow() > 0) {
    stop("weightvar is time-varying, fastdid does not support time-varying weights.")
  }

  if (!is.na(p$weightvar) && nrow(dt[get(p$weightvar) == 0, ] > 0)) {
    stop("some weights are zero.")
  }

  if (!allNA(p$covariatesvar) || !allNA(p$varycovariatesvar)) {
    for (cov in c(p$covariatesvar, p$varycovariatesvar)) {
      if (is.na(cov)) {
        next
      }
      # check covaraites is not constant
      # for time-invariant covariates only the first obs per unit is used, so check variation there;
      # for time-varying covariates variation can come from any observation (within or across units)
      if (cov %in% p$varycovariatesvar) {
        novar <- fnunique(dt[, get(cov)]) == 1
      } else {
        novar <- fnunique(dt[, get(cov)[1], by = "unit"][, V1]) == 1
      }
      if (novar) stop(cov, " have no variation")
      # a stratum can be any value, a regression covariate must be a number
      if (p$control_type != "strata" && !(is.numeric(dt[, get(cov)]) || is.integer(dt[, get(cov)]))) {
        stop(cov, " is not numeric or integer, do not support fixed effects.")
      }
    }
  }

  # check balanced panel
  # check if any is dup
  if (anyDuplicated(dt[, .(unit, time)])) {
    dup_id <- dt[duplicated(dt[, .(unit, time)]), unique(unit)]
    stop(length(dup_id), " units is observed more than once in a period.")
  }

  # check if any is missing
  if (!p$allow_unbalance_panel) {
    unit_count <- dt[, .(count = .N), by = unit]
    
    if (any(unit_count[, count < raw_time_size])) {
      mis_unit <- unit_count[count < raw_time_size]
      warning(nrow(mis_unit), " units is missing in some periods, enforcing balanced panel by dropping them")
      dt <- dt[!unit %in% mis_unit[, unit]]
      
      # Validate we still have data after dropping
      if (nrow(dt) == 0) {
        stop("No observations remain after enforcing balanced panel. Consider setting allow_unbalance_panel = TRUE")
      }
    }
  }

  # drop always_treated units
  if (nrow(dt) > 0) {
    min_time <- dt[, min(time)]
    always_treated <- dt[G <= min_time, unique(unit)]
    if (length(always_treated) > 0) {
      warning(length(always_treated), " units is treated in the first period, dropping them")
      dt <- dt[!unit %in% always_treated]
    }
  }

  # for double did part: check all confounding event columns
  if (!allNA(p$cohortvar2) && nrow(dt) > 0) {
    min_time <- dt[, min(time)]
    M <- 1L + length(p$cohortvar2)
    for(d in 2L:M){
      Gd_col <- paste0("G", d)
      always_treated <- dt[get(Gd_col) <= min_time, unique(unit)]
      if (length(always_treated) > 0) {
        warning(length(always_treated), " units is treated in the first period by event ", d, ", dropping them")
        dt <- dt[!unit %in% always_treated]
      }
    }
  }

  # test is weights 


  return(dt)
}

#' Check the level path of every cohort of a multi-valued treatment.
#'
#' Each cohort column is one event "switch to this level". A unit starts at
#' level 0, so its path is the levels of its finite dates in the order of the
#' dates. Two switches cannot share a date, and a switch must change the level.
#' @param gcols the cohort columns, in the order of `event_level`.
#' @return `NULL`. It stops on the first rule that a cohort breaks.
#' @noRd
validate_level_path <- function(dt, gcols, event_level) {
  cohorts <- unique(dt[, c("unit", gcols), with = FALSE])
  paths <- cohorts[, .(n_unit = .N), by = gcols]
  dates <- as.matrix(paths[, gcols, with = FALSE])
  bad_date <- bad_level <- 0L
  for (i in seq_len(nrow(dates))) {
    fin <- which(is.finite(dates[i, ]))
    if (anyDuplicated(dates[i, fin]) > 0) bad_date <- bad_date + paths[i, n_unit]
    path <- c(0, event_level[fin[order(dates[i, fin])]])
    if (any(diff(path) == 0)) bad_level <- bad_level + paths[i, n_unit]
  }
  if (bad_date > 0) {
    stop("event_level needs one switch per period for every unit. ", bad_date, " units have two events on one date.")
  }
  if (bad_level > 0) {
    stop("event_level needs every switch to change the level, from level 0 before the first switch. ",
         bad_level, " units have a switch to the level that they are at.")
  }
  return(NULL)
}

