library(survival)
library(dplyr)

# ============================================================
# Data format:
#   data      : data.frame containing survival, treatment, and gene columns
#   gene_cols : integer indices or character names of gene columns
#               e.g. 4:ncol(data) or c(4,5,10) or c("GENE1","GENE2")
#   time_var  : column name for survival time      (string)
#   event_var : column name for event indicator    (string, 1=event 0=censored)
#   trt_var   : column name for treatment variable (string, 1=trt 0=control)
# ============================================================


# ------------------------------------------------------------
# HELPER: resolve gene_cols b

.resolve_genes <- function(data, gene_cols) { if (is.numeric(gene_cols)) colnames(data)[gene_cols] else gene_cols }

# ------------------------------------------------------------ # HELPER: fit Cox interaction model for one gene 
# g is gene name (character), passed as first arg by lapply 
# ------------------------------------------------------------ 
.fit_interaction <- function(g, data, time_var, event_var, trt_var) { 
  df <- data.frame( 
    time = data[[time_var]], 
    event = data[[event_var]], 
    treatment = data[[trt_var]], 
    gene = data[[g]] 
    )
  warn_msg <- NULL 
  fit <- tryCatch( 
    withCallingHandlers( 
      coxph(Surv(time, event) ~ gene + treatment + gene:treatment, data = df), 
      warning = function(w) { 
        warn_msg <<- conditionMessage(w) 
        invokeRestart("muffleWarning") 
        } 
      ), 
    error = function(e) NULL )
  if (is.null(fit)) { 
    return(data.frame(gene = g, coef_int = NA, hr_int = NA, 
                      se_int = NA, pvalue = NA, 
                      converge_warn = "model error", stringsAsFactors = FALSE)) 
  }
  coef_mat <- summary(fit)$coefficients
  int_row <- grep(":", rownames(coef_mat), value = TRUE) 
  if (length(int_row) == 0) { 
    return(data.frame(gene = g, coef_int = NA, hr_int = NA, 
                      se_int = NA, pvalue = NA, 
                      converge_warn = "no interaction term", 
                      stringsAsFactors = FALSE)) 
  }
  s <- coef_mat[int_row[1], ]
  data.frame(gene = g, 
             coef_int = s["coef"], 
             hr_int = s["exp(coef)"], 
             se_int = s["se(coef)"], 
             pvalue = s["Pr(>|z|)"], 
             converge_warn = ifelse(is.null(warn_msg), NA_character_, warn_msg), 
             stringsAsFactors = FALSE) 
  }
cox_onestep_scan <- function(data, gene_cols,
         time_var  = "time",
         event_var = "event",
         trt_var   = "treatment",
         method    = "BH",
         alpha     = 0.05) {
  
  gene_cols <- .resolve_genes(data, gene_cols)
  
  results <- bind_rows(lapply(gene_cols, .fit_interaction,
                              data      = data,
                              time_var  = time_var,
                              event_var = event_var,
                              trt_var   = trt_var))
  
  results$p_adjusted  <- p.adjust(results$pvalue, method = method)
  results$significant <- results$p_adjusted < alpha
  results <- results[order(results$pvalue), ]
  
  message(sprintf(
    "[One-step | %s] Genes tested: %d  |  Significant (adj-p < %.2f): %d",
    method, nrow(results), alpha, sum(results$significant, na.rm = TRUE)
  ))
  return(results)
}