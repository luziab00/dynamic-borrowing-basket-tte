## =============================================================================
## analysis/interim_analysis.R
##
## Interim analysis of the overall (pooled) treatment effect.
##
##   interim_analysis_overall()  Log-rank test at half of the planned events
##                               (0.875 N); used in simulation/run_simulation.R.
## =============================================================================

interim_analysis_overall <- function(df, alpha=0.05, FN.p=0.875) {
  df_interim<-df%>%select(X_Treat)

  FN<-dim(df)[1]*FN.p

  n.interim_event <- FN / 2
  TT.interim <- unlist(df$TT) %>% sort() %>% .[n.interim_event]

  df_interim <- df %>%
    mutate(
      event_interim = ifelse(TT <= TT.interim, 1, 0),
      OS_interim = ifelse(event_interim == 0, OS - (TT - TT.interim), OS)
    ) %>%
    filter(OS_interim >= 0)

  surv_diff <- survdiff(Surv(OS_interim, event_interim) ~ X_Treat, data = df_interim)
  LR.interim<-calculate_z_value(surv_diff)

  design <- getDesignGroupSequential(
    sided = 1,
    alpha = alpha,
    informationRates = c(0.5, 1),
    typeOfDesign = "OF"
  )

  critical_value.interim <- - design$criticalValues[1]
  stop_trial<-critical_value.interim > LR.interim
  if (stop_trial){
    return(
      list(
        stop_trial = critical_value.interim > LR.interim,
        time_stop=TT.interim,
        N=dim(df_interim)[1],
        N_events=sum(df_interim$event_interim)
      )
    )
  } else {
    return(
      list(
        stop_trial = critical_value.interim > LR.interim,
        time_stop=max(df$TT),
        N=dim(df)[1],
        N_events=sum(df$event)
      )
    )
  }
}
