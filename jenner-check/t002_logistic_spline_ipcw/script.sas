/* SIMDATA_LGM.sas — IPCW weight modeling section (Section 5.2.1)
   PROC LOGISTIC with natural cubic spline effects for time-varying censoring.
   Models the probability that an untreated patient remains uncensored
   (i.e., has not yet initiated salvage therapy) at each time point.
   The stabilized inverse probability of censoring weights (IPCW) are used
   to create a pseudo-population unaffected by informative censoring.
   Sample data mimics the Taylor et al. prostate cancer simulation. */

/* Sample simulated patient data: subject, time, time0, T, X, S_t,
   S_start (. = never treated), R_t, log_P_t, slope_P_t */
data simdata;
    input subject time time0 T X S_t S_start R_t log_P_t slope_P_t;
    datalines;
1 1 0 0.1 2 0 . 0 0.7135 -1.8086
1 2 1 0.2 2 0 . 0 0.5634 -1.4241
1 3 2 0.3 2 0 . 0 0.2042 -1.1372
1 4 3 0.4 2 0 . 0 0.3246 -0.9181
1 5 4 0.5 2 0 . 0 0.3579 -0.7476
1 6 5 0.6 2 0 . 0 0.2475 -0.6127
1 7 6 0.7 2 0 . 0 -0.2098 -0.5043
1 8 7 0.8 2 0 . 0 0.2818 -0.4161
1 9 8 0.9 2 0 . 0 -0.2456 -0.3435
1 10 9 1.0 2 0 . 0 -0.012 -0.2831
2 1 0 0.1 1 0 . 0 2.5494 -1.8738
2 2 1 0.2 1 0 . 0 2.2423 -1.4616
2 3 2 0.3 1 0 . 0 2.1983 -1.1539
2 4 3 0.4 1 0 . 0 1.8343 -0.919
2 5 4 0.5 1 0 . 0 2.4615 -0.7362
2 6 5 0.6 1 0 . 0 1.8539 -0.5915
2 7 6 0.7 1 0 . 0 2.0965 -0.4753
2 8 7 0.8 1 0 . 0 2.2088 -0.3807
2 9 8 0.9 1 0 . 0 1.7458 -0.3029
2 10 9 1.0 1 0 . 0 1.6927 -0.2382
3 1 0 0.1 3 0 . 0 2.9319 -1.4236
3 2 1 0.2 3 0 . 0 2.7446 -0.7877
3 3 2 0.3 3 0 . 0 2.2527 -0.313
3 4 3 0.4 3 0 . 0 2.9397 0.0493
3 5 4 0.5 3 0 . 0 2.4597 0.3314
3 6 5 0.6 3 0 . 0 2.5767 0.5546
3 7 6 0.7 3 0 . 0 2.7699 0.7339
3 8 7 0.8 3 0 . 0 2.5625 0.8798
3 9 8 0.9 3 0 . 0 2.9482 0.9999
3 10 9 1.0 3 0 . 0 3.2537 1.0997
4 1 0 0.1 3 0 . 0 0.2598 -2.0818
4 2 1 0.2 3 0 . 0 -0.0333 -1.2583
4 3 2 0.3 3 0 . 0 0.209 -0.6436
4 4 3 0.4 3 0 . 0 0.1314 -0.1744
4 5 4 0.5 3 0 . 0 -0.0861 0.1908
4 6 5 0.6 3 0 . 0 0.2915 0.4799
4 7 6 0.7 3 0 . 0 0.0336 0.7121
4 8 7 0.8 3 0 . 0 -0.1752 0.901
4 9 8 0.9 3 0 . 0 0.7259 1.0565
4 10 9 1.0 3 0 . 0 0.1126 1.1858
5 1 0 0.1 1 0 . 0 0.5042 -2.7567
5 2 1 0.2 1 0 . 0 0.3092 -2.323
5 3 2 0.3 1 0 . 0 0.0401 -1.9993
5 4 3 0.4 1 0 . 0 0.2117 -1.7522
5 5 4 0.5 1 0 . 0 -0.225 -1.5598
5 6 5 0.6 1 0 . 0 -0.2686 -1.4076
5 7 6 0.7 1 0 . 0 -0.5923 -1.2853
5 8 7 0.8 1 0 . 0 -0.2831 -1.1858
5 9 8 0.9 1 0 . 0 -1.054 -1.1039
5 10 9 1.0 1 0 . 0 -0.3383 -1.0358
;
run;

/* Derive experiment structure and treatment status */
data long2; set simdata;
    j = time;
    SADT = S_t;
    log_P_j = log_P_t;
    slope_P_j = slope_P_t;
    X_j = X;
run;

/* Restrict to control (untreated) group for censoring model */
data censor; set long2;
    where SADT=0;
    C=0;
    if S_start ne . and S_start = time then C=1;
    if S_start ne . and S_start < time then delete;
run;

/* Baseline numerator model for IPCW stabilization
   Models probability of remaining uncensored using baseline covariates */
proc logistic data=censor;
    effect timespl=spline(time / naturalcubic details knotmethod=percentiles(4));
    effect Pspl=spline(log_P_j / naturalcubic details knotmethod=percentiles(3));
    class X_j / param=ref ref=first;
    model C = timespl Pspl X_j;
    output out=model0 (keep=subject time pC_0) p=pC_0;
run;

proc means data=model0 mean min max maxdec=4;
    var pC_0;
    title "Summary of IPCW Numerator Probabilities";
run;
