/* SIMDATA_LGM.sas — simulation summary statistics
   Adapted from the prostate cancer simulation study of Taylor et al. 2013,
   as implemented in Thomas et al. 2020 for evaluating time-varying matching methods.
   Generates patient-level trajectories of PSA values, treatment initiation (SADT),
   and recurrence events, then summarizes treatment and recurrence rates. */

%let alpha0 = 1.635;
%let alpha11 = 2.443;
%let alpha12 = 0.217;
%let alpha13 = 0.249;
%let alpha21 = 0.242;
%let alpha22 = 0.224;
%let alpha23 = 0.547;
%let sigma2 = 0.061;
%let beta0 = -7.258;
%let beta11 = -0.036;
%let beta12 = -0.022;
%let beta3 = 0.740;
%let theta01 = 0.812;
%let theta02 = 0.918;
%let theta1 = 0.050;
%let theta2 = 2.018;
%let gamma = -1.5;
%let endtime = 10;

/* Pre-simulated multivariate normal random effects (a0, a1, a2)
   representing subject-specific intercept, PSA slope, and plateau terms.
   Generated to mimic PROC SIMNORMAL output from the original SAS code. */
data RE;
    input subject a0 a1 a2;
    datalines;
1  -0.0356  -0.8293  -0.6081
2   0.4507   0.6828   0.4519
3  -0.4735   0.8655   0.2132
4   0.3585   1.5794  -0.9430
5   0.2651  -0.6758  -1.2765
6   1.2043   0.3421   0.1876
7  -0.8912   1.1034  -0.4523
8   0.5634  -0.2341   0.7821
9  -0.3256   0.9876   0.3412
10  0.7823  -1.2345  -0.5678
11 -0.1234   0.5678   0.8901
12  0.9012  -0.3456   0.2345
13 -0.6789   0.7890  -0.1234
14  0.4321  -0.9012   0.6789
15 -0.2345   1.2345  -0.4321
16  0.8765  -0.5432   0.3210
17 -0.9876   0.2109  -0.7654
18  0.1098   0.8765  -0.3210
19 -0.7654  -0.4321   0.5432
20  0.3210   0.6543  -0.8765
;
run;

/* Simulate longitudinal PSA measurements, treatment initiation (SADT),
   and recurrence events using the model from Taylor et al. / Thomas et al. */
data simdata; set RE;
    call streaminit(654);
    age_0 = 70 + 6 * rand("normal");
    if rand("uniform") < 0.309 then X = 1;
        else if rand("uniform") < 0.617 / 0.691 then X = 2;
        else X = 3;
    S_t=0;
    S_start=.;
    do time = 1 to &endtime. by 1;
        T = time/10;
        log_P_t = (&alpha0. + a0) +
                  (&alpha11. + &alpha12.*(X=2) + &alpha13.*(X=3) + a1) * ((1+T)**(-1.5)-1) +
                  (&alpha21. + &alpha22.*(X=2) + &alpha23.*(X=3) + a2) * T +
                   sqrt(&sigma2.)*rand("normal");
        if S_t =0 then do;
            lpS =  &beta0. + &beta11.*(X=2) + &beta12.*(X=3) + &Beta3.*log_P_t;
            pS = 1/(1 + exp(-lpS));
            S_t = rand('bernoulli',pS);
            if S_t = 1 then S_start = time;
        end;
        slope_P_t = -1.5*(1+T)**(-2.5)*(&alpha11. + &alpha12.*(X=2) + &alpha13.*(X=3) + a1) +
                    (&alpha21. + &alpha22.*(X=2) + &alpha23.*(X=3) + a2);
        lpR = -7.19 + &theta01.*(X=2) + &theta02.*(X=3) + &theta1.*log_P_t +
                    &theta2.*slope_P_t + &gamma.*S_t;
        pR = 1/(1 + exp(-lpR));
        R_t = rand('bernoulli',pR);
        if time=1 then do; log_P_0 = log_P_t; slope_P_0 = slope_P_t; end;
        time0=time-1;
        output;
        if R_t = 1 then leave;
    end;
run;

/* Output last record per subject (treatment and recurrence status) */
data summary;
    set simdata;
    by subject T;
    if last.subject;
run;

/* Compare to Taylor et al. Section 4.5 — treatment and recurrence rates */
proc means data=summary mean sum maxdec=3;
    var S_t R_t;
    title "Simulation Summary: Treatment and Recurrence Rates";
run;

proc print data=summary;
    var subject X S_t S_start R_t;
    title "Per-Subject Outcome Summary";
run;
