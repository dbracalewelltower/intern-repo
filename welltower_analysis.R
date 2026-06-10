######################################################################
##  WELLTOWER IL OCCUPANCY MODEL -- single clean analysis pipeline
##  -------------------------------------------------------------
##  0 setup | 1 build sample | 2 summaries(+LaTeX) | 3 instrument
##  screening (one-by-one + group + LASSO) | 4 ONE unified estimator
##  (FE-OLS + IV + diagnostics) | 5 single LaTeX results table |
##  6 performance scoring + pricing rules (recommendations)
##
##  Engine: fixest (FE + IV + robust SE + LaTeX in one object).
##  Expected numbers (validated externally) are inline as  # ==>
######################################################################

## ----------------------------- 0. SETUP ---------------------------
need <- c("dplyr","fixest","glmnet","knitr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("install.packages(c(",
                       paste(sprintf('"%s"', miss), collapse=", "), "))")
suppressPackageStartupMessages({library(dplyr); library(fixest); library(glmnet); library(knitr)})
OUTDIR <- "tex_out"; dir.create(OUTDIR, showWarnings = FALSE)

load("quarterly.RData")          # adjust path; provides object `dynamic_IL1_data`
raw <- dynamic_IL1_data

## ------------------- 1. BUILD ESTIMATION SAMPLE -------------------
## One central variable map. Instruments + screening candidates are all here.
V <- list(
  occ="OCCUPANCY_Quarterly_Avg", price="REVPOUD_Quarterly_Avg",
  cap="Total_Units_Beds_Quarterly_Avg", il="IL_UNITS_IN_SERVICE_Quarterly_Avg",
  inc="DT05min.B19013_001E_YEAR-7", rent="DT05min.B25064_001E_YEAR-7",
  hu ="DT05min.B25001_001E_YEAR-7", rpop="DT05min.B25008_003E_YEAR-7",
  ## instruments / screening candidates
  mhv05="DT05min.B25077_001E_YEAR-7", mhv10="DT10min.B25077_001E_YEAR-7",
  mhv12="DT12min.B25077_001E_YEAR-7", inc_pc="DT05min.B19301_001E_YEAR-7",
  earn="DT05min.B20002_001E_YEAR-7", cinc="DT05min.B19049_004E_YEAR-7",   # 45-64 "child income"
  sinc="DT05min.B19049_005E_YEAR-7",                                       # 65+ income
  sa=paste0("DT05min.B19037_0",66:69,"E_YEAR-7"),
  meals=c("DT05min.B25055_009E_YEAR-7","DT05min.B25055_012E_YEAR-7")
)
stopifnot(all(unlist(V) %in% names(raw)))
poslog <- function(x) ifelse(!is.na(x) & x > 0, log(x), NA_real_)

dat <- raw %>%
  transmute(
    PROPERTY, STATE, CITY, YEAR, QUARTER,
    time_id = interaction(YEAR, QUARTER, drop=TRUE, lex.order=TRUE),
    occ_raw = .data[[V$occ]],
    Price=.data[[V$price]], Cap=.data[[V$cap]], IL=.data[[V$il]],
    Inc=.data[[V$inc]], Rent=.data[[V$rent]], HUnits=.data[[V$hu]], RPop=.data[[V$rpop]],
    MHV12=.data[[V$mhv12]], ChildInc=.data[[V$cinc]],
    senior_num = rowSums(across(all_of(V$sa))),
    meals_num  = rowSums(across(all_of(V$meals))),
    ## screening candidates (kept as logs; NA if <=0)
    z_mhv05=poslog(.data[[V$mhv05]]), z_mhv10=poslog(.data[[V$mhv10]]),
    z_mhv12=poslog(.data[[V$mhv12]]), z_inc=poslog(.data[[V$inc]]),
    z_pc=poslog(.data[[V$inc_pc]]),  z_earn=poslog(.data[[V$earn]]),
    z_child=poslog(.data[[V$cinc]]), z_senior=poslog(.data[[V$sinc]])
  ) %>%
  mutate(
    OR = pmin(pmax(ifelse(occ_raw > 1, occ_raw/100, occ_raw), 1e-6), 1-1e-6),
    logit_OR = qlogis(OR),
    SeniorAffluenceDT  = ifelse(RPop>0, senior_num/RPop, NA_real_),
    MealsIncludedRatio = ifelse(RPop>0, meals_num /RPop, NA_real_)
  ) %>%
  filter(if_all(c(Price,Cap,IL,Inc,Rent,HUnits,RPop,MHV12,ChildInc), ~ !is.na(.) & . > 0),
         !is.na(logit_OR)) %>%
  mutate(
    log_Price=log(Price), log_Cap=log(Cap), log_IL=log(IL), log_Inc=log(Inc),
    log_Rent=log(Rent), log_HUnits=log(HUnits), log_RPop=log(RPop),
    log_MHV12=log(MHV12), log_ChildInc=log(ChildInc),
    log_SeniorAffluenceDT  = log1p(SeniorAffluenceDT),
    log_MealsIncludedRatio = log1p(MealsIncludedRatio)
  ) %>%
  filter(is.finite(log_SeniorAffluenceDT), is.finite(log_MealsIncludedRatio))

## NOTE: log_IL is perfectly collinear with log_Cap in this IL-only panel -> we keep log_Cap only.
CTRL <- c("log_Cap","log_Inc","log_Rent","log_HUnits",
          "log_SeniorAffluenceDT","log_MealsIncludedRatio","log_RPop")
ctrl_rhs <- paste(CTRL, collapse=" + ")
cat(sprintf("Estimation sample: N=%d, properties=%d, quarters=%d\n",
            nrow(dat), n_distinct(dat$PROPERTY), n_distinct(dat$time_id)))
# ==> N=2017, properties=157, quarters=23

## ----------------------- 2. DATA SUMMARIES ------------------------
mkt <- raw %>% group_by(CITY, STATE) %>% summarise(np=n_distinct(PROPERTY), .groups="drop")
plen <- raw %>% group_by(PROPERTY) %>%
  summarise(n=n_distinct(interaction(YEAR,QUARTER)), .groups="drop")
panel_tbl <- data.frame(
  Quantity=c("Property-quarter rows","Distinct properties","Distinct states",
             "Distinct markets (City x State)","Distinct quarters","Year range",
             "Share single-property markets","Median panel length (quarters)"),
  Value=c(nrow(raw), n_distinct(raw$PROPERTY), n_distinct(raw$STATE), nrow(mkt),
          n_distinct(interaction(raw$YEAR,raw$QUARTER,drop=TRUE)),
          paste(range(raw$YEAR,na.rm=TRUE),collapse="-"),
          sprintf("%.1f%%",100*mean(mkt$np==1)), as.character(median(plen$n))))
# ==> 2073 rows, 160 props, 36 states, 150 markets, 23 quarters, 2020-2025, 94.0%, 17
print(panel_tbl)

sstat <- function(x) c(N=sum(!is.na(x)), Mean=mean(x,na.rm=TRUE), SD=sd(x,na.rm=TRUE),
                       Q25=quantile(x,.25,na.rm=TRUE,names=FALSE),
                       Median=median(x,na.rm=TRUE), Q75=quantile(x,.75,na.rm=TRUE,names=FALSE))
var_tbl <- as.data.frame(t(sapply(
  list(OR="OR",Price="Price",IL_units="IL",Total_units="Cap",
       MHV_12min="MHV12",Median_income="Inc",Median_rent="Rent"),
  function(v) sstat(dat[[v]]))))
var_tbl <- cbind(Variable=rownames(var_tbl), var_tbl)
# ==> OR ~0.77; Price ~102; MHV12 ~191k; income ~60.7k; rent ~1031
print(var_tbl, digits=4)

writeLines(kable(panel_tbl, format="latex", booktabs=TRUE, row.names=FALSE,
                 caption=paste(
                   "Panel structure (raw counts, before cleaning). Each row is one property",
                   "observed in one quarter. \\emph{Distinct markets} are City$\\times$State",
                   "areas; \\emph{share single-property markets} is the fraction of those",
                   "markets that contain only one Welltower property ($94\\%$), so",
                   "identification comes mainly from how each property changes over time",
                   "rather than from comparing competing neighbors. \\emph{Median panel",
                   "length} is the median number of quarters a property is observed ($17$;",
                   "range $2$--$23$). These are raw counts \\emph{before} dropping the $9$",
                   "fully-empty rows, hence $161$ properties / $24$ quarters here versus the",
                   "$160$ / $23$ that enter estimation."),
                 label="panel"),
           file.path(OUTDIR,"tab_panel.tex"))
writeLines(kable(var_tbl, format="latex", booktabs=TRUE, digits=2, row.names=FALSE,
                 caption="Summary statistics (estimation sample).", label="vsum"),
           file.path(OUTDIR,"tab_varsummary.tex"))
## INTERPRETATION: occupancy averages ~77%; markets are 94% single-property, so within-market
## competition is rare and identification leans on within-property variation (FE) + DT demographics.

## ------------------- 3. INSTRUMENT SCREENING ----------------------
## A valid price instrument must be (i) RELEVANT (partial corr. with log_Price | FE+controls)
## and (ii) plausibly EXCLUDED (NOT partially correlated with occupancy once price is
## controlled -- a falsification of the exclusion restriction). We test both, per candidate.
cand <- c(`log MHV 5-min`="z_mhv05", `log MHV 10-min`="z_mhv10", `log MHV 12-min`="z_mhv12",
          `log Median income`="z_inc", `log Per-capita income`="z_pc",
          `log Median earnings`="z_earn", `log Child income 45-64`="z_child",
          `log Senior income 65+`="z_senior")
screen_one <- function(zname) {
  d <- dat %>% filter(is.finite(.data[[zname]]))
  if (nrow(d) < 50) return(NULL)
  f_rel <- as.formula(paste("log_Price ~", zname, "+", ctrl_rhs, "| PROPERTY + time_id"))
  f_exo <- as.formula(paste("logit_OR ~", zname, "+ log_Price +", ctrl_rhs, "| PROPERTY + time_id"))
  rel <- feols(f_rel, d, vcov="hetero"); exo <- feols(f_exo, d, vcov="hetero")
  cr <- coeftable(rel)[zname,]; ce <- coeftable(exo)[zname,]
  data.frame(N=nrow(d), rel_t=cr["t value"], rel_p=cr["Pr(>|t|)"], exo_p=ce["Pr(>|t|)"])
}
screen_tbl <- do.call(rbind, lapply(cand, screen_one))
screen_tbl <- cbind(Candidate=names(cand), screen_tbl,
                    Relevant_5pct=screen_tbl$rel_p<.05, CleanExcl_10pct=screen_tbl$exo_p>=.10)
rownames(screen_tbl) <- NULL
# ==> MHV 12-min AND Child income 45-64 are BOTH relevant (p<.05) and clean (exo p>.10).
# ==> MHV 5-min relevant but FAILS exclusion (exo p~.07); income/earnings not relevant after FE.
print(screen_tbl, digits=3)
writeLines(kable(screen_tbl, format="latex", booktabs=TRUE, digits=3, row.names=FALSE,
                 caption="Instrument screening: relevance to price and exclusion falsification.",
                 label="screen"),
           file.path(OUTDIR,"tab_screen.tex"))

## 3b. LASSO over the broad DT wealth block, after partialling out FE+controls (fixest::demean).
wealth_cols <- grep("^(DT05|DT10|DT12)min\\.(B25077|B19013|B19301|B20002|B19049|B25064|B25075)",
                    names(raw), value=TRUE)
L <- raw %>% transmute(
       PROPERTY, time_id = interaction(YEAR,QUARTER,drop=TRUE),
       log_Price = poslog(.data[[V$price]]),
       across(all_of(wealth_cols), poslog)) %>%
     filter(if_all(-c(PROPERTY,time_id), is.finite))
Xd <- demean(as.matrix(L[setdiff(names(L),c("PROPERTY","time_id"))]),
             f = L[c("PROPERTY","time_id")])
keep <- apply(Xd[,colnames(Xd)!="log_Price",drop=FALSE], 2, function(z) sd(z) > 1e-8)
Xfeat <- scale(Xd[, colnames(Xd)!="log_Price"][, keep, drop=FALSE])
cvfit <- cv.glmnet(Xfeat, Xd[,"log_Price"], alpha=1, nfolds=5)
sel <- coef(cvfit, s="lambda.min"); sel <- rownames(sel)[as.numeric(sel)!=0]
cat("\nLASSO instruments at lambda.min:", if(length(sel)<=1) "(none beyond intercept)" else "", "\n")
print(setdiff(sel,"(Intercept)"))
# ==> Selects ~none at CV-optimal lambda (weak first-stage signal after FE). First variables to
# ==> enter the path are housing-VALUE-DISTRIBUTION bins (B25075) -> consider value-distribution PCs.

## ------------------ 4. UNIFIED ESTIMATOR --------------------------
## One function -> FE-OLS + IV-2SLS (any instrument set) + diagnostics.
run_occ_iv <- function(data, instruments, controls = CTRL) {
  cr <- paste(controls, collapse=" + ")
  ols <- feols(as.formula(paste("logit_OR ~ log_Price +", cr, "| PROPERTY + time_id")),
               data, vcov="hetero")
  iv  <- feols(as.formula(paste("logit_OR ~", cr, "| PROPERTY + time_id | log_Price ~",
                                paste(instruments, collapse=" + "))), data, vcov="hetero")
  overid <- length(instruments) > 1
  fs <- fitstat(iv, if (overid) ~ ivf + wh + sargan else ~ ivf + wh)
  list(ols=ols, iv=iv,
       F1=fs$ivf[[1]]$stat, F1_p=fs$ivf[[1]]$p, wh_p=fs$wh$p,
       sargan_p=if (overid) fs$sargan$p else NA_real_)
}
resA <- run_occ_iv(dat, "log_MHV12")                    # paper's main instrument
resB <- run_occ_iv(dat, c("log_MHV12","log_ChildInc"))  # screened 2-instrument set
# ==> FE-OLS log_Price=-0.304 (p=.04). IV(A): F~3.5, WH p~.89. IV(B): F~4.1 (p~.016), Sargan p~.98.
cat(sprintf("\nIV(A) MHV12: 1st-stage F=%.2f (p=%.3f), Wu-Hausman p=%.3f\n",
            resA$F1, resA$F1_p, resA$wh_p))
cat(sprintf("IV(B) MHV12+ChildInc: 1st-stage F=%.2f (p=%.3f), WH p=%.3f, Sargan p=%.3f\n",
            resB$F1, resB$F1_p, resB$wh_p, resB$sargan_p))

## ------------------ 5. SINGLE LaTeX RESULTS TABLE -----------------
etable(resA$ols, resA$iv, resB$iv,
       headers=c("FE-OLS","IV: MHV12","IV: MHV12+ChildInc"),
       fitstat=~ n + r2 + ivf + wh + sargan, se.below=TRUE, digits=3, digits.stats=3,
       tex=TRUE, file=file.path(OUTDIR,"tab_unified.tex"), replace=TRUE,
       title="Unified occupancy model: FE-OLS vs.\\ IV-2SLS (HC1 robust SE).",
       label="tab:unified")
cat("\nLaTeX tables ->", normalizePath(OUTDIR), "\n")

## ------------- 6. PERFORMANCE SCORING + PRICING RULES -------------
## 6a. Rank on a MARKET-ADJUSTED residual, NOT raw revenue (see recommendations note).
perf <- dat %>% mutate(perunit_rev = Price*OR) %>%
  group_by(PROPERTY) %>%
  summarise(pu=mean(perunit_rev,na.rm=TRUE), mhv=mean(MHV12,na.rm=TRUE),
            inc=mean(Inc,na.rm=TRUE), .groups="drop") %>% filter(pu>0)
perf$resid_score <- resid(lm(log(pu) ~ log(mhv) + log(inc), perf))  # higher=over-performs market
perf <- perf[order(perf$resid_score), ]                             # bottom = priority
# ==> log(pu) rises with log(MHV) (slope ~0.5): raw revenue is wealth-driven; residual fixes it.

## 6b. Pricing rule: trust region + FOC (q* = 1 - 1/beta) + gain check, anchored intercept.
beta_hat <- -coef(resB$iv)["fit_log_Price"]            # causal slope from IV(B)
recommend_price <- function(p_cur, q_cur, beta=beta_hat, band=0.15) {
  q_cur <- min(max(q_cur,1e-6),1-1e-6)
  a_j <- qlogis(q_cur) + beta*log(p_cur)               # anchor to current (p,q)
  R   <- function(p) p*plogis(a_j - beta*log(p))
  grid<- seq(p_cur*(1-band), p_cur*(1+band), length.out=201)   # NEVER extrapolate
  p_opt <- grid[which.max(vapply(grid,R,numeric(1)))]
  list(p_opt=p_opt, gain_pct=100*(R(p_opt)/R(p_cur)-1),
       q_star_rule=if (beta>1) 1-1/beta else NA_real_)  # raise only if q_cur>q_star & beta>1
}
## example: recommend_price(p_cur=95, q_cur=0.82)

message("Done. tex_out/*.tex -> paper. Rank low performers by perf$resid_score; ",
        "price via recommend_price() (trust region + FOC + gain check).")
######################################################################
