######################################################################
##  WELLTOWER -- performance plots (separate from the analysis script)
##  -------------------------------------------------------------------
##  Two PURELY DESCRIPTIVE ranking scores (no demand-model estimate):
##    (1) raw per-unit revenue   (2) wealth-adjusted residual
##  Each figure = chart (left) + table (right) in ONE graphic. Extreme
##  properties are coloured RED = low performer, GREEN = high performer,
##  in BOTH the dots and the table rows. Numbers map dots <-> table rows.
##  Also writes a missing-data audit (tex_out/tab_missing.tex) and the final
##  Method-2 ranking table (tex_out/tab_ranking.tex). Figures: fig_revenue_rank,
##  fig_revenue_hist, fig_revenue_vs_mhv, fig_resid_hist, fig_rank_compare,
##  fig_resid_rank.
######################################################################

need <- c("dplyr","ggplot2","ggrepel","patchwork","gridExtra")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("install.packages(c(",
                       paste(sprintf('"%s"', miss), collapse=", "), "))")
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(ggrepel)
                                library(patchwork); library(gridExtra); library(grid)})
dir.create("figs", showWarnings = FALSE); dir.create("tex_out", showWarnings = FALSE)
theme_set(theme_minimal(base_size = 13))

BLUE <- "#2f7ea8"; RED <- "#d62728"; GREEN <- "#2ca02c"   # base / low / high
K <- 4; MOVERS <- 8                                       # how many to label
TABSIZE <- 11                                             # table font size

## bigger axis titles / labels / titles, applied to every plot
big <- theme(plot.title    = element_text(size = 18, face = "bold"),
             plot.subtitle = element_text(size = 13),
             axis.title    = element_text(size = 15),
             axis.text     = element_text(size = 12))

## --------- load ----------
load("quarterly.RData"); raw <- dynamic_IL1_data

## ============ MISSING-DATA AUDIT (writes tex_out/tab_missing.tex) ============
audit_vars <- c(Occupancy="OCCUPANCY_Quarterly_Avg",
                "Price (REVPOUD)"="REVPOUD_Quarterly_Avg",
                "MHV (12-min)"="DT12min.B25077_001E_YEAR-7",
                "Median income (5-min)"="DT05min.B19013_001E_YEAR-7")
N0 <- nrow(raw)
aud <- do.call(rbind, lapply(names(audit_vars), function(lab){
  s <- suppressWarnings(as.numeric(raw[[audit_vars[[lab]]]]))
  data.frame(Variable=lab, Missing=sum(is.na(s)), Nonpositive=sum(!is.na(s) & s<=0),
             Usable=sum(!is.na(s) & s>0), Pct=round(100*mean(is.na(s)|s<=0),1),
             check.names=FALSE)
}))
empty_rows <- is.na(raw$PROPERTY)
miss_mat <- sapply(audit_vars, function(c) is.na(suppressWarnings(as.numeric(raw[[c]]))))
any_miss <- rowSums(miss_mat) > 0
cat(sprintf("\n=== Missing-data audit (%d rows, %d properties) ===\n", N0, dplyr::n_distinct(raw$PROPERTY)))
print(aud, row.names = FALSE)
cat(sprintf("Fully-empty rows: %d (dropped); rows with >=1 missing: %d\n", sum(empty_rows), sum(any_miss)))
emit <- c("\\begin{table}[htbp]\\centering",
          "\\caption{Missing-data audit for the ranking variables.}\\label{tab:missing}",
          "\\begin{tabular}{lrrrr}", "\\hline",
          "Variable & Missing (NA) & Non-positive & Usable & \\% dropped\\\\ \\hline")
emit <- c(emit, apply(aud, 1, function(r)
  sprintf("%s & %s & %s & %s & %s\\\\", r[["Variable"]], r[["Missing"]],
          r[["Nonpositive"]], r[["Usable"]], r[["Pct"]])))
emit <- c(emit, "\\hline",
          sprintf("\\multicolumn{5}{l}{\\footnotesize Total rows: %d (incl.\\ %d fully-empty rows, dropped). Rows with any missing: %d.}\\\\",
                  N0, sum(empty_rows), sum(any_miss)),
          "\\end{tabular}\\end{table}")
writeLines(emit, "tex_out/tab_missing.tex")

## --------- per-property table (carry CITY + STATE) ----------
raw <- raw[!empty_rows, ]
occ <- raw$OCCUPANCY_Quarterly_Avg; occ <- ifelse(occ > 1, occ/100, occ)
pp <- data.frame(PROPERTY = raw$PROPERTY, CITY = raw$CITY, STATE = raw$STATE,
                 occ = occ, price = raw$REVPOUD_Quarterly_Avg,
                 mhv = raw[["DT12min.B25077_001E_YEAR-7"]],
                 inc = raw[["DT05min.B19013_001E_YEAR-7"]])
pp$pu <- pp$price * pp$occ
first_ok <- function(x){ x <- x[!is.na(x)]; if (length(x)) as.character(x[1]) else NA_character_ }
g <- pp %>% group_by(PROPERTY) %>%
  summarise(CITY=first_ok(CITY), STATE=first_ok(STATE),
            pu=mean(pu,na.rm=TRUE), occ=mean(occ,na.rm=TRUE), price=mean(price,na.rm=TRUE),
            mhv=mean(mhv,na.rm=TRUE), inc=mean(inc,na.rm=TRUE), nq=dplyr::n(), .groups="drop") %>%
  filter(pu > 0, mhv > 0, inc > 0)
g$cityst <- ifelse(is.na(g$STATE), g$CITY, paste0(g$CITY, ", ", g$STATE))

## --------- scores (both purely descriptive) ----------
g$resid      <- resid(lm(log(pu) ~ log(mhv) + log(inc), data = g))
g$raw_rank   <- rank(g$pu)
g$resid_rank <- rank(g$resid)
g$drank      <- g$raw_rank - g$resid_rank
g$move       <- abs(g$drank)

## ---- priority list: rank residuals continuously, then flag the materially-low tail ----
## (1) per-property revenue-level uncertainty: SE of mean log per-unit revenue over quarters
##     (large for short / volatile panels -> automatic shrinkage)
lpu <- pp[pp$pu > 0, ]; lpu$lpu <- log(lpu$pu)
unc <- aggregate(lpu ~ PROPERTY, data = lpu,
                 FUN = function(z) c(n = length(z), s = sd(z)))
unc <- data.frame(PROPERTY = unc$PROPERTY, nqpos = unc$lpu[, "n"], sd_lpu = unc$lpu[, "s"])
g <- merge(g, unc, by = "PROPERTY", all.x = TRUE)
g$se <- g$sd_lpu / sqrt(g$nqpos)
## (2) one-sided test that the residual is below zero, FDR-controlled (Benjamini-Hochberg)
g$z    <- g$resid / g$se
g$pval <- pnorm(g$z)                              # small  => significantly negative
g$padj <- p.adjust(g$pval, method = "BH")
g$sig_neg <- is.finite(g$se) & g$resid < 0 & g$padj < 0.05
## (3) size cut: keep the bottom quantile of the (continuous) ranking
q10 <- quantile(g$resid, 0.10); q20 <- quantile(g$resid, 0.20)
g$prio10 <- g$resid <= q10 & g$sig_neg            # headline priority list
g$prio20 <- g$resid <= q20 & g$sig_neg
cat(sprintf("Priority: bottom-10%%=%d, bottom-20%%=%d, significant-only=%d of %d\n",
            sum(g$prio10), sum(g$prio20), sum(g$sig_neg), nrow(g)))

## write the priority table (bottom-10%) -> tex_out/tab_priority.tex
pr <- g[g$prio10, ]; pr <- pr[order(pr$resid), ]
escc <- function(s) gsub("&", "\\\\&", s)
qfmt <- function(q) ifelse(q < 0.001, "<0.001", sprintf("%.3f", q))
PL <- c("\\begin{table}[htbp]\\centering",
  sprintf(paste0("\\caption{Priority list: the bottom-$10\\%%$ of properties by the wealth-adjusted ",
   "residual $\\hat\\nu_i$ that are also significantly negative (Benjamini--Hochberg $q<0.05$). ",
   "Widening the size cut gives %d properties at bottom-$20\\%%$; significance \\emph{alone} would ",
   "flag %d of %d (about half---too many to act on), which is why a size cut is added. ``SE'' is the ",
   "standard error of the property's mean log per-unit revenue (large for short panels).}",
   "\\label{tab:priority}"), sum(g$prio20), sum(g$sig_neg), nrow(g)),
  "\\small\\begin{tabular}{rllrrrr}", "\\toprule",
  "Rank & Property & City & Per-unit rev & $\\hat\\nu_i$ & SE & BH $q$\\\\", "\\midrule")
for (i in seq_len(nrow(pr)))
  PL <- c(PL, sprintf("%d & %s & %s & %.0f & %+.2f & %.2f & $%s$\\\\",
                      i, pr$PROPERTY[i], escc(pr$cityst[i]), pr$pu[i], pr$resid[i],
                      pr$se[i], qfmt(pr$padj[i])))
PL <- c(PL, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(PL, "tex_out/tab_priority.tex")

## --------- extreme helpers (idx 1..2K; class low/high) ----------
mk_ext <- function(metric, k = K) {            # K lowest -> low, K highest -> high
  o <- order(metric); lo <- head(o, k); hi <- tail(o, k)
  idx <- rep(NA_integer_, length(metric)); cls <- rep(NA_character_, length(metric))
  idx[c(lo, hi)] <- seq_len(2*k); cls[lo] <- "low"; cls[hi] <- "high"
  list(idx = idx, cls = cls)
}
colof <- function(cls) ifelse(cls == "low", RED, GREEN)

## bigger table, with per-row text colour (red=low, green=high)
side_table <- function(idx, prop, city, valf, valhead, cls, base = TABSIZE) {
  o <- order(idx)
  tab <- data.frame(`#`=idx[o], Property=prop[o], City=city[o], V=valf[o], check.names=FALSE)
  names(tab)[4] <- valhead
  rowcols <- colof(cls[o])
  th <- ttheme_minimal(base_size = base, padding = unit(c(5, 4.2), "mm"),
          core    = list(fg_params = list(hjust = 0, x = 0.04)),
          colhead = list(fg_params = list(hjust = 0, x = 0.04, fontface = "bold")))
  tg <- tableGrob(tab, rows = NULL, theme = th)
  for (r in seq_along(rowcols)) {
    ids <- which(tg$layout$name == "core-fg" & tg$layout$t == r + 1)
    for (id in ids) tg$grobs[[id]]$gp <- gpar(col = rowcols[r], fontsize = base, fontface = "bold")
  }
  tg
}
save_pair <- function(p, tg, file, widths = c(1.75, 1.35), w = 11, h = 5.1)
  ggsave(file, p + wrap_elements(full = tg) + plot_layout(widths = widths), width = w, height = h)

## convenience: red/green point + number layers for a scatter
lay_pts <- function(d, xq, yq) {
  lo <- d[d$cls == "low", , drop = FALSE]; hi <- d[d$cls == "high", , drop = FALSE]
  list(
    geom_point(data = lo, aes({{xq}}, {{yq}}), color = RED,   size = 3),
    geom_point(data = hi, aes({{xq}}, {{yq}}), color = GREEN, size = 3),
    geom_text_repel(data = lo, aes({{xq}}, {{yq}}, label = idx), color = RED,
                    size = 4.2, fontface = "bold", max.overlaps = Inf, seed = 1),
    geom_text_repel(data = hi, aes({{xq}}, {{yq}}, label = idx), color = GREEN,
                    size = 4.2, fontface = "bold", max.overlaps = Inf, seed = 1)
  )
}

## ===================== 1. raw revenue, sorted (DOTS, no line) =======================
e <- mk_ext(g$pu); g$idx <- e$idx; g$cls <- e$cls; ext <- subset(g, !is.na(idx))
p1 <- ggplot(g, aes(raw_rank, pu)) +
  geom_point(color = BLUE, size = 1.8) +
  lay_pts(ext, raw_rank, pu) +
  labs(title = "Per-unit revenue across properties",
       subtitle = "Smooth, gap-free -> no natural cutoff (red = low, green = high)",
       x = "Property rank (low to high)", y = "Avg. per-unit revenue (price x occ.)") + big
tg1 <- side_table(ext$idx, ext$PROPERTY, ext$cityst, sprintf("%.0f", ext$pu), "Per-unit rev", ext$cls)
save_pair(p1, tg1, "figs/fig_revenue_rank.pdf")

## ===================== 2. distribution =======================
ymax <- max(density(g$pu)$y)
p2 <- ggplot(g, aes(pu)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30, fill = BLUE, alpha = .28, color = "white") +
  geom_density(color = BLUE, linewidth = 1) +
  geom_vline(data = ext, aes(xintercept = pu, color = cls), linewidth = .5, alpha = .8, show.legend = FALSE) +
  geom_text_repel(data = ext, aes(x = pu, y = ymax, label = idx, color = cls),
                  size = 4.2, fontface = "bold", direction = "x", max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_color_manual(values = c(low = RED, high = GREEN)) +
  labs(title = "Distribution of per-unit revenue",
       subtitle = sprintf("One main mode, long right tail (skew = %.2f)",
                          (function(x){m<-mean(x);mean(((x-m)/sd(x))^3)})(g$pu)),
       x = "Avg. per-unit revenue", y = "Density") + big
tg2 <- side_table(ext$idx, ext$PROPERTY, ext$cityst, sprintf("%.0f", ext$pu), "Per-unit rev", ext$cls)
save_pair(p2, tg2, "figs/fig_revenue_hist.pdf")

## ===================== 3. revenue vs home value =======================
p3 <- ggplot(g, aes(log(mhv), log(pu))) +
  geom_point(color = BLUE, alpha = .55, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "grey30", formula = y ~ x) +
  lay_pts(ext, log(mhv), log(pu)) +
  labs(title = "Raw revenue tracks neighborhood wealth",
       subtitle = "Rank the residual (Method 2) instead",
       x = "log(local median home value, 12-min)", y = "log(avg. per-unit revenue)") + big
tg3 <- side_table(ext$idx, ext$PROPERTY, ext$cityst, sprintf("%.0f", ext$pu), "Per-unit rev", ext$cls)
save_pair(p3, tg3, "figs/fig_revenue_vs_mhv.pdf")

## ===================== 4. residual distribution =======================
e <- mk_ext(g$resid); g$idx <- e$idx; g$cls <- e$cls; ext <- subset(g, !is.na(idx))
ymax4 <- max(hist(g$resid, breaks = 30, plot = FALSE)$counts)
p4 <- ggplot(g, aes(resid)) +
  geom_histogram(bins = 30, fill = BLUE, alpha = .35, color = "white") +
  geom_vline(xintercept = 0, linetype = 3) +
  geom_vline(data = ext, aes(xintercept = resid, color = cls), linewidth = .5, alpha = .85, show.legend = FALSE) +
  geom_text_repel(data = ext, aes(x = resid, y = ymax4, label = idx, color = cls),
                  size = 4.2, fontface = "bold", direction = "x", max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_color_manual(values = c(low = RED, high = GREEN)) +
  labs(title = "Market-adjusted residual (Method 2)",
       subtitle = "Left tail = underperformers for their market (red); right tail = overperformers (green)",
       x = "Wealth-adjusted residual  (log pu - predicted)", y = "Count") + big
tg4 <- side_table(ext$idx, ext$PROPERTY, ext$cityst, sprintf("%+.2f", ext$resid), "Residual", ext$cls)
save_pair(p4, tg4, "figs/fig_resid_hist.pdf")

## ===================== 5. raw rank vs adjusted rank (movers) =======================
sel <- head(order(-g$move), MOVERS)
g$idx <- NA_integer_; g$cls <- NA_character_
g$idx[sel] <- seq_along(sel)
g$cls[sel] <- ifelse(g$resid[sel] < 0, "low", "high")   # colour by performance (residual sign)
ext <- subset(g, !is.na(idx))
p5 <- ggplot(g, aes(raw_rank, resid_rank)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3) +
  geom_point(color = BLUE, alpha = .55, size = 1.8) +
  lay_pts(ext, raw_rank, resid_rank) +
  labs(title = "Raw vs wealth-adjusted ranking",
       subtitle = "Off-diagonal = ranking flips (red = underperformer, green = overperformer)",
       x = "Rank by RAW per-unit revenue", y = "Rank by WEALTH-ADJUSTED residual") + big
tg5 <- side_table(ext$idx, ext$PROPERTY, ext$cityst,
                  sprintf("%+d", as.integer(ext$drank)), "Rank chg", ext$cls)
save_pair(p5, tg5, "figs/fig_rank_compare.pdf")

## ===================== 6. sorted residuals (Method 2 ranking) =======================
gr <- g[order(g$resid), ]; gr$rrank <- seq_len(nrow(gr))
e6 <- mk_ext(gr$resid); gr$idx <- e6$idx; gr$cls <- e6$cls; ext <- subset(gr, !is.na(idx))
n10 <- sum(gr$resid <= q10); n20 <- sum(gr$resid <= q20)
p6 <- ggplot(gr, aes(rrank, resid)) +
  annotate("rect", xmin = 0.5, xmax = n20 + 0.5, ymin = -Inf, ymax = Inf,
           fill = RED, alpha = 0.07) +
  geom_vline(xintercept = n10 + 0.5, color = RED, linetype = 2, alpha = .6) +
  geom_hline(yintercept = 0, linetype = 3) +
  geom_point(color = BLUE, size = 1.8) +
  lay_pts(ext, rrank, resid) +
  labs(title = "Sorted wealth-adjusted residuals (Method 2)",
       subtitle = "red band = priority region (bottom 10-20%, FDR-significant)",
       x = "Property rank (worst to best, by residual)",
       y = "Wealth-adjusted residual") + big
tg6 <- side_table(ext$idx, ext$PROPERTY, ext$cityst, sprintf("%+.2f", ext$resid), "Residual", ext$cls)
save_pair(p6, tg6, "figs/fig_resid_rank.pdf")

## ----- final Method-2 ranking table -> tex_out/tab_ranking.tex -----
gr <- g[order(g$resid), ]; n <- nrow(gr)
bot <- head(gr, 10); top <- tail(gr, 10)[10:1, ]
esc <- function(s) gsub("&", "\\\\&", s)
rowline <- function(rk, p, r) sprintf("%d & %s & %s & %.0f & %+.2f\\\\",
                                      rk, p, esc(r$cityst), r$pu, r$resid)
L <- c("\\begin{table}[htbp]\\centering",
  sprintf("\\caption{Final Method-2 ranking: the 10 lowest and 10 highest properties by the wealth-adjusted residual $\\hat\\nu_i$ (computed on all %d properties). ``Per-unit rev'' is $\\bar r_i$; a more negative residual means a property earns less than comparable-market peers.}\\label{tab:ranking}", n),
  "\\small\\begin{tabular}{rllrr}", "\\toprule",
  "Rank & Property & City & Per-unit rev & Residual $\\hat\\nu_i$\\\\", "\\midrule",
  "\\multicolumn{5}{l}{\\textit{Lowest --- priority underperformers (red)}}\\\\")
for (i in seq_len(nrow(bot))) L <- c(L, rowline(i, rownames(bot)[i], bot[i, ]))
L <- c(L, "\\addlinespace",
  "\\multicolumn{5}{l}{\\textit{Highest --- overperformers / exemplars (green)}}\\\\")
for (i in seq_len(nrow(top))) L <- c(L, rowline(n - i + 1, rownames(top)[i], top[i, ]))
L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(L, "tex_out/tab_ranking.tex")

## --------- console summary ----------
cat("\nBottom 5 by wealth-adjusted residual (priority underperformers):\n")
print(head(g %>% arrange(resid) %>% select(PROPERTY, cityst, pu, resid), 5))
cat("\nTop 5 by wealth-adjusted residual (overperformers):\n")
print(head(g %>% arrange(desc(resid)) %>% select(PROPERTY, cityst, pu, resid), 5))
message("Saved 6 figures (chart + colour-coded table) to figs/, plus tab_missing.tex, tab_ranking.tex and tab_priority.tex in tex_out/.")
######################################################################
