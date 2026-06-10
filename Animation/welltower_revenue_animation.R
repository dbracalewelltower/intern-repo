######################################################################
##  WELLTOWER -- animated revenue ranking over time (interactive HTML)
##  -------------------------------------------------------------------
##  NO PACKAGES REQUIRED -- pure base R. Avoids plotly/htmlwidgets/maps
##  entirely (those need system libs or have a corrupt install on this
##  machine). Coordinates come from base R's built-in `state.center`.
##
##  Quarter by quarter: a US map (bubble size & colour = revenue), a live
##  leaderboard, and a revenue-over-time chart, with play + slider.
##  Ranked by PER-UNIT revenue = price (REVPOUD) x occupancy.
##
##  BALANCED PANEL: only properties present in EVERY quarter of the window
##  from BAL_START (2022 Q1) to the last quarter (~104 props / 15 q).
##
##  Needs two files next to this script:
##    quarterly.RData              (your data)
##    welltower_anim_template.html (page skeleton with a __DATA__ slot)
##  Output: welltower_revenue_animation_balanced.html  (open in a browser)
######################################################################

BAL_START <- 20221            # balanced window start (YYYY*10 + Q): 2022 Q1

## --------- load + per-property-quarter revenue ----------
load("quarterly.RData"); raw <- dynamic_IL1_data
raw <- raw[!is.na(raw$PROPERTY), ]
occ <- raw$OCCUPANCY_Quarterly_Avg; occ <- ifelse(occ > 1, occ/100, occ)
YEAR <- suppressWarnings(as.integer(raw$YEAR))
qn   <- suppressWarnings(as.integer(sub("\\D*(\\d).*", "\\1", raw$QUARTER)))
d <- data.frame(PROPERTY = as.character(raw$PROPERTY),
                CITY = as.character(raw$CITY), STATE = as.character(raw$STATE),
                YEAR = YEAR, qn = qn,
                pu = raw$REVPOUD_Quarterly_Avg * occ,
                stringsAsFactors = FALSE)
# d$pu <- raw$REVPOUD_Quarterly_Avg * occ * raw$IL_UNITS_IN_SERVICE_Quarterly_Avg  # TOTAL revenue
d <- d[is.finite(d$YEAR) & is.finite(d$qn) & is.finite(d$pu) & d$pu > 0, ]
d$qkey <- d$YEAR*10 + d$qn

## --------- coordinates from BASE R state centroids (+ jitter) ----------
sc <- data.frame(abb = state.abb, lat = state.center$y, lon = state.center$x)
i <- match(d$STATE, sc$abb)
d$lat <- sc$lat[i]; d$lon <- sc$lon[i]
na <- is.na(d$lat); d$lat[na] <- 39.5; d$lon[na] <- -98.35     # US center for DC/unknown
set.seed(1)
d$lat <- round(d$lat + runif(nrow(d), -0.7, 0.7), 3)
d$lon <- round(d$lon + runif(nrow(d), -1.0, 1.0), 3)

## --------- balanced panel ----------
all_q <- sort(unique(d$qkey)); win <- all_q[all_q >= BAL_START]
tab <- table(d$PROPERTY[d$qkey %in% win])
keep <- names(tab)[tab == length(win)]
d <- d[d$PROPERTY %in% keep & d$qkey %in% win, ]
quarters <- sprintf("%d Q%d", win %/% 10, win %% 10)
message(length(keep), " properties kept over ", length(win), " quarters (balanced).")

## --------- shape into per-property series + write the HTML ----------
lo <- as.numeric(quantile(d$pu, .02)); hi <- as.numeric(quantile(d$pu, .98))
jnum <- function(x) ifelse(is.na(x), "null", formatC(x, format = "f", digits = 1))
ids <- sort(unique(d$PROPERTY))
props <- vapply(ids, function(p) {
  s <- d[d$PROPERTY == p, ]
  ser <- s$pu[match(win, s$qkey)]                       # ordered by window quarters
  sprintf('{"id":"%s","city":"%s","lat":%s,"lon":%s,"s":[%s]}',
          p, paste0(s$CITY[1], ", ", s$STATE[1]), s$lat[1], s$lon[1],
          paste(jnum(round(ser, 1)), collapse = ","))
}, character(1))
payload <- sprintf('{"quarters":[%s],"props":[%s],"gmin":%.1f,"gmax":%.1f}',
                   paste0('"', quarters, '"', collapse = ","),
                   paste(props, collapse = ","), lo, hi)

tpl_path <- "welltower_anim_template.html"
if (!file.exists(tpl_path))
  stop("Put welltower_anim_template.html next to this script (provided with the project).")
tpl <- paste(readLines(tpl_path, warn = FALSE), collapse = "\n")
writeLines(gsub("__DATA__", payload, tpl, fixed = TRUE),
           "welltower_revenue_animation_balanced.html")
message("Wrote welltower_revenue_animation_balanced.html  -- open it in a browser.")
######################################################################