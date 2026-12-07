# oecd_hospitals: OECD Health Statistics, extracted through the SDMX API on 2026-12-07.
# Run from the package root: Rscript data-raw/oecd_hospitals.R [folder with the three files]
# Files that are not in the folder are downloaded. The OECD revises its data, so a new
# download can give other values than those in data/oecd_hospitals.rda.
# Terms (https://www.oecd.org/en/about/terms-conditions.html, section Data): reuse and
# redistribution are allowed with acknowledgment, which must be passed on.
dir <- commandArgs(TRUE)[1]
if (is.na(dir)) dir <- tempfile("oecd")
dir.create(dir, showWarnings = FALSE)
flows <- c(beds = "DSD_HEALTH_REAC_HOSP@DF_BEDS_FUNC",
           staff = "DSD_HEALTH_REAC_EMP@DF_HOSP_EMP",
           care = "DSD_HEALTH_PROC@DF_AGGR")
raw <- lapply(setNames(nm = names(flows)), function(f) {
  file <- file.path(dir, paste0(f, ".csv"))
  if (!file.exists(file)) {
    download.file(paste0("https://sdmx.oecd.org/public/rest/data/OECD.ELS.HD,", flows[[f]],
                         ",/all?startPeriod=2015&dimensionAtObservation=AllDimensions&format=csvfile"),
                  file, mode = "wb", headers = c(Accept = "application/vnd.sdmx.data+csv"))
  }
  read.csv(file, colClasses = "character", fileEncoding = "UTF-8-BOM")
})

# One series: the given dimensions are fixed, all others are totals or not applicable
pick <- function(d, ...) {
  want <- list(...)
  dims <- names(d)[(match("REF_AREA", names(d)) + 1):(match("TIME_PERIOD", names(d)) - 1)]
  ok <- d$OBS_VALUE != ""
  for (k in setdiff(dims, "FREQ")) ok <- ok & (if (k %in% names(want)) d[[k]] == want[[k]] else d[[k]] %in% c("_Z", "_T", ""))
  d <- d[ok, ]
  mult <- as.numeric(d$UNIT_MULT); mult[is.na(mult)] <- 0
  id <- paste(d$REF_AREA, d$TIME_PERIOD)
  stopifnot(!anyDuplicated(id))
  setNames(as.numeric(d$OBS_VALUE) * 10^mult, id)
}
staff <- function(p) pick(raw$staff, MEASURE = "HE", UNIT_MEASURE = "PS", HEALTH_PROF = p)
beds <- pick(raw$beds, MEASURE = "HB", UNIT_MEASURE = "BD")
physicians <- staff("PHYS")
professional <- staff("HOEMHNUR") # professional nurses and midwives
associate <- staff("MINUASSO")    # associate professional nurses
stay <- pick(raw$care, MEASURE = "STAY", UNIT_MEASURE = "D", MODE_PROVISION = "HBEDT")
discharges <- pick(raw$care, MEASURE = "DISCHARGE", UNIT_MEASURE = "DSC", MODE_PROVISION = "HBEDT")

oecd <- strsplit(paste("AUS AUT BEL CAN CHL COL CRI CZE DNK EST FIN FRA DEU GRC HUN ISL IRL ISR ITA JPN",
                       "KOR LVA LTU LUX MEX NLD NZL NOR POL PRT SVK SVN ESP SWE CHE TUR GBR USA"), " ")[[1]]
# Complete in 2015-2019 but left out, because the country notes (OECD Health Statistics
# 2026, Definitions, Sources and Methods) show that the variables do not match:
excluded <- c(
  CHL = "staff of public hospitals only; beds and discharges public and private",
  IRL = "staff and acute discharges of public hospitals only; beds also private",
  MEX = "discharges of public hospitals only; beds and staff public and private",
  NZL = "staff and discharges publicly funded; beds of all certified hospitals",
  GBR = "beds public only; discharges include care commissioned from private hospitals",
  POL = "beds include health resorts, discharges do not; staff underestimated before 2019",
  FIN = "beds are computed from bed days, so they are not an independent input",
  CHE = "self-employed physicians missing; physicians severely underestimated")

d <- expand.grid(year = 2015:2019, country = sort(oecd), stringsAsFactors = FALSE)
id <- paste(d$country, d$year)
# Associate nurses are counted as 0 where the OECD has no value: they are included in the
# professional nurses in CZE (until 2016) and LVA, and not reported for CRI and LTU.
a <- associate[id]; a[is.na(a)] <- 0
d <- data.frame(country = d$country, year = d$year, beds = beds[id], nurses = professional[id] + a,
                physicians = physicians[id], bed_days = stay[id] * discharges[id], discharges = discharges[id])
full <- names(which(tapply(complete.cases(d), d$country, all)))
stopifnot(all(names(excluded) %in% full))
oecd_hospitals <- d[d$country %in% setdiff(full, names(excluded)), ]
oecd_hospitals[-(1:2)] <- round(oecd_hospitals[-(1:2)])
rownames(oecd_hospitals) <- NULL
save(oecd_hospitals, file = "data/oecd_hospitals.rda", version = 2, compress = "xz")
