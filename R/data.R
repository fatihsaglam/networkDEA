#' Non-Life Insurance Companies in Taiwan
#'
#' Two-stage data of 24 non-life insurance companies, averages of 2001 and 2002,
#' in thousands of New Taiwan dollars (Kao and Hwang, 2008). Stage 1 (premium
#' acquisition) turns expenses into premiums, stage 2 (profit generation) turns
#' premiums into profits.
#'
#' @format A data frame with 24 rows (companies in the row names) and 6 columns:
#' \describe{
#'   \item{operation}{operation expenses (input)}
#'   \item{insurance}{insurance expenses (input)}
#'   \item{direct}{direct written premiums (intermediate)}
#'   \item{reinsurance}{reinsurance premiums (intermediate)}
#'   \item{underwriting}{underwriting profit (output)}
#'   \item{investment}{investment profit (output)}
#' }
#' @source Kao, C. and Hwang, S.-N. (2008). Efficiency decomposition in two-stage
#' data envelopment analysis: An application to non-life insurance companies in
#' Taiwan. *European Journal of Operational Research*, 185(1), 418-429. Values
#' taken from the reprints in Chen, Y., Cook, W. D., Li, N. and Zhu, J. (2009),
#' *European Journal of Operational Research*, 196(3), 1170-1176, Table 1, and
#' Erturan, M. B. (2025), *MethodsX*, \doi{10.1016/j.mex.2025.103758}.
"taiwan_insurance"

#' Vertically Integrated Electric Power Companies
#'
#' Ten US power companies in 1994 with three linked divisions: generation,
#' transmission and distribution (Tone and Tsutsui, 2009).
#'
#' @format A data frame with 10 rows and 7 columns:
#' \describe{
#'   \item{labor1, labor2, labor3}{labor input of generation, transmission and
#'     distribution}
#'   \item{large}{power sold to large customers (output of transmission)}
#'   \item{small}{power sold to small customers (output of distribution)}
#'   \item{link12}{power generated (generation to transmission)}
#'   \item{link23}{power sent (transmission to distribution)}
#' }
#' @source Tone, K. and Tsutsui, M. (2009). Network DEA: A slacks-based measure
#' approach. *European Journal of Operational Research*, 197(1), 243-252. Values
#' taken from the working paper version, GRIPS Discussion Paper 07-08.
"power_companies"

#' US Banks and Information Technology
#'
#' Data of 27 banks with a two-stage process (Wang, Gopal and Zionts, 1997). Stage 1
#' collects deposits, stage 2 uses them to earn profit and to make loans. Chen et al.
#' (2010) treat the three inputs as shared by both stages.
#'
#' @format A data frame with 27 rows and 6 columns:
#' \describe{
#'   \item{assets}{fixed assets, billion US dollars (input)}
#'   \item{it}{information technology budget, billion US dollars (input)}
#'   \item{employees}{employees, thousands (input)}
#'   \item{deposits}{deposits, billion US dollars (intermediate)}
#'   \item{profit}{profit, billion US dollars (output)}
#'   \item{recovered}{fraction of loans recovered (output)}
#' }
#' @source Wang, C. H., Gopal, R. D. and Zionts, S. (1997). Use of data envelopment
#' analysis in assessing information technology impact on firm performance. *Annals
#' of Operations Research*, 73, 191-213. Values taken from Chen, Y., Du, J., Sherman,
#' H. D. and Zhu, J. (2010), *European Journal of Operational Research*, 207(1),
#' 339-349, Table 1.
#' @examples
#' # all inputs shared, with the bounds of Chen et al. (2010)
#' inputs <- c("assets", "it", "employees")
#' net <- network(
#'   node("deposit", inputs = inputs, z_out = "deposits"),
#'   node("loan", inputs = inputs, z_in = "deposits", outputs = c("profit", "recovered")),
#'   shared = list(assets = list(deposit = c(0.4, 0.6)),
#'                 it = list(deposit = c(0.25, 0.75)),
#'                 employees = list(deposit = c(0.55, 0.75)))
#' )
#' ndea(us_banks, net, model = "additive")
"us_banks"

#' Hospitals of OECD Countries
#'
#' Hospital resources and inpatient care of 18 OECD countries, 2015 to 2019: a panel for
#' network models in which beds and nurses provide bed days, and physicians and bed days
#' lead to discharged patients.
#'
#' Countries with complete data were left out if the OECD country notes show that the
#' variables cover different hospitals or that an input is derived or severely
#' underestimated (Chile, Finland, Ireland, Mexico, New Zealand, Poland, Switzerland,
#' United Kingdom); `data-raw/oecd_hospitals.R` in the source repository gives the reasons.
#' Differences between the remaining countries are not fully removed. Discharges include
#' healthy newborns in Hungary, Korea, Slovenia and Türkiye; associate nurses are not
#' reported for Costa Rica and Lithuania; the staff series have breaks in Korea (nurses,
#' 2016) and Türkiye (2018); staff in Israel are estimated from a labour force survey.
#' The data illustrate the methods and are not a ranking of health systems.
#'
#' @format A data frame with 90 rows (18 countries, 5 years) and 7 columns:
#' \describe{
#'   \item{country}{ISO 3166-1 alpha-3 country code}
#'   \item{year}{year}
#'   \item{beds}{hospital beds}
#'   \item{nurses}{professional nurses, midwives and associate professional nurses
#'     employed in hospitals, head counts}
#'   \item{physicians}{physicians employed in hospitals, head counts}
#'   \item{bed_days}{days spent in hospital by inpatients, computed as discharges times
#'     average length of stay}
#'   \item{discharges}{inpatient discharges}
#' }
#' @source OECD (2026), OECD Health Statistics: hospital beds by function of health care,
#' hospital employment, and hospital aggregates, <https://data-explorer.oecd.org/>
#' (accessed on 7 December 2026); selected, combined and rounded by the package author.
#' The OECD allows reuse of its data with acknowledgment
#' (<https://www.oecd.org/en/about/terms-conditions.html>); anyone who passes on this data
#' set must keep this acknowledgment and the same requirement.
#' @examples
#' net <- network(
#'   node("capacity", inputs = c("beds", "nurses"), z_out = "bed_days"),
#'   node("treatment", inputs = "physicians", z_in = "bed_days", outputs = "discharges")
#' )
#' d <- subset(oecd_hospitals, year == 2019)
#' ndea(d, net, model = "sbm", dmu = d$country)
"oecd_hospitals"
