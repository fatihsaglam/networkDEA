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
