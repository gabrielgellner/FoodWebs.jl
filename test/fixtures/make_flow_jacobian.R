# Community matrices of flow networks from the R package fwstability (de Jonge, GPL-3), version
# 1.0.0 (commit 4003bed), for the tests of energy_budget and community_matrix(::FlowNetwork) in
# test/flow_networks.jl. Writes:
#
# - flow_jacobian_flows.csv: case, from, to and value of every flow, externals included;
# - flow_jacobian_nodes.csv: case, compartment, living, biomass and assimilation efficiency;
# - flow_jacobian.csv: case, row, col and value of the nonzero entries of getJacobian, transposed
#   to the convention of FoodWebs (J[i, j] is the effect of j on i);
# - flow_jacobian_stability.csv: case, the spectral abscissa of the Jacobian (lambda) and of
#   normalizeJacobian (lambda_d).
#
# Two kinds of case:
#
# - "hand": a six-compartment web with two dead compartments (Det, Doc), a reciprocal flow
#   between two living compartments and a flow between the dead compartments.
# - "keuka_<s>": solution s of the Keuka Lake LIM (current conditions, no goby) of limcat
#   (McCannLab/limcat, inst/stability/res_current_ng.rds), with POC and DOC merged into DET and
#   the corrected method of limcat's inst/stability/stability_Zhao_2026_kc_v2.R: the production
#   efficiency is production over assimilation and the mortality rate is the non-predatory
#   mortality (production less predation) over the biomass, both from the LIM variables of that
#   solution.
#
# dead$frac[i, j] is the fraction of the flow from i to j that is defecation. It is 1 in the
# columns of the dead compartments and 0 elsewhere, so fwstability splits each predator's
# egestion over the dead compartments in proportion to its flows to them. limcat's script passes
# a matrix of ones, which makes every compartment a defecation compartment and scales each
# predator's egestion into DET by its share of all its outflows.
#
# Run from the repository root with a checkout of limcat:
#
#     Rscript test/fixtures/make_flow_jacobian.R path/to/limcat
suppressPackageStartupMessages({
  library(fwstability)
  library(LIM)
})
stopifnot(as.character(packageVersion("fwstability")) == "1.0.0")
limcat <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(limcat))

fmt <- function(df) {
  numeric <- sapply(df, is.double)
  df[numeric] <- lapply(df[numeric], function(x) sprintf("%.17g", x))
  df
}
abscissa <- function(M) max(Re(eigen(M)$values))
# the fraction of each flow that is defecation: 1 for flows to the dead compartments
defecation <- function(groups, dead) {
  frac <- matrix(0, length(groups), length(groups), dimnames = list(groups, groups))
  frac[, dead] <- 1
  frac
}

flows <- list()
nodes <- list()
jacobians <- list()
stability <- list()

record <- function(case, FM, ext_flows, living, BM, AE, JM, JMnorm) {
  idx <- which(FM > 0, arr.ind = TRUE)
  flows[[case]] <<- rbind(
    data.frame(case = case, from = rownames(FM)[idx[, 1]], to = colnames(FM)[idx[, 2]], value = FM[idx]),
    data.frame(case = case, ext_flows)
  )
  nodes[[case]] <<- data.frame(
    case = case, compartment = rownames(FM), living = living, biomass = unname(BM[rownames(FM)]),
    efficiency = unname(ifelse(is.na(AE[rownames(FM)]), 1, AE[rownames(FM)]))
  )
  J <- t(JM)
  idx <- which(J != 0, arr.ind = TRUE)
  jacobians[[case]] <<- data.frame(
    case = case, row = rownames(J)[idx[, 1]], col = colnames(J)[idx[, 2]], value = J[idx]
  )
  stability[[case]] <<- data.frame(case = case, lambda = abscissa(JM), lambda_d = abscissa(JMnorm))
}

# Hand web -----------------------------------------------------------------
# P takes an input of 100 and respires 10; H eats P, Det, B and C, and C eats H, so H and C eat
# each other; B eats Doc; Doc flows to Det; Det and Doc export the rest
groups <- c("P", "B", "H", "C", "Det", "Doc")
FM <- matrix(0, 6, 6, dimnames = list(groups, groups))
FM["P", c("H", "Det", "Doc")] <- c(30, 40, 20)
FM["B", c("H", "Det")] <- c(3, 7)
FM["H", c("C", "Det", "Doc")] <- c(10, 22, 5)
FM["C", c("H", "Det")] <- c(2, 4)
FM["Det", "H"] <- 10
FM["Doc", c("B", "Det")] <- c(15, 6)
ext_flows <- data.frame(
  from = c("IN", "IN", "P", "B", "H", "C", "Det", "Doc"),
  to = c("P", "Det", "CO2", "CO2", "CO2", "CO2", "OUT", "OUT"),
  value = c(100, 5, 10, 5, 8, 4, 74, 4)
)
living <- groups %in% c("P", "B", "H", "C")
BM <- c(P = 10, B = 1, H = 5, C = 2, Det = 100, Doc = 20)
AE <- c(P = 1, B = 0.6, H = 0.5, C = 0.8, Det = NA, Doc = NA)
consumption <- colSums(FM) + c(P = 100, B = 0, H = 0, C = 0, Det = 5, Doc = 0)
resp <- c(P = 10, B = 5, H = 8, C = 4, Det = 0, Doc = 0)
production <- AE * consumption - resp
predation <- rowSums(FM[, living])
GE <- production / (AE * consumption)
MR <- (production - predation) / BM
MR[c("Det", "Doc")] <- 1 # replaced by the detritus diagonal
stopifnot(all(MR[living] > 0))
model <- list(
  type = "EF", FM = FM, BM = BM, AE = AE, GE = GE,
  dead = list(names = c("Det", "Doc"), frac = defecation(groups, c("Det", "Doc"))),
  MR = MR
)
JM <- suppressWarnings(getJacobian(model, diagonal = "model", verbose = FALSE))
# With more than one dead compartment, getDiagonalDetritus multiplies the matrix
# FM[dead, -dead] by the vector AE[-dead], which R recycles down the columns, so flows meet the
# wrong efficiencies. The diagonal of a dead compartment is minus its flows to living
# compartments, each times the consumer's efficiency, and its flows to dead compartments, over its
# biomass.
dead <- c("Det", "Doc")
diag(JM)[match(dead, groups)] <-
  -(as.vector(FM[dead, living] %*% AE[living]) + rowSums(FM[dead, dead])) / BM[dead]
JMnorm <- normalizeJacobian(JM, dead_names = dead)
record("hand", FM, ext_flows, living, BM, AE, JM, JMnorm)

# Keuka --------------------------------------------------------------------
res <- readRDS(file.path(limcat, "inst", "stability", "res_current_ng.rds"))
vars <- res$results %*% t(res$model$VarA) -
  matrix(rep(res$model$VarB, each = nrow(res$results)), nrow = nrow(res$results))
colnames(vars) <- res$model$Variables
vars <- as.data.frame(vars)

PB_all <- c(
  DET = 365, PHY = 212, BAC = 212, PRO = 212, OBE = 2.02, DIP = 2.02, DRE = 1.39, HZO = 21,
  PZO = 8.3, MYS = 2.82, SSC = 1.3, AAL = 1.03, YAL = 5.59, YYP = 5.59, AYP = 0.5044, WAL = 0.98,
  YLT = 2.795, ALT = 0.5113, YCI = 2.996, ACI = 0.36, RGB = 1.8, RT = 0.5113
)
AE_all <- 1 - c(
  DET = NA, PHY = NA, BAC = 0.38, PRO = 0.38, OBE = 0.60, DIP = 0.60, DRE = 0.74, HZO = 0.30,
  PZO = 0.30, MYS = 0.15, SSC = 0.16, AAL = 0.16, YAL = 0.16, YYP = 0.16, AYP = 0.16, WAL = 0.16,
  YLT = 0.21, ALT = 0.21, YCI = 0.21, ACI = 0.21, RGB = 0.16, RT = 0.21
)
full_FM <- function(i) Flowmatrix(lim = res$model, web = res$results[i, ])
merged_FM <- function(i) {
  FM <- full_FM(i)
  FM["DET", ] <- FM["DET", ] + FM["POC", ] + FM["DOC", ]
  FM[, "DET"] <- FM[, "DET"] + FM[, "POC"] + FM[, "DOC"]
  keep <- !rownames(FM) %in% c("POC", "DOC", "Det_i", "CO2")
  FM[keep, keep]
}
groups <- rownames(merged_FM(1))
consumers <- setdiff(groups, c("DET", "PHY"))
prefix <- paste0(substr(consumers, 1, 1), tolower(substring(consumers, 2)))
column <- function(nm) sapply(nm, function(x) if (x %in% names(vars)) vars[[x]] else 0 * vars[[1]])
prod <- column(paste0(prefix, "Prod"))
consumed <- column(paste0("Consumed", prefix))
consumption <- column(paste0(prefix, "Consumption"))
colnames(prod) <- colnames(consumed) <- colnames(consumption) <- consumers
production <- cbind(DET = vars$TotalConsumedDet, PHY = vars$ConsumedPhy + vars$PhyDet, prod)[, groups]
mortality <- cbind(PHY = vars$PhyDet, prod - consumed)
BM <- colMeans(production) / PB_all[groups]
AE <- AE_all[groups]

for (s in c(1, 3000, 6000)) {
  stopifnot(all(mortality[s, ] > 0))
  GE <- c(DET = NA, PHY = NA, prod[s, ] / consumption[s, ] / AE[consumers])
  MR <- c(DET = unname(PB_all["DET"]), mortality[s, ] / BM[colnames(mortality)])
  model <- list(
    type = "EF", FM = merged_FM(s), BM = BM, AE = AE, GE = GE[groups],
    dead = list(names = "DET", frac = defecation(groups, "DET")),
    MR = MR[groups]
  )
  JM <- suppressWarnings(getJacobian(model, diagonal = "model", verbose = FALSE))
  JMnorm <- normalizeJacobian(JM, dead_names = "DET")
  # the unmerged flows, with their externals, as the LIM gives them
  FM <- full_FM(s)
  idx <- which(FM > 0, arr.ind = TRUE)
  internal <- !rownames(FM)[idx[, 1]] %in% c("Det_i", "CO2") & !colnames(FM)[idx[, 2]] %in% c("Det_i", "CO2")
  ext <- idx[!internal, , drop = FALSE]
  ext_flows <- data.frame(from = rownames(FM)[ext[, 1]], to = colnames(FM)[ext[, 2]], value = FM[ext])
  inner <- FM[!rownames(FM) %in% c("Det_i", "CO2"), !colnames(FM) %in% c("Det_i", "CO2")]
  record(paste0("keuka_", s), inner, ext_flows, rownames(inner) %in% groups[-1] & !rownames(inner) %in% c("POC", "DOC"),
         c(BM, POC = NA, DOC = NA), c(AE, POC = NA, DOC = NA), JM, JMnorm)
}

out <- function(x, name) {
  write.csv(fmt(do.call(rbind, x)), file.path("test", "fixtures", name), row.names = FALSE, quote = FALSE)
}
out(flows, "flow_jacobian_flows.csv")
out(nodes, "flow_jacobian_nodes.csv")
out(jacobians, "flow_jacobian.csv")
out(stability, "flow_jacobian_stability.csv")
