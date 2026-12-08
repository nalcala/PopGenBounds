# Load package ---------------
library(PopGenBounds)

# Load data ----
dir_data <- "C:/Users/limy/OneDrive - International Agency for Research on Cancer/Documents/NoahCollab/code/MS_panNEN_organoids/data"
load(file.path(dir_data, "Organoids_CCF_clusters_dataset_fracs_list.RData"))
organoids_ccf_data <- dataset_fracs_list

## Select samples for analysis ----
selected <- c("SINET8", "SINET9", "LNET6", "LNET10", "LCNEC3", "LCNEC4", "PANEC1")
data_samples <- organoids_ccf_data[selected]

# Process data -----

#unparse column names first
LCNEC4 <- do.call(data.frame, c(as.list(organoids_ccf_data[["LCNEC4"]]), check.names = FALSE))
flat <- LCNEC4

# filter out clonal mutations
LCNEC4_subclonal <- filter_clonal(LCNEC4, K=3)

# CCF and depth columns, paired by sample name
ccf_cols <- grep("^subclonal\\.fractions\\.", names(LCNEC4_subclonal), value = TRUE)
dp_cols  <- sub("^subclonal\\.fractions\\.", "DP.", ccf_cols)
K        <- length(ccf_cols)

# check for duplicated rows
cat("duplicated mutations:", sum(duplicated(LCNEC4_subclonal[, c("chr", "pos")])), "\n")

# check for missing values
cat("missing CCF / DP:", sum(is.na(LCNEC4_subclonal[, ccf_cols])), "/", sum(is.na(LCNEC4_subclonal[, dp_cols])), "\n")

# Compute differentiation -------

CCF <- as.matrix(LCNEC4_subclonal[, ccf_cols])
DP  <- as.matrix(LCNEC4_subclonal[, dp_cols])

identical(dim(CCF), dim(DP))

L <- nrow(CCF)# original data
obs <- diff_biallelic(CCF)                                   # loci x 4
stat_names <- colnames(obs)

# Plot differentiation statistics ------
# check that the plot is consistent with previous results
gg <- ggbounds_raw(M = obs[, "M"], FST = obs[, "FST"], GpST = obs[, "G'ST"], D = obs[, "D"],
                   K = ncol(CCF))
gg[[1]] + gg[[2]] + gg[[3]]

# normalized statistics
gg_n <- ggbounds_norm(M = obs[, "M"], FST = obs[, "FST"], GpST = obs[, "G'ST"], D = obs[, "D"],
                   K = ncol(CCF))
gg_n[[1]] + gg_n[[2]] + gg_n[[3]]



# Check normalized values ------

# test example
K <- 2
M <- c(0.55, 0.7, 0.85, 0.95)

all.equal(Fup(K, M),  sapply(M, function(m) Fup(K, m)))     # TRUE
all.equal(Gpup(K, M), sapply(M, function(m) Gpup(K, m)))    # TRUE?
all.equal(Dup(K, M),  sapply(M, function(m) Dup(K, m)))     # TRUE?


# Compute bootstrap confidence intervals --------
res_LCNEC4 <- boot_ccf(LCNEC4_subclonal, ccf_cols = ccf_cols, dp_cols = dp_cols, B = 1000)


# check results
e   <- "LCNEC4"
est <- res_ccf[[e]]$estimate

# stats of computed CI for normaised statsitcs
f_norm   <- est[est$statistic == "FST_norm", ]
summary(f_norm$value)
summary(f_norm$value_upper)
summary(f_norm$value_bias)

# for mean values
res_ccf[[e]]$mean


