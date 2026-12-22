# Figure 4 (drawn in BioRender): number of sub-populations K and of subclonal SNVs per experiment,
# as in the table of panel (b).
source("paper_scripts/helpers_organoids.R")

fig4_table <- data.frame(experiment = organoid_titles[organoid_order],
                         K    = sapply(organoid_stats[organoid_order], `[[`, "K"),
                         SNVs = sapply(organoid_stats[organoid_order], function(o) nrow(o$stats)),
                         row.names = NULL)
print(fig4_table)
