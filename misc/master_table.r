# MISC: visu rezultatu apibendrinimo lentele
# vidiniai matai (is imciu: silueto/CH/DBI vidurkis per 10 imciu)
# isoriniai matai (imtis vs atskaita: Jaccard/ARI/NMI vidurkis)
# stabilumas (porinis ARI tarp imciu, is seniau)
# originalios erdves eilutes isoriniuose matuose = "atskaita"

int <- read.csv("visuals/stability/stability_internal.csv")
ext <- read.csv("visuals/stability/stability_external.csv")
sta <- read.csv("visuals/stability/stability_summary.csv")

# kai kurie CSV gali buti irasyti su tarpais/kabutemis — konvertuojam
num_cols <- function(df) {
  for (cn in names(df)) {
    v <- trimws(as.character(df[[cn]]))
    v[v == "NA"] <- NA_character_
    conv <- suppressWarnings(as.numeric(v))
    if (!any(is.na(conv) & !is.na(v)))
      df[[cn]] <- conv
    else
      df[[cn]] <- v
  }
  df
}
int <- num_cols(int); ext <- num_cols(ext); sta <- num_cols(sta)

spaces <- c("original", "pca_2", "pca_6", "umap_2", "umap_6")
algos  <- c("kmeans", "hierarchical", "dbscan")

rows <- list()
for (sp in spaces) for (al in algos) {
  ri <- int[int$space == sp & int$algorithm == al, ][1, ]
  re <- ext[ext$space == sp & ext$algorithm == al, ][1, ]
  rs <- sta[sta$space == sp & sta$algorithm == al, ][1, ]
  is_ref <- sp == "original"
  rows[[length(rows) + 1]] <- data.frame(
    erdve = sp,
    algoritmas = al,
    silueto = sprintf("%.3f ± %.3f", ri$silhouette_mean, ri$silhouette_sd),
    CH     = sprintf("%.0f ± %.0f", ri$ch_mean, ri$ch_sd),
    DBI    = sprintf("%.2f ± %.2f", ri$dbi_mean, ri$dbi_sd),
    jaccard_vs_atskaita = if (is_ref) "atskaita" else
      sprintf("%.3f ± %.3f", re$jaccard_mean, re$jaccard_sd),
    ARI_vs_atskaita = if (is_ref) "atskaita" else
      sprintf("%.3f ± %.3f", re$ari_mean, re$ari_sd),
    NMI_vs_atskaita = if (is_ref) "atskaita" else
      sprintf("%.3f ± %.3f", re$nmi_mean, re$nmi_sd),
    stabilumas_ARI = if (nrow(rs) == 0 || is.na(rs$ari_mean)) "— (1 klasteris)" else
      sprintf("%.3f ± %.3f", rs$ari_mean, rs$ari_sd)
  )
}

master <- do.call(rbind, rows)
write.csv(master, "visuals/stability/master_table.csv", row.names = FALSE)
print(master, row.names = FALSE)
