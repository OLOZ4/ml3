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

# parametrai ir klasteriu skaicius (pagal eksperimento konfiguracija)
params_of <- c(kmeans = "nstart=25, seed 75",
               hierarchical = "ward.D2",
               dbscan = "eps=1.73, minPts=50")
k_of <- c(kmeans = 3, hierarchical = 2, dbscan = 2)   # numatyti k
# dbscan UMAP erdvese randa 1 klasteri (fiksuotas eps netinka UMAP skalei)
k_dbscan_umap <- 1

rows <- list()
for (sp in spaces) for (al in algos) {
  ri <- int[int$space == sp & int$algorithm == al, ][1, ]
  re <- ext[ext$space == sp & ext$algorithm == al, ][1, ]
  rs <- sta[sta$space == sp & sta$algorithm == al, ][1, ]
  is_ref <- sp == "original"
  k_val <- if (al == "dbscan" && grepl("^umap", sp)) k_dbscan_umap else k_of[al]
  na_row <- al == "dbscan" && grepl("^umap", sp)
  fmt <- function(mean, sd, f) if (na_row || is.na(mean)) "—" else
    sprintf(f, mean, sd)
  rows[[length(rows) + 1]] <- data.frame(
    erdve = sp,
    algoritmas = al,
    parametrai = params_of[al],
    k = k_val,
    silueto = fmt(ri$silhouette_mean, ri$silhouette_sd, "%.3f ± %.3f"),
    CH     = fmt(ri$ch_mean, ri$ch_sd, "%.0f ± %.0f"),
    DBI    = fmt(ri$dbi_mean, ri$dbi_sd, "%.2f ± %.2f"),
    jaccard_vs_atskaita = if (is_ref) "atskaita" else
      fmt(re$jaccard_mean, re$jaccard_sd, "%.3f ± %.3f"),
    ARI_vs_atskaita = if (is_ref) "atskaita" else
      fmt(re$ari_mean, re$ari_sd, "%.3f ± %.3f"),
    NMI_vs_atskaita = if (is_ref) "atskaita" else
      fmt(re$nmi_mean, re$nmi_sd, "%.3f ± %.3f"),
    stabilumas_ARI = if (nrow(rs) == 0 || is.na(rs$ari_mean)) "— (1 klasteris)" else
      sprintf("%.3f ± %.3f", rs$ari_mean, rs$ari_sd)
  )
}

master <- do.call(rbind, rows)
write.csv(master, "visuals/stability/master_table.csv", row.names = FALSE)
print(master, row.names = FALSE)
