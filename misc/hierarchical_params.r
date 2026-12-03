# =============================================================================
#  MISC: hierarchinio algoritmo parametrų tyrimas
#
#  Tikslas: įrodyti, kad geriausias susiejimo metodas yra "ward.D2",
#  o atstumo metrika — euklidinė.
#
#  Ką daro:
#    1. Imamas apdorotas rinkinys (datasets/a05.csv, 8 z-skaliuoti požymiai)
#    2. Hierarchinis klasterizavimas (hclust + cutree, k = 2) kiekvienai
#       susiejimo metodo x atstumo metrikos kombinacijai
#    3. Kiekvienai kombinacijai skaičiuojami vidiniai matai:
#       silueto plotis, Calinski-Harabasz, Davies-Bouldin
#    4. Rezultatas: lentelė (parametrai + matai) → misc/hierarchical_params.csv
#       + grafikas (silueto reikšmės pagal kombinaciją)
#
#  PASTABA: Ward metodai (ward.D, ward.D2) apibrėžti TIK euklidinei
#  metrikai — kitoms metrikoms jie matematiskai negalioja (R perspėja).
#  Tai dalis argumentacijos: ward.D2 + Euclidean nėra atsitiktinis parinkimas.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(cluster)
})

# ---- nustatymai ---------------------------------------------------------------
settings_hier_params <- list(
  data_file   = "../datasets/a05.csv",
  k           = 2,                          # klasterių skaičius (kaip UŽDUOTYJE 4)
  linkages    = c("ward.D2", "ward.D", "single", "complete",
                  "average", "centroid", "median", "mcquitty"),
  distances   = c("euclidean", "maximum", "manhattan", "canberra", "minkowski"),
  minkowski_p = 3,                          # minkowski pagalstinė laipsnis
  # degeneruoti padalinimai (pvz. 4112/2) filtruojami: minimalus klasterio
  # dydis kaip % nuo visų eilučių; jų siluetas dirbtinai aukštas
  min_cluster_pct = 5,
  output_csv  = "hierarchical_params.csv",
  output_png  = "hierarchical_params.png"
)

# vidiniai matai (tos pačios formulės kaip UŽDUOTYJE 4, savarankiškos kopijos)
silhouette_of <- function(x, cl) {
  if (length(unique(cl)) < 2) return(NA_real_)
  mean(cluster::silhouette(as.integer(cl), dist(x))[, "sil_width"])
}
ch_of <- function(x, cl) {
  x <- as.matrix(x); ids <- sort(unique(cl)); k <- length(ids); n <- nrow(x)
  if (k < 2 || k >= n) return(NA_real_)
  centers <- as.matrix(aggregate(x, by = list(g = cl), mean)[, -1])
  Wk <- sum(sapply(seq_len(k), function(i) {
    m <- x[cl == ids[i], , drop = FALSE]
    sum((sweep(m, 2, centers[i, ]))^2)
  }))
  Bk <- sum(sapply(seq_len(k), function(i)
    sum(cl == ids[i]) * sum((centers[i, ] - colMeans(x))^2)))
  (Bk / (k - 1)) / (Wk / (n - k))
}
db_of <- function(x, cl) {
  x <- as.matrix(x); ids <- sort(unique(cl)); k <- length(ids)
  if (k < 2) return(NA_real_)
  centers <- as.matrix(aggregate(x, by = list(g = cl), mean)[, -1])
  S <- sapply(seq_len(k), function(i) {
    m <- x[cl == ids[i], , drop = FALSE]
    mean(sqrt(rowSums((sweep(m, 2, centers[i, ]))^2)))
  })
  mean(sapply(seq_len(k), function(i)
    max(sapply(setdiff(seq_len(k), i), function(j)
      (S[i] + S[j]) / sqrt(sum((centers[i, ] - centers[j, ])^2))))))
}

# ---- vykdymas -----------------------------------------------------------------
run_hierarchical_params <- function() {
  s <- settings_hier_params

  d <- read.csv(s$data_file, check.names = FALSE)
  x <- as.matrix(d[, setdiff(names(d), "class")])
  cat("Rinkinys:", s$data_file, "—", nrow(x), "eilutės,", ncol(x), "požymiai\n")
  cat("k =", s$k, "\n\n")

  results <- data.frame()
  for (linkage in s$linkages) {
    for (dist_method in s$distances) {

      # Ward reikalauja euklidinės metrikos — kitos kombinacijos negalios
      ward <- linkage %in% c("ward.D", "ward.D2")
      if (ward && dist_method != "euclidean") {
        results <- rbind(results, data.frame(
          linkage = linkage, distance = dist_method,
          cluster_sizes = NA_character_,
          silhouette = NA, calinski_harabasz = NA, davies_bouldin = NA,
          valid = FALSE, note = "ward metodai apibrėžti tik euklidei metrikai"))
        next
      }

      dm <- if (dist_method == "minkowski")
        dist(x, method = "minkowski", p = s$minkowski_p) else dist(x, method = dist_method)

      hc <- tryCatch(hclust(dm, method = linkage), error = function(e) e)
      if (inherits(hc, "error")) {
        results <- rbind(results, data.frame(
          linkage = linkage, distance = dist_method,
          cluster_sizes = NA_character_,
          silhouette = NA, calinski_harabasz = NA, davies_bouldin = NA,
          valid = FALSE, note = "hclust klaida"))
        next
      }
      cl <- cutree(hc, k = s$k)
      sizes <- table(cl)
      min_size <- round(nrow(x) * s$min_cluster_pct / 100)

      if (length(sizes) < 2) {
        results <- rbind(results, data.frame(
          linkage = linkage, distance = dist_method,
          cluster_sizes = paste(sizes, collapse = "/"),
          silhouette = NA, calinski_harabasz = NA, davies_bouldin = NA,
          valid = FALSE, note = "susiliejo i 1 klasteri"))
        next
      }
      if (min(sizes) < min_size) {
        results <- rbind(results, data.frame(
          linkage = linkage, distance = dist_method,
          cluster_sizes = paste(sizes, collapse = "/"),
          silhouette = round(silhouette_of(x, cl), 4),
          calinski_harabasz = round(ch_of(x, cl), 1),
          davies_bouldin = round(db_of(x, cl), 4),
          valid = FALSE,
          note = sprintf("degeneruota: maziausias klasteris %d < %d (%.0f%% riba)",
                         min(sizes), min_size, s$min_cluster_pct)))
        next
      }

      results <- rbind(results, data.frame(
        linkage = linkage, distance = dist_method,
        cluster_sizes = paste(sizes, collapse = "/"),
        silhouette = round(silhouette_of(x, cl), 4),
        calinski_harabasz = round(ch_of(x, cl), 1),
        davies_bouldin = round(db_of(x, cl), 4),
        valid = TRUE, note = ""))
    }
  }

  # rikiuojam pagal siluetą mažėjančiai
  results <- results[order(-results$silhouette), ]
  write.csv(results, s$output_csv, row.names = FALSE)

  cat("Rezultatai (rikiuota pagal siluetą):\n")
  print(results[, 1:6], row.names = FALSE)

  # grafikas: siluetas pagal kombinaciją
  plot_df <- results[results$valid, ]
  plot_df$combo <- paste0(plot_df$linkage, " / ", plot_df$distance)
  plot_df$combo <- factor(plot_df$combo, levels = plot_df$combo[order(plot_df$silhouette)])
  best <- plot_df$combo[which.max(plot_df$silhouette)]

  p <- ggplot(plot_df, aes(x = combo, y = silhouette, fill = combo == best)) +
    geom_col(show.legend = FALSE) +
    coord_flip() +
    scale_fill_manual(values = c("grey70", "#A23B72")) +
    labs(title = "Hierarchinio klasterizavimo parametrų tyrimas",
         subtitle = sprintf("k = %d; rikiuota pagal silueto plotį; pažymėta geriausia kombinacija",
                            s$k),
         x = "susiejimo metodas / atstumo metrika", y = "Silueto plotis") +
    theme_minimal(base_size = 12)
  ggsave(s$output_png, p, width = 10, height = 8, dpi = 150, units = "in")

  cat("\nIšvestis:", s$output_csv, "ir", s$output_png, "\n")
  cat("Geriausia kombinacija:", as.character(best), "\n")
  invisible(results)
}

run_hierarchical_params()
