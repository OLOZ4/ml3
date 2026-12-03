# =============================================================================
#  MISC: hierarchinio algoritmo parametrų tyrimas — II dalis
#
#  Susiejimo metodai: single, complete, average
#  Atstumo metrikos:  euclidean, manhattan, cosine
#  k = 2 (kaip UŽDUOTYJE 4), rinkinys datasets/a05.csv (8 z-skaliuoti požymiai)
#
#  Pastaba: hclust() nėra įtaisyto cosine — atstumų matrica konstruojama
#  rankiniu būdu (1 - kosininis panašumas pagal poras).
#
#  Išvestis: misc/hierarchical_params2.csv + hierarchical_params2.png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(cluster)
})

# ---- nustatymai ---------------------------------------------------------------
settings_hier_params2 <- list(
  data_file   = "../datasets/a05.csv",
  k           = 2,
  linkages    = c("single", "complete", "average"),
  distances   = c("euclidean", "manhattan", "cosine"),
  # prideta referencine kombinacija is UZDUOTIES 4 (parodymui grafike)
  include_ward = TRUE,
  ward_linkage = "ward.D2",
  ward_distance = "euclidean",
  min_cluster_pct = 5,          # degeneruotu padalinimu filtras
  output_csv  = "hierarchical_params2.csv",
  output_png  = "hierarchical_params2.png"
)

# ---- vidiniai matai (tos pacios formules kaip UŽDUOTYJE 4) -------------------
silhouette_of <- function(x, cl, dm) {
  if (length(unique(cl)) < 2) return(NA_real_)
  mean(cluster::silhouette(as.integer(cl), dm)[, "sil_width"])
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

# ---- atstumu matricos ---------------------------------------------------------
dist_matrix <- function(x, method) {
  if (method == "euclidean") return(dist(x, method = "euclidean"))
  if (method == "manhattan") return(dist(x, method = "manhattan"))
  if (method == "cosine") {
    # 1 - kosininis panašumas (pmax nuima dim atributa – atstatom ji)
    xx <- as.matrix(x)
    norm <- sqrt(rowSums(xx^2))
    norm[norm == 0] <- 1e-12
    xn <- xx / norm
    cos_sim <- tcrossprod(xn)               # nxn panašumo matrica
    d <- matrix(pmax(0, 1 - cos_sim), nrow = nrow(xx),
                ncol = nrow(xx))
    as.dist(sqrt(d))
  } else {
    stop("nežinoma metrika: ", method)
  }
}

# ---- vykdymas -----------------------------------------------------------------
run_hierarchical_params2 <- function() {
  s <- settings_hier_params2

  d <- read.csv(s$data_file, check.names = FALSE)
  x <- as.matrix(d[, setdiff(names(d), "class")])
  cat("Rinkinys:", s$data_file, "—", nrow(x), "eilutės,", ncol(x), "požymiai\n")
  cat("k =", s$k, "\n\n")

  results <- data.frame()
  for (dist_method in s$distances) {
    dm <- dist_matrix(x, dist_method)
    for (linkage in s$linkages) {
      hc <- hclust(dm, method = linkage)
      cl <- cutree(hc, k = s$k)
      sizes <- table(cl)
      min_size <- round(nrow(x) * s$min_cluster_pct / 100)

      row <- data.frame(linkage = linkage, distance = dist_method,
                        cluster_sizes = paste(sizes, collapse = "/"))

      if (length(sizes) < 2) {
        row$valid <- FALSE; row$note <- "susiliejo i 1 klasteri"
        row$silhouette <- NA; row$calinski_harabasz <- NA; row$davies_bouldin <- NA
      } else if (min(sizes) < min_size) {
        row$valid <- FALSE
        row$note <- sprintf("degeneruota: maziausias klasteris %d < %d (%.0f%% riba)",
                            min(sizes), min_size, s$min_cluster_pct)
        row$silhouette <- round(silhouette_of(x, cl, dm), 4)
        row$calinski_harabasz <- round(ch_of(x, cl), 1)
        row$davies_bouldin <- round(db_of(x, cl), 4)
      } else {
        row$valid <- TRUE; row$note <- ""
        row$silhouette <- round(silhouette_of(x, cl, dm), 4)
        row$calinski_harabasz <- round(ch_of(x, cl), 1)
        row$davies_bouldin <- round(db_of(x, cl), 4)
      }
      results <- rbind(results, row)
    }
  }

  # referencine ward.D2 / euclidean kombinacija (is UZDUOTIES 4)
  # + ward.D2 su manhattan/cosine: hclust leis jas apskaiciuoti, bet Ward
  #   tikslo funkcija apibrèžta tik euklidei metrikai — pažymimos kaip
  #   metodiskai netinkamos (naudinga parodyti, kad ir jos nekonkuruoja)
  if (s$include_ward) {
    for (wdist in c(s$ward_distance, "manhattan", "cosine")) {
      dm_w <- dist_matrix(x, wdist)
      cl_w <- cutree(hclust(dm_w, method = s$ward_linkage), k = s$k)
      sizes_w <- table(cl_w)
      row_w <- data.frame(linkage = s$ward_linkage, distance = wdist,
                          cluster_sizes = paste(sizes_w, collapse = "/"))
      if (wdist == s$ward_distance) {
        row_w$valid <- TRUE; row_w$note <- ""
      } else {
        row_w$valid <- FALSE
        row_w$note <- "ward.D2 apibrėžtas tik euklidei — tik demonstracijai"
      }
      row_w$silhouette <- round(silhouette_of(x, cl_w, dm_w), 4)
      row_w$calinski_harabasz <- round(ch_of(x, cl_w), 1)
      row_w$davies_bouldin <- round(db_of(x, cl_w), 4)
      results <- rbind(results, row_w)
    }
  }

  results <- results[order(-results$silhouette), ]
  write.csv(results, s$output_csv, row.names = FALSE)

  cat("Rezultatai (rikiuota pagal siluetą):\n")
  print(results[, c("linkage", "distance", "cluster_sizes",
                   "silhouette", "calinski_harabasz", "davies_bouldin",
                   "valid", "note")], row.names = FALSE)

  # grafikas: siluetas + CH kiekvienai kombinacijai
  plot_df <- results
  plot_df$combo <- paste0(plot_df$linkage, " / ", plot_df$distance)
  plot_df$combo <- factor(plot_df$combo,
                          levels = plot_df$combo[order(plot_df$silhouette)])
  plot_df$status <- ifelse(!plot_df$valid, "degeneruota",
                    ifelse(plot_df$linkage == "ward.D2", "ward.D2 (referencinis)",
                           "galioja"))

  p <- ggplot(plot_df, aes(x = combo, y = silhouette, fill = status)) +
    geom_col(show.legend = TRUE) +
    coord_flip() +
    scale_fill_manual(values = c("galioja" = "#A23B72",
                                 "ward.D2 (referencinis)" = "#2E86AB",
                                 "degeneruota" = "grey65"),
                      name = NULL) +
    labs(title = "Hierarchinis klasterizavimas: single / complete / average + ward.D2",
         subtitle = "Metrikos: euclidean, manhattan, cosine; k = 2 (degeneruoti padalinimai — pilki)",
         x = "susiejimo metodas / atstumo metrika", y = "Silueto plotis") +
    theme_minimal(base_size = 12)
  ggsave(s$output_png, p, width = 10, height = 6, dpi = 150, units = "in")

  cat("\nIšvestis:", s$output_csv, "ir", s$output_png, "\n")
  invisible(results)
}

run_hierarchical_params2()
