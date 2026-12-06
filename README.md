# Dimensijos mažinimas klasterizavime

## Tikslas: Išskirti ir apibrėžti deimantų duomenų aibėje susidariusius klasterius

### Darbo plano aprašymas:

1. Paruošti duomenų aibę
    - Užpildyti praleistas reikšmes
    - Panaikinti išskirtis
    - Panaikinti koreliuotus požymius
    - Sunormuoti
2. Sukurti 5 aibes tolesniam darbui:
    - Orginali
    - PCA (5-6 dimencijų)
    - PCA (2 dimencijų)
    - UMAP (5-6 dimencijų)
    - UMAP (2 dimencijų)
3. Pasirinkti požymius, pagal kuriuos bus atliekamas klasterizavimas (atrinkti požymiai kurių kor. kof. < 95%)
4. Nustatyti optimalų klasterių skaičių naudojant:
    - Empyrinį metodą
    - Elbow metodą
    - Vidutinio silueto
    - Kelio metodą
    - Dendogramą
5. Kiekvienu klasifikavimo algoritmu (K-means, hierarchinis, DBSCAN) praeiti pro visas aibes ir:
    - Apskaičiuoti:
        - Vidinius matus:
            - Silhouette
            - Calinski–Harabasz
            - Davies–Bouldin
        - Išorinius matus:
            - Jaccard
            - ARI
            - NMI
        - Stabilumo eksperimentas
    - Bendrai visiems:
        - Sudaryti graifkų matricą
        - Įrašyti matus į lentelę
6. Interpretuoti ir aprašyti patį geriausią algoritmą

---

## Projekto struktūra

```
ml3/
├── main.r                        # Pagrindinis paleidimo failas 
├── a05/
│   ├── A05.csv                   # Žali duomenys (4200 eilučių, 20 stulpelių)
│   └── A05_aprasymas.txt         # Duomenų aprašymas
├── src/
│   ├── pre_processing.r          # 1 užduotis: duomenų paruošimas (5 funkcijos-pozistemiai)
│   ├── 01_pre_processing.r       # Pozistemių iškvietimai (main.r šaltinis)
│   ├── 02_reduce_dimensions.r    # 2 užduotis: PCA ir UMAP (po 2 ir 6 dims)
│   ├── 03_find_optimal_clusters.r# 3 užduotis: optimalaus k nustatymas (elbow/silueto/kelio/empyrinis)
│   ├── 04_cluster_datasets.r     # 4 užduotis: klasterizavimas 3 algoritmais + matai
│   └── 05_stability_experiment.r # 5 užduotis: stabilumo eksperimentas (10 imčių po 80%)
├── misc/
│   ├── hierarchical_params.r    # Hierarchinio alg. parametrų tyrimas (8 susiejimai × 5 metrikos)
│   └── hierarchical_params2.r    # Parametrų tyrimas II (single/complete/average × 3 metrikos + ward.D2)
├── datasets/                     # Sugeneruoti rinkiniai (paleidimo metu atsiranda)
└── visuals/
    ├── optimal_clusters/         # 3 užduoties grafikai (elbow, silueto, kelio, palyginimas)
    ├── clustering_summary/        # 4 užduoties grafikai + clustering_metrics.csv
    └── stability/                # 5 užduoties grafikai + stability_*.csv
```

## Paleidimo gidas

### Reikalavimai

- **R** ≥ 4.2 ([cran.r-project.org](https://cran.r-project.org))
- R paketai: `ggplot2`, `cluster`, `dbscan`, `FNN`, `umap`
- Neprivilegijuota aplinka (jokių root teisių nereikia)

### 1. Parsisiuntimas

```bash
# su git
git clone https://github.com/OLOZ4/ml3
cd ml3

# arba be git: "Code" -> "Download ZIP" -> išarchyvuoti -> cd ml3
```

### 2. R paketų įdiegimas

```r
# R konsolėje:
install.packages(c("ggplot2", "cluster", "dbscan", "FNN", "umap"))
```

### 3. Paleidimas

```bash
cd ml3
Rscript main.r
```

Viskas vykdoma iš eilės ir spausdina eigą į konsolę:

1. **Duomenų paruošimas** (~1 min) — užpildo neteisingas reikšmes pagal sutariančias formules, šalina išskirtis (IQR), koreliuojančius požymius (|r| ≥ 0.95), z-normalizuoja → `datasets/a05.csv`
2. **Dimensijų mažinimas** (~1 min) — PCA ir UMAP projekcijos (2 ir 6 dims) → `datasets/a05_pca_*.csv`, `a05_umap_*.csv`
3. **Optimalaus k nustatymas** (~2 min) — elbow, silueto, kelio ir empiriniai metodai → `visuals/optimal_clusters/`
4. **Klasterizavimas** (~3 min) — k-means / hierarchinis (Ward) / DBSCAN visose 5 erdvėse, vidiniai + išoriniai matai → `visuals/clustering_summary/clustering_metrics.csv` + 15 grafikų + matrica
5. **Stabilumo eksperimentas** (~13 min) — 10 imčių po 80%, 675 poriniai palyginimai → `visuals/stability/`

**Viso ~20 min.** (priklausomai nuo kompiuterio; stabilumo eksperimentas vyksta ilgokai dėl UMAP pakartotinių paleidimų.)

### 4. Rezultatų peržiūra

Po paleidimo svarbiausi failai:

| Failas | Turinys |
|---|---|
| `datasets/a05.csv` | Paruoštas rinkinys (4114 × 9) |
| `visuals/clustering_summary/clustering_metrics.csv` | Visų 15 kombinacijų matai vienoje lentelėje |
| `visuals/clustering_summary/clustering_matrix.png` | Grafikų matrica (algoritmas × erdvė) |
| `visuals/stability/stability_summary.csv` | Stabilumas: ARI/NMI/Jaccard vidurkis ± SN |
| `visuals/stability/stability_ari_boxplot.png` | ARI pasiskirstymai pagal erdvę/alg. |
| `visuals/stability/stability_convergence.png` | Pakankamumo kreivė (N = 3, 5, 10) |
