# Intrusion Detection in Network Traffic: Supervised and Unsupervised Learning

Final project for the **Machine Learning and Data Mining** course at ESI-SBA (Higher School of Computer Science 08 May 1945, Sidi Bel Abbès), 2026–2027, supervised by Dr. H. Naoum.

**Team:** Khiter Sara Nadjet · Fadla Rekia · Adjeneg Nour Elhouda

| Family | Dataset | Methods | Test result |
|---|---|---|---|
| Supervised | UNSW-NB15 (network flows, normal vs attack) | KNN, decision tree | F1 0.879 / 0.886 |
| Unsupervised | N-BaIoT (IoT doorbell infected by Mirai and Gafgyt) | K-means, DBSCAN | benign vs botnet F1 0.999 / 0.995 |

## Key points
- **Cleaning:** official train and test files merged, duplicates and conflicting records removed (257,673 → 151,239 rows), so no flow appears in both training and testing.
- **Split first:** stratified 70/30 split before any transformation; scaling, capping, feature selection and PCA are learned on the training set only.
- **Method-specific preprocessing:** KNN gets log, IQR capping, min-max, one-hot and a 62 → 32 attribute reduction; the tree only gets constructed ratio attributes.
- **Evaluation:** holdout, random sampling, 10-fold CV, leave-one-out, train vs test error, with vs without preprocessing. KNN and the tree tie in accuracy; the tree is deployed because it is faster and readable.
- **Clustering:** signed log, z-score, PCA (115 → 13). k = 14 and eps = 1.135 / minPts = 26 chosen by the silhouette. Labels are hidden during clustering and only used afterwards to check the clusters.

## Structure
- `01`–`07`: UNSW-NB15 (inspection, cleaning, split, KNN preprocessing, KNN, decision tree)
- `08`–`10`: N-BaIoT (preparation, transformation, K-means and DBSCAN)
- `11`–`12`: evaluation methods for both parts
- `app/app.R`: Shiny application · `models/`: fitted models · `results/`: tables and figures

## How to run
1. Install R and the packages: `tidyverse, caret, class, rpart, rpart.plot, cluster, clusterSim, dbscan, FSelectorRcpp, corrplot, gridExtra, shiny, bslib`.
2. Download the data (not included because of its size):
   - [UNSW-NB15](https://research.unsw.edu.au/projects/unsw-nb15-dataset) → `data/unsw/unsw_train.csv` and `unsw_test.csv`
   - [N-BaIoT](https://archive.ics.uci.edu/dataset/442/detection+of+iot+botnet+attacks+n+baiot), device 1 (Danmini doorbell) → the 11 CSV files in `data/nbaiot/`
3. Run the scripts in order from `01` to `12` (fixed seeds, reproducible), then `shiny::runApp("app")`.