# BVG-7003 · Devoir 3 — GWAS chez le soja africain

Quels marqueurs sont associés à la biomasse aérienne relative du soja en conditions d’inoculation et de fertilisation ? Ce guide utilise **un script R, un phénotype (SDWi/SDWf), les 20 chromosomes et un modèle (FarmCPU)**.

Le rapport SDWi/SDWf divise la masse sèche des parties aériennes des plantes inoculées par celle des plantes fertilisées. Un rapport de 0,8 signifie que la première représente 80 % de la seconde. Cette mesure décrit la croissance relative et ne mesure pas directement la quantité d’azote fixée.

## 1. Installer les outils

1. Télécharger [R sur le site du CRAN](https://cran.r-project.org/). Sous Windows, choisir **Download R for Windows → base** et lancer le programme d’installation. Sous macOS, choisir le fichier .pkg correspondant au processeur Apple Silicon ou Intel. Sous Linux, suivre les instructions de sa distribution.
2. Installer [RStudio Desktop](https://posit.co/download/rstudio-desktop/) pour le même système. Ouvrir RStudio et saisir `R.version.string` dans la console pour vérifier que R est disponible.
3. Installer les paquets dans la console avec une connexion Internet. Si un paquet manque au démarrage, le script lance cette commande pour les trois paquets.

```r
install.packages(c("rMVP", "data.table", "bigmemory"))
```

| Outil | Version de référence | Utilisation |
|---|---|---|
| R | 4.6.1 | ACP, corrections statistiques et graphiques |
| rMVP | 1.4.6 | GWAS avec FarmCPU |
| data.table | 1.18.6.1 | Lecture, filtrage et export des tableaux |
| bigmemory | 4.6.6 | Conversion des génotypes au format attendu par rMVP |

Les graphiques utilisent les fonctions de base de R. Les paquets ggplot2 et dplyr sont facultatifs et ne sont pas utilisés ici. Les versions complètes figurent dans [bilan.txt](resultats_SDW_FarmCPU/bilan.txt).

## 2. Cloner le dépôt GitHub dans RStudio et lancer l’analyse

### Cloner le dépôt lors de la première utilisation

Si le dépôt est déjà cloné, passer directement à [Ouvrir le script](#ouvrir-le-script).

1. Sur la page GitHub du dépôt, cliquer sur le bouton vert **Code**, sélectionner **HTTPS** et copier l’URL de clonage.
2. Dans RStudio, choisir **File → New Project → Version Control → Git**.
3. Dans **Repository URL**, coller l’URL copiée sur GitHub.
4. Dans **Project directory name**, conserver le nom proposé ou choisir un nom pour le nouveau dossier local.
5. Dans **Create project as subdirectory of**, cliquer sur **Browse…** et choisir le dossier parent, par exemple **Documents**. RStudio y créera le dossier du projet.
6. Cliquer sur **Create Project**. Une fois le clonage terminé, RStudio ouvre le projet. Vérifier dans l’onglet **Files** que le script, le README et le dossier `test/` sont présents.

**Si Git est indisponible**, installer [Git](https://git-scm.com/downloads), puis redémarrer RStudio. Si nécessaire, vérifier que le chemin **Git executable** pointe vers Git dans **Tools → Global Options → Git/SVN**. Consulter le [guide de Posit sur le contrôle de version](https://docs.posit.co/ide/user/ide/guide/tools/version-control.html).

### Méthode 2 — Cloner le dépôt à partir du terminal

Il est également possible de cloner le dépôt directement à partir du terminal, à condition que [Git](https://git-scm.com/downloads) soit installé sur votre ordinateur.

1. Ouvrir le terminal et se placer dans le répertoire où vous souhaitez enregistrer le projet.

2. Cloner le dépôt GitHub avec la commande suivante :

```bash
git clone https://github.com/JPhilippeBeaulieu/BVG-7003-Devoir-3-GWAS.git
```

3. Accéder au répertoire du projet :

```bash
cd BVG-7003-Devoir-3-GWAS
```

4. Ouvrir le fichier `GWAS_20chr.R` dans RStudio et cliquer sur **Source** pour lancer l'analyse.

Il est également possible d'exécuter directement le script depuis le terminal avec la commande suivante :

```bash
Rscript GWAS_20chr.R
```

Les résultats seront automatiquement enregistrés dans le dossier `resultats_SDW_FarmCPU/`, situé à la racine du projet.

> **Note :** Le clonage du dépôt permet de récupérer l'ensemble des fichiers nécessaires à la reproduction de l'analyse, notamment le script R, les données de test, le README et les résultats de référence.


### Ouvrir le script

Dans l’onglet **Files**, cliquer sur [GWAS_20chr.R](GWAS_20chr.R) à la racine du projet. Pour reprendre le travail plus tard, ouvrir le fichier `.Rproj` créé lors du clonage. Le script repère le dossier `test/` à côté du fichier R sans appel à `setwd()`.

### Choisir la source des données

Dans `GWAS_20chr.R`, rechercher `utiliser_test <- TRUE`. Conserver cette ligne pour utiliser les fichiers fournis ou remplacer `TRUE` par `FALSE` pour partir des fichiers originaux. Enregistrer le script avant de cliquer sur **Source**.

| Option | Données de test (par défaut) | Données originales |
|---|---|---|
| Paramètre | `utiliser_test <- TRUE` | `utiliser_test <- FALSE` |
| Source | Dossier `test/` | Figshare, puis dossier `donnees/` |
| Connexion Internet après installation | Non, si les deux fichiers de test sont présents | Oui pour télécharger les fichiers manquants |
| Phénotypes disponibles | 1 | 9 |
| Phénotype analysé | SDWi/SDWf | SDWi/SDWf |
| Chromosomes analysés | 20 | 20 |
| Résultats attendus | 5 SNP avec la FDR, dont 4 avec Bonferroni | Identiques |

**Données de test.** Le sous-ensemble fourni conserve un seul des neuf caractères de Figshare et les 20 chromosomes. Les données sont déjà appariées, avant filtrage. Le script lit directement [pheno.tsv](test/pheno.tsv) et [geno.tsv.gz](test/geno.tsv.gz) avec `utiliser_test <- TRUE`. Laisser le fichier de génotypes compressé. Une fois les paquets installés, cet essai fonctionne hors ligne.

**Repartir des données originales.** Dans le même script, choisir `utiliser_test <- FALSE`, enregistrer puis cliquer sur **Source**. Le script télécharge les fichiers manquants dans `donnees/`, vérifie leurs empreintes MD5 et extrait le même caractère. Ce chemin est aussi utilisé si un fichier de test manque.

| Source du [projet Figshare](https://figshare.com/projects/Genome-Wide_Association_Analyses_Reveal_the_Genetic_Basis_of_Symbiotic_Nitrogen_Fixation_in_African_Soybean/65885) | Format original | Préparation |
|---|---|---|
| [African_SNPs.hmp.txt](https://doi.org/10.6084/m9.figshare.8795081.v1) | HapMap tabulé, une ligne par SNP, 11 champs descriptifs puis les individus | Conserver les quatre premières colonnes et les appels des individus appariés |
| [Phenotype_African.txt](https://doi.org/10.6084/m9.figshare.8795084.v1) | Une ligne par accession, identifiant Sample et neuf caractères | Extraire SDWi/SDWf, le renommer SDW_ratio et ajouter l’identifiant génotypique ID |

RStudio affiche les deux figures dans **Plots**. Utiliser la flèche de retour pour revoir Manhattan après le QQ. Le script crée ou remplace les fichiers dans `resultats_SDW_FarmCPU/` à côté du script, sans changer le répertoire de travail. En ligne de commande, exécuter `Rscript GWAS_20chr.R` depuis le dossier du projet pour enregistrer les mêmes PNG.

## 3. Prétraiter les données

1. **Apparier les individus.** Pour les originaux, harmoniser la casse, les séparateurs et le préfixe TGx. Refuser les doublons et les identifiants absents. Vérifier que les colonnes génotypiques suivent exactement les 281 lignes phénotypiques.
2. **Traiter les phénotypes manquants.** Exclure les 22 accessions sans ratio disponible. Les fréquences alléliques sont calculées sur les 259 individus restants.
3. **Coder les génotypes.** Pour chaque SNP, compter les copies du deuxième allèle. Par exemple, pour A/C, les appels A, M et C deviennent respectivement 0, 1 et 2. M représente l’hétérozygote A/C en notation IUPAC. Un appel non reconnu devient manquant.
4. **Filtrer les SNP.** Diviser le dosage moyen observé par deux pour obtenir la fréquence f du second allèle. Calculer la fréquence de l’allèle minoritaire, MAF = min(f, 1 − f). Écarter les SNP de MAF inférieure à 0,05 ou ayant plus de 10 % d’appels manquants. Le deuxième seuil est un choix de cette analyse. Imputer les appels manquants restants par la moyenne du SNP. Ici, aucune imputation n’a été nécessaire. Le [contrôle par marqueur](resultats_SDW_FarmCPU/controle.tsv) indique la décision dans la colonne garde.
5. **Calculer les covariables.** Transposer les dosages pour obtenir une ligne par individu. Centrer et réduire chaque marqueur, puis diagonaliser la matrice des produits scalaires entre individus. Les [scores PC1, PC2 et PC3](resultats_SDW_FarmCPU/acp.tsv) résument les principaux axes de variation génétique et servent à ajuster la structure de population.

## 4. Exécuter FarmCPU dans rMVP

**Pourquoi FarmCPU ?** Plusieurs régions du génome pourraient contribuer à la croissance de la plante. FarmCPU permet de tester chaque SNP en tenant compte de marqueurs sélectionnés au fil des itérations. Les trois axes de l’ACP servent à limiter les associations attribuables à des différences d’ascendance entre groupes de soja. Ce choix permet aussi de comparer les résultats à ceux de Torkamaneh et al., qui ont utilisé FarmCPU parmi leurs méthodes.

Le bloc suivant est déjà inclus dans le script. Les objets sont créés lors du prétraitement.

```r
geno <- as.big.matrix(X, type = "double")
fit <- MVP(
  phe = as.data.frame(p[, c("ID", trait), with = FALSE]),
  geno = geno,
  map = carte,
  method = mod,
  CV.FarmCPU = pc,
  ncpus = 1,
  file.output = FALSE
)
```

- **phe** contient l’identifiant et le phénotype SDW_ratio. **geno** contient les dosages des 259 individus pour 36 481 SNP.
- **map** donne le nom, le chromosome et la position en paires de bases de chaque SNP dans le même ordre que les colonnes de geno.
- **mod** vaut FarmCPU. Le modèle alterne entre des tests à effets fixes et la sélection de marqueurs associés servant de covariables. **CV.FarmCPU** ajoute les trois axes d’ACP.
- Le script extrait les effets, erreurs types et valeurs p de `fit$farmcpu.results`, vérifie l’ordre des SNP puis produit ses propres tableaux et figures.

## 5. Vérifier les résultats attendus

| Étape | Résultat de référence |
|---|---:|
| Individus avec un ratio disponible | 259 sur 281 |
| SNP conservés sur les 20 chromosomes | 36 481 sur 78 453 |
| Valeurs p exploitables | 36 480 |
| SNP significatifs avec Bonferroni | 4 |
| SNP significatifs avec la FDR de Benjamini-Hochberg | 5 |

Le [marqueur 17_4062323](resultats_SDW_FarmCPU/sans_p.tsv) n’a pas de valeur p finie. Il est exclu des figures, mais les corrections utilisent les 36 481 marqueurs soumis. Le marqueur voisin 17_4062322 possède une valeur p valide.

### Diagramme de Manhattan

![Diagramme de Manhattan de SDWi/SDWf sur les 20 chromosomes](resultats_SDW_FarmCPU/Manhattan.png)

Chaque point situe un SNP selon sa position chromosomique et la hauteur −log10(p). Plus la valeur p brute est faible, plus le point est haut. La ligne rouge correspond à 0,05 / 36 481 ≈ 1,37 × 10⁻⁶, soit 5,86 sur l’axe vertical. Les quatre points rouges dépassent ce seuil. Le point orange du chromosome 13 passe uniquement la correction FDR.

| SNP (chromosome_position) | p brute | p Bonferroni | p ajustée BH |
|---|---:|---:|---:|
| 15_17567577 | 2,26 × 10⁻⁸ | 0,000823 | 0,000823 |
| 17_4062322 | 1,14 × 10⁻⁷ | 0,00416 | 0,00208 |
| 7_32115284 | 3,46 × 10⁻⁷ | 0,01262 | 0,00317 |
| 16_3895332 | 3,47 × 10⁻⁷ | 0,01267 | 0,00317 |
| 13_32628970 | 2,60 × 10⁻⁶ | 0,09502 | 0,01900 |

Bonferroni limite à 5 % le risque d’obtenir au moins un faux positif dans la famille de tests. Benjamini-Hochberg (BH) vise à contrôler à 5 % la proportion moyenne de fausses découvertes parmi les rejets sous ses hypothèses de dépendance. Les deux corrections sont appliquées séparément aux mêmes valeurs p brutes. Les quatre SNP retenus par Bonferroni figurent parmi les cinq retenus par BH.

[Résumé](resultats_SDW_FarmCPU/resume.tsv) · [SNP significatifs](resultats_SDW_FarmCPU/significatifs.tsv) · [Tableau des associations](resultats_SDW_FarmCPU/associations.tsv)

### Diagramme quantile-quantile (QQ)

![Comparaison des valeurs p attendues et observées](resultats_SDW_FarmCPU/QQ.png)

La diagonale indique les quantiles attendus en l’absence d’association. Une élévation généralisée suggère un excès de petites valeurs p. Un écart concentré à droite peut signaler quelques associations fortes. La bande ponctuelle à 95 % reste indicative, car les SNP voisins peuvent être corrélés.

Le facteur d’inflation λ compare la médiane des statistiques χ² obtenues à partir des p brutes à la médiane théorique à un degré de liberté. Ici, **λ = 1,110** indique une légère inflation centrale. Une structure résiduelle ou de nombreux petits effets génétiques peuvent y contribuer. Le QQ sert au diagnostic. Les corrections multiples ne suppriment pas une éventuelle confusion liée à la structure de population.

## 6. Du marqueur au gène candidat

Le [tableau 1 de Torkamaneh et al. (2020)](https://biblio.iita.org/documents/S20ArtTorkamanehGenomewideInthomNodev.pdf-87dfdd13996e119103330f414e0f126a.pdf) situe le marqueur principal du QTL 18 à **32 115 284 pb sur le chromosome 7** pour le même ratio. Notre SNP 7_32115284 correspond exactement à cette position. Sa p ajustée BH vaut 0,00317, contre une valeur q publiée de 0,01. Les données sont issues de la même étude, donc cette concordance ne constitue pas une validation indépendante.

Pour rechercher des gènes candidats à ce locus, suivre la démarche de l’article.

1. Vérifier la version de l’assemblage Williams 82 et utiliser les annotations correspondantes dans [SoyBase](https://www.soybase.org/). Les coordonnées peuvent changer entre versions.
2. Délimiter la région avec les marqueurs en fort déséquilibre de liaison avec le SNP principal. Les auteurs utilisent r² > 0,7. Extraire les gènes dont les coordonnées recoupent cette région.
3. Pour chaque gène, relever son identifiant, sa fonction annotée et son expression dans les racines ou nodules. Chercher dans la littérature des résultats expérimentaux reliant le gène à la nodulation, à la nutrition azotée ou à la croissance.
4. Distinguer la proximité physique, la plausibilité fonctionnelle et la preuve expérimentale. Le script localise les associations. Il ne calcule pas les blocs de liaison et n’attribue pas de causalité à un gène.

## 7. Interprétation biologique, limites et pistes de validation

**Que représente le signal du chromosome 7 ?** Pour le SNP 7_32115284 (C/T), FarmCPU estime une augmentation du ratio SDWi/SDWf d’environ 0,20 unité par copie de T, compte tenu des covariables. Une valeur plus élevée peut traduire une biomasse plus importante sous inoculation, une biomasse plus faible sous fertilisation ou une combinaison des deux. Le ratio seul ne permet donc pas d’attribuer cet effet à une meilleure fixation de l’azote.

| Limite observée | Conséquence pour l’interprétation | Vérification proposée |
|---|---|---|
| Le ratio maximal atteint 6,12. Lors d’une exploration distincte, seul 16_3895332 parmi les cinq signaux restait significatif à la FDR de 5 % après retrait de ce maximum. | Quatre associations, dont celle du chromosome 7, sont sensibles à une seule observation. Le script conserve toutes les mesures disponibles. | Vérifier les masses brutes et leurs répétitions, en particulier la valeur du dénominateur. Comparer ensuite les résultats sur le ratio brut et sur son logarithme si les deux masses sont positives. |
| L’analyse repose sur 259 accessions et exclut les allèles de fréquence inférieure à 5 %. | Les effets faibles ou rares peuvent échapper à la détection. | Tester les variants retenus dans un panel indépendant plus grand et vérifier si les effets vont dans le même sens. |
| Le choix du caractère et du modèle a suivi une exploration des mêmes données. Les corrections portent sur les SNP de cette analyse. | Les résultats restent exploratoires. La concordance avec l’article repose sur les mêmes données. | Fixer à l’avance les marqueurs, le caractère et le seuil de validation avant d’analyser un nouveau panel. |

Pour vérifier l’hypothèse biologique, comparer des lignées portant les différents allèles dans un essai répété sous inoculation et sous fertilisation. Mesurer séparément la biomasse aérienne dans chaque traitement et la quantité d’azote issue de la fixation symbiotique. Cette comparaison aiderait à distinguer un effet sur la croissance générale d’un effet propre à la symbiose.

## 8. Adaptation du script à d'autres jeux de données

Le script fourni analyse SDWi/SDWf chez le soja. Pour conserver les résultats de référence, travailler dans une copie du dossier et choisir un nouveau nom de sortie avant de cliquer sur **Source**. Les numéros de ligne ci-dessous correspondent au script fourni.

### Choisir un autre phénotype dans les données Figshare

Par exemple, pour analyser le nombre de nodules (NN) sur les mêmes 20 chromosomes, remplacer les instructions correspondantes aux lignes 31, 36, 57 et 65 par celles-ci, chacune à son emplacement.

```r
trait <- "NN"
utiliser_test <- FALSE
p <- lire(16115900, "3ac526c7e837aaddabe841a1ac61b69a")[, .(Sample, NN)]
racine <- file.path(base_script, "resultats_NN_FarmCPU")
```

Le fichier de test contient uniquement SDWi/SDWf. Passer par le fichier original donne accès aux autres caractères. Le nom affecté à `trait` doit correspondre exactement à la colonne numérique de `p`. Pour un caractère de comptage comme NN, examiner sa distribution et vérifier que le modèle choisi convient.

### Utiliser ses propres fichiers

Préparer deux fichiers texte séparés par des tabulations avec une ligne d’en-tête. Les placer dans un sous-dossier `mes_donnees/` à côté du script.

| Fichier | Format attendu |
|---|---|
| `phenotypes.tsv` | Une ligne par individu, une colonne `Sample` contenant un identifiant unique et une colonne numérique `Hauteur` pour cet exemple. Écrire les valeurs absentes sous la forme `NA`. |
| `genotypes.hmp.txt` | HapMap avec 11 colonnes descriptives, dont les quatre premières sont `rs#`, `alleles`, `chrom` et `pos`, puis une colonne par individu. Les en-têtes de ces colonnes doivent correspondre aux identifiants de `Sample`. |

Pour cet exemple, remplacer le bloc d’importation des lignes 31 à 65, depuis `trait <-` jusqu’à `racine <-` inclusivement, par le bloc suivant. Conserver la fonction `analyser` qui vient ensuite.

```r
trait <- "Hauteur"
mod <- "FarmCPU"
cle <- function(x) trimws(as.character(x))
source_locale <- file.path(base_script, "mes_donnees")
p <- fread(file.path(source_locale, "phenotypes.tsv"), sep = "\t",
           colClasses = list(character = "Sample"), na.strings = "NA")
h <- fread(file.path(source_locale, "genotypes.hmp.txt"), sep = "\t",
           header = TRUE, check.names = FALSE)
stopifnot(is.numeric(p[[trait]]), ncol(h) > 11,
          all(c("alleles", "chrom", "pos") %in% names(h)))
ids <- names(h)[-(1:11)]
i <- match(cle(p$Sample), cle(ids))
stopifnot(!anyNA(p$Sample), all(nzchar(cle(p$Sample))),
          !anyDuplicated(cle(ids)), !anyDuplicated(cle(p$Sample)), !anyNA(i))
p[, ID := ids[i]]
h <- h[, c(1:4, 11+i), with = FALSE]
racine <- file.path(base_script, "resultats_Hauteur_FarmCPU")
```

### Vérifications avant l’analyse

- **Codage des génotypes.** Le script suppose des SNP bialléliques diploïdes, des allèles tels que `A/C` et des appels à une lettre comme `A`, `M` ou `C`. Convertir les fichiers VCF, les dosages numériques ou les appels à deux lettres avant de les utiliser. Sinon, les appels risquent d’être traités comme manquants.
- **Chromosomes.** Le graphique utilise des numéros entiers consécutifs commençant à 1. Pour une espèce à 10 chromosomes, vérifier leur numérotation et remplacer `1:20` par `1:10` dans le contrôle de `carte$CHR`. Si les noms sont textuels ou discontinus, les recoder et conserver la table de correspondance. Vérifier que les positions sont en paires de bases et uniques sur chaque chromosome.
- **Qualité et structure.** La ligne contenant `MAF>=0.05` fixe aussi la proportion maximale d’appels manquants à 10 %. Conserver le seuil de MAF du devoir. Pour un autre projet, justifier les seuils et le nombre d’axes d’ACP. Pour changer ce nombre, modifier ensemble les indices `1:3` du calcul et du nommage des composantes.
- **Validation.** Contrôler l’effectif, le nombre de SNP retenus et les taux de données manquantes dans `bilan.txt` et `controle.tsv`. Examiner le QQ avant d’interpréter les associations. Les effectifs et les cinq SNP présentés dans ce guide concernent uniquement SDWi/SDWf dans le jeu de référence.

## 9. Dépannage

| Problème | Solution |
|---|---|
| R indique qu’un paquet est absent ou ne se charge pas | Redémarrer R avec **Session → Restart R**, puis reprendre l’installation de la section 1. Si le message nomme une dépendance, vérifier son installation et sa version. |
| Le script ne trouve pas son dossier | Ouvrir `GWAS_20chr.R` depuis la racine du dépôt cloné dans RStudio et cliquer sur **Source**. Pour une exécution en console, utiliser `Rscript GWAS_20chr.R` depuis le dossier du projet. |
| Le script tente un téléchargement malgré `utiliser_test <- TRUE` | Vérifier la présence de `test/geno.tsv.gz` et `test/pheno.tsv` à côté du script. Si l’un manque, le script utilise Figshare. L’installation initiale des paquets nécessite aussi Internet. |
| Le téléchargement Figshare échoue | Vérifier la connexion et les liens de la section 2. Pour travailler hors ligne après installation, rétablir les deux fichiers de test et choisir `TRUE`. |
| La vérification MD5 échoue | Vérifier le fichier concerné dans `donnees/`. Déplacer sa copie hors du dossier, puis relancer le script pour le télécharger à nouveau. Si l’erreur persiste, vérifier la version sur Figshare avant de poursuivre. |
| Les identifiants ne correspondent pas | Comparer `Sample` et `ID` aux noms des colonnes génotypiques. Chercher les doublons, espaces et différences de préfixe. Ne pas supprimer le contrôle d’appariement. |
| Le phénotype est absent ou non numérique | Vérifier le nom de la colonne, les tabulations, le séparateur décimal et le codage des données manquantes. Le fichier de test utilise `SDW_ratio`, le fichier original `SDWi/SDWf`. |
| Le contrôle des 20 chromosomes échoue | Vérifier les valeurs de `chrom`, le codage des génotypes et les SNP retenus par chromosome dans `controle.tsv`. Pour une autre espèce, consulter la section 8. |
| Les figures ne sont pas visibles dans RStudio | Agrandir l’onglet **Plots**, relancer avec **Source** et utiliser les flèches de navigation. Les PNG se trouvent dans `resultats_SDW_FarmCPU/`, à côté du script. |
| Les résultats diffèrent des valeurs de référence | Comparer d’abord les effectifs, les filtres et les versions des paquets dans `bilan.txt`. Avec les données fournies, on attend 259 individus, 36 481 SNP retenus et 36 480 valeurs p valides. |

### Si l’erreur persiste

Conserver le premier message d’erreur complet. Juste après l’échec, exécuter ces commandes dans la console R pour identifier l’appel en cause et documenter l’environnement.

```r
traceback()
sessionInfo()
.libPaths()
```

Si plusieurs bibliothèques R sont présentes, vérifier le chemin et la version du paquet effectivement utilisé avec `find.package("rMVP")` et `packageVersion("rMVP")`.

## 10. Utilisation de l’IA

ChatGPT/Codex a contribué à la rédaction et à la révision du script R, au choix des paramètres d’analyse, à l’exécution des analyses exploratoires et de référence, à la production des graphiques et à la vérification de la reproductibilité. L’outil a également aidé à interpréter les résultats, à les comparer à l’article de Torkamaneh et al. et à rédiger ce guide.

L’étudiant demeure responsable de comprendre et de pouvoir expliquer le code, de vérifier les résultats et les références, d’évaluer les propositions de l’IA et de respecter les règles du cours BVG-7003 et du devoir 3 concernant l’utilisation de l’IA.
