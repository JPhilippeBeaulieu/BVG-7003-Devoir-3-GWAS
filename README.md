# BVG-7003 · Devoir 3 — GWAS chez le soja africain

Quels marqueurs sont associés à la biomasse aérienne relative du soja en conditions d’inoculation et de fertilisation ? Ce guide utilise **un script R, un phénotype (SDWi/SDWf), les 20 chromosomes et un modèle (FarmCPU)**.

Le rapport SDWi/SDWf divise la masse sèche des parties aériennes des plantes inoculées par celle des plantes fertilisées. Un rapport de 0,8 signifie que la première représente 80 % de la seconde. Cette mesure décrit la croissance relative et ne mesure pas directement la quantité d’azote fixée.

## Organisation du dépôt GitHub

Ce dépôt contient l'ensemble des fichiers nécessaires à la reproduction d'une analyse d'association pangénomique (GWAS) chez le soja africain à l'aide du modèle FarmCPU et du paquet rMVP.

Le projet est organisé de manière à faciliter l'accès au script d'analyse, aux données de test et aux résultats de référence.

### Arborescence du dépôt

```text
BVG-7003-Devoir-3-GWAS/
│
├── README.md
├── GWAS_20chr.R
├── .gitignore
│
├── test/
│   ├── geno.tsv.gz
│   └── pheno.tsv
│
└── resultats_SDW_FarmCPU/
    ├── acp.tsv
    ├── associations.tsv
    ├── bilan.txt
    ├── controle.tsv
    ├── Manhattan.png
    ├── QQ.png
    ├── resume.tsv
    ├── sans_p.tsv
    └── significatifs.tsv
```

### Description des fichiers et des répertoires

| Fichier ou répertoire | Description |
|---|---|
| [README.md](README.md) | Guide méthodologique présentant les différentes étapes de l'analyse, de l'installation des outils à l'interprétation des résultats. |
| [GWAS_20chr.R](GWAS_20chr.R) | Script R annoté permettant de réaliser automatiquement le prétraitement des données, le contrôle qualité, l'ACP, l'analyse GWAS, les corrections statistiques et la visualisation des résultats. |
| [.gitignore](.gitignore) | Fichier permettant d'exclure du suivi Git les données originales téléchargées depuis Figshare. |
| [test/](test/) | Sous-ensemble des données originales permettant de reproduire l'analyse avec un seul phénotype sur les 20 chromosomes du soja. |
| [test/geno.tsv.gz](test/geno.tsv.gz) | Données génotypiques compressées contenant 78 453 SNP avant contrôle qualité. |
| [test/pheno.tsv](test/pheno.tsv) | Données phénotypiques contenant les identifiants des 281 accessions et les valeurs du ratio SDWi/SDWf. |
| [resultats_SDW_FarmCPU/](resultats_SDW_FarmCPU/) | Répertoire contenant les résultats statistiques et graphiques de référence générés par le script R. |

### Organisation de l'analyse

L'ensemble de l'analyse est réalisé à partir d'un seul script R, selon les étapes suivantes :

```text
Chargement des données génotypiques et phénotypiques
                         │
                         ▼
           Appariement des individus
                         │
                         ▼
              Contrôle de qualité
       (MAF et données manquantes)
                         │
                         ▼
    Analyse en composantes principales (ACP)
                         │
                         ▼
          Analyse GWAS avec FarmCPU
                         │
                         ▼
      Correction pour les tests multiples
             (Bonferroni et FDR)
                         │
                         ▼
       Identification des SNP significatifs
                         │
                         ▼
          Visualisation et exportation
              (Manhattan et QQ)
                         │
                         ▼
       Interprétation statistique et biologique
```

Deux sources de données peuvent être utilisées pour réaliser l'analyse :

- **Les données de test** : directement disponibles dans le répertoire `test/` du dépôt GitHub.
- **Les données originales** : téléchargées automatiquement depuis le projet Figshare lorsque cette option est sélectionnée dans le script.

Dans les deux cas, l'analyse porte sur le même caractère phénotypique (SDWi/SDWf), les 20 chromosomes du soja et le même modèle statistique (FarmCPU).

> **Note :** Lorsque les données originales sont utilisées, un répertoire supplémentaire nommé `donnees/` est automatiquement créé à la racine du projet. Ce répertoire est exclu du suivi Git afin d'éviter la duplication des fichiers originaux.

## Organisation du README

Ce guide est structuré en dix sections afin de permettre à l'utilisateur de reproduire et de comprendre l'ensemble de la démarche analytique.

| Section | Contenu |
|---|---|
| [1. Installer les outils](#1-installer-les-outils) | Installation de R, de RStudio, du paquet rMVP et des dépendances nécessaires. |
| [2. Cloner le dépôt GitHub et lancer l'analyse](#2-cloner-le-dépôt-github-dans-rstudio-et-lancer-lanalyse) | Clonage du dépôt, sélection de la source des données et exécution du script R. |
| [3. Prétraiter les données](#3-prétraiter-les-données) | Formatage des données, appariement des individus, filtration des SNP, gestion des données manquantes et génération des covariables. |
| [4. Exécution de l'analyse GWAS avec rMVP](#4-exécution-de-lanalyse-gwas-avec-rmvp) | Justification du choix de FarmCPU, préparation des matrices, incorporation des covariables, hypothèses statistiques et corrections pour les tests multiples. |
| [5. Visualisation et interprétation des résultats](#5-visualisation-et-interprétation-des-résultats) | Présentation et interprétation des diagrammes de Manhattan et QQ, identification des SNP significatifs et interprétation des effets alléliques. |
| [6. Du marqueur au gène candidat](#6-du-marqueur-au-gène-candidat) | Comparaison avec les résultats de la littérature scientifique et démarche d'identification des gènes candidats. |
| [7. Interprétation biologique, limites et pistes de validation](#7-interprétation-biologique-limites-et-pistes-de-validation) | Discussion de la signification biologique des résultats, des limites méthodologiques et des approches de validation complémentaires. |
| [8. Adaptation du script à d'autres jeux de données](#8-adaptation-du-script-à-dautres-jeux-de-données) | Instructions permettant d'adapter le script à d'autres caractères phénotypiques, populations ou espèces. |
| [9. Dépannage](#9-dépannage) | Identification des problèmes potentiels et propositions de solutions. |
| [10. Utilisation de l'IA](#10-utilisation-de-lia) | Déclaration de l'utilisation de l'intelligence artificielle dans le cadre de ce travail. |

Les sections 1 à 5 présentent les étapes nécessaires à la reproduction de l'analyse. Les sections 6 et 7 approfondissent l'interprétation biologique et scientifique des résultats. Les sections 8 à 10 présentent des renseignements complémentaires concernant la réutilisation du script, le dépannage et l'utilisation de l'intelligence artificielle.

---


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

## 4. Exécution de l'analyse GWAS avec rMVP

### 4.1. Choix et justification du modèle statistique

Le modèle FarmCPU (*Fixed and Random Model Circulating Probability Unification*) a été retenu pour réaliser l'analyse d'association pangénomique (GWAS).

Le caractère étudié, soit le rapport entre la masse sèche des parties aériennes des plantes inoculées et celle des plantes fertilisées (SDWi/SDWf), est un caractère quantitatif potentiellement polygénique, dont la variation pourrait être influencée par plusieurs régions du génome.

Développé par Liu et al. (2016), FarmCPU est une approche multilocus reposant sur une procédure itérative alternant entre deux modèles statistiques complémentaires :

- **Un modèle à effets fixes (Fixed Effect Model, FEM)** : teste les associations entre les marqueurs génétiques et le caractère phénotypique en intégrant certains marqueurs associés comme covariables.
- **Un modèle à effets aléatoires (Random Effect Model, REM)** : optimise la sélection des marqueurs utilisés comme covariables, appelés pseudo-QTN (*Quantitative Trait Nucleotides*).

Cette procédure vise à améliorer la puissance de détection des associations génétiques tout en limitant les faux positifs associés aux facteurs de confusion génétique.

Le choix de FarmCPU repose sur les éléments suivants :

- Sa capacité à analyser des caractères quantitatifs potentiellement polygéniques.
- Son approche multilocus permettant de tenir compte simultanément de plusieurs régions génomiques.
- Sa capacité à limiter certains effets de confusion liés à la structure génétique et à la parenté entre les individus.
- Sa disponibilité dans le paquet rMVP.
- Son utilisation dans l'article scientifique de Torkamaneh et al. (2020), ce qui facilite la comparaison avec les résultats publiés.

L'intégration des trois premières composantes principales de l'ACP permet également de tenir compte de la structure génétique de la population et de réduire le risque d'associations attribuables à des différences d'ascendance entre les accessions de soja.

Le choix de ce modèle a été effectué à la suite d'une exploration préalable des données. Les résultats doivent donc être interprétés dans un contexte exploratoire.

**Références méthodologiques**

- Liu et al. (2016). [Iterative Usage of Fixed and Random Effect Models for Powerful and Efficient Genome-Wide Association Studies](https://doi.org/10.1371/journal.pgen.1005767). *PLOS Genetics*.
- Torkamaneh et al. (2020). [Genome-wide association analyses reveal the genetic basis of biomass accumulation under symbiotic nitrogen fixation in African soybean](https://doi.org/10.1007/s00122-019-03499-7). *Theoretical and Applied Genetics*.

### 4.2. Préparation des données pour rMVP

À la suite du contrôle qualité, les données génotypiques et phénotypiques sont préparées afin de respecter les formats attendus par le paquet rMVP.

Les données utilisées pour l'analyse sont les suivantes :

| Objet R | Description | Dimensions |
|---|---|---|
| `p` | Tableau contenant les identifiants et les données phénotypiques | 259 individus |
| `X` | Matrice des génotypes après filtration | 259 × 36 481 |
| `carte` | Carte génétique contenant les identifiants, chromosomes et positions physiques des SNP | 36 481 × 3 |
| `pc` | Matrice des trois premières composantes principales | 259 × 3 |
| `geno` | Matrice des génotypes convertie au format `big.matrix` | 259 × 36 481 |

Il est essentiel que l'ordre des individus soit identique dans les données phénotypiques, la matrice des génotypes et la matrice des covariables.

De même, l'ordre des marqueurs dans la carte génétique doit correspondre à celui des colonnes de la matrice des génotypes.

### 4.3. Conversion de la matrice des génotypes

Le paquet `bigmemory` permet de convertir la matrice des génotypes dans un format compatible avec rMVP.

```r
geno <- as.big.matrix(X, type = "double")
```

Cette conversion permet de manipuler efficacement les données génotypiques et d'utiliser les fonctions d'analyse du paquet rMVP.

Les génotypes sont codés selon un modèle additif :

| Valeur | Interprétation |
|---|---|
| 0 | Homozygote pour le premier allèle |
| 1 | Hétérozygote |
| 2 | Homozygote pour le deuxième allèle |

Les éventuelles données manquantes sont préalablement imputées à l'aide du dosage moyen du marqueur après filtration.

### 4.4. Incorporation des covariables

La structure de population constitue une source potentielle de confusion dans les études d'association pangénomique.

Lorsque certaines accessions présentent une ascendance génétique commune, elles peuvent partager des caractéristiques génotypiques et phénotypiques indépendamment d'une relation causale entre les marqueurs étudiés et le caractère d'intérêt.

Afin de limiter ce phénomène, les trois premières composantes principales obtenues à partir de l'analyse en composantes principales (ACP) sont intégrées au modèle FarmCPU comme covariables.

```r
X <- t(G)
Z <- scale(X)

eig <- eigen(tcrossprod(Z), symmetric = TRUE)

pc <- sweep(
  eig$vectors[, 1:3],
  2,
  sqrt(eig$values[1:3]),
  "*"
)

colnames(pc) <- paste0("PC", 1:3)
```

Les différentes étapes sont les suivantes :

1. Transposition de la matrice des génotypes afin de placer les individus en lignes et les marqueurs en colonnes.
2. Centrage et réduction des données génotypiques.
3. Calcul de la matrice des produits scalaires entre les individus.
4. Décomposition en valeurs propres et vecteurs propres.
5. Extraction des scores des trois premières composantes principales.

Les composantes principales sont ensuite incorporées à l'analyse GWAS à l'aide du paramètre `CV.FarmCPU`.

Le choix de trois composantes principales constitue un compromis méthodologique visant à prendre en compte les principaux axes de variation génétique tout en limitant le nombre de covariables introduites dans le modèle.

Les résultats de l'ACP sont disponibles dans le fichier suivant :

- [Matrice des composantes principales](resultats_SDW_FarmCPU/acp.tsv)

### 4.5. Exécution du modèle FarmCPU

L'analyse GWAS est réalisée à l'aide de la fonction `MVP()` du paquet rMVP.

Les paramètres définissant le caractère étudié et le modèle statistique sont les suivants :

```r
trait <- "SDW_ratio"
mod <- "FarmCPU"
```

Le bloc de code suivant permet ensuite de réaliser l'analyse d'association :

```r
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

#### Description des paramètres

| Paramètre | Description |
|---|---|
| `phe` | Tableau contenant les identifiants des individus et les valeurs du caractère phénotypique SDWi/SDWf |
| `geno` | Matrice des génotypes au format `big.matrix` |
| `map` | Carte génétique contenant les identifiants des SNP, les chromosomes et les positions physiques |
| `method` | Modèle statistique utilisé pour l'analyse GWAS, soit FarmCPU |
| `CV.FarmCPU` | Matrice des trois composantes principales utilisées comme covariables |
| `ncpus` | Nombre de processeurs utilisés pour les calculs, fixé à 1 |
| `file.output` | Désactivation de la génération automatique des fichiers de sortie de rMVP afin de personnaliser les résultats et les graphiques |

L'analyse est réalisée simultanément à l'échelle des 20 chromosomes du soja pour un seul caractère phénotypique.

### 4.6. Hypothèses statistiques

Pour chaque marqueur génétique analysé, les hypothèses statistiques suivantes sont évaluées :

- **Hypothèse nulle (H₀)** : le marqueur génétique ne présente aucune association avec le caractère phénotypique étudié, compte tenu des covariables incluses dans le modèle.
- **Hypothèse alternative (H₁)** : le marqueur génétique présente une association avec le caractère phénotypique étudié, compte tenu des covariables incluses dans le modèle.

Ces hypothèses peuvent être représentées mathématiquement de la manière suivante :

$$
H_0 : \beta_{SNP} = 0
$$

$$
H_1 : \beta_{SNP} \neq 0
$$

où $\beta_{SNP}$ représente l'effet allélique estimé du marqueur génétique sur le caractère phénotypique.

Une faible valeur p indique que les observations sont peu compatibles avec l'hypothèse nulle, sous les hypothèses du modèle statistique utilisé.

Une association statistiquement significative ne démontre toutefois pas nécessairement une relation causale entre le marqueur génétique et le caractère étudié.

### 4.7. Extraction des résultats

Les résultats du modèle FarmCPU sont extraits de l'objet `fit` généré par la fonction `MVP()`.

```r
r <- as.data.table(fit$farmcpu.results)

setnames(r, c("effet", "erreur_type", "P"))

r <- cbind(
  qc[garde == TRUE, .(SNP, CHR, BP, alleles, MAF)],
  r
)
```

Les résultats statistiques sont ensuite associés aux informations génomiques de chaque marqueur.

| Variable | Description |
|---|---|
| `SNP` | Identifiant du marqueur génétique |
| `CHR` | Numéro du chromosome |
| `BP` | Position physique du marqueur en paires de bases |
| `alleles` | Allèles observés pour le marqueur |
| `MAF` | Fréquence de l'allèle mineur |
| `effet` | Effet estimé d'une copie supplémentaire du deuxième allèle |
| `erreur_type` | Erreur type associée à l'effet estimé |
| `P` | Valeur p brute du test d'association |

Les marqueurs présentant une valeur p non finie sont identifiés et enregistrés séparément afin d'assurer la traçabilité des résultats.

### 4.8. Correction pour les tests multiples

La réalisation simultanée de plusieurs milliers de tests statistiques augmente le risque d'obtenir des associations significatives par hasard.

Deux méthodes de correction pour les tests multiples sont donc appliquées aux valeurs p obtenues avec FarmCPU.

```r
total <- nrow(r)

r <- r[is.finite(P)]

seuil <- 0.05 / total

r[, P_Bonferroni := p.adjust(
  P,
  method = "bonferroni",
  n = total
)]

r[, P_FDR_BH := p.adjust(
  P,
  method = "BH",
  n = total
)]

r[, bonf := P_Bonferroni <= 0.05]

r[, fdr := P_FDR_BH <= 0.05]
```

| Méthode | Objectif | Seuil de significativité |
|---|---|---|
| Bonferroni | Contrôler la probabilité d'obtenir au moins un faux positif parmi l'ensemble des tests | Valeur p ajustée ≤ 0,05 |
| Benjamini-Hochberg (FDR) | Contrôler la proportion moyenne de fausses découvertes parmi les associations déclarées significatives | Valeur p ajustée ≤ 0,05 |

La correction de Bonferroni est généralement plus conservatrice que la correction FDR.

L'utilisation conjointe de ces deux approches permet d'évaluer l'influence du niveau de contrôle des erreurs statistiques sur le nombre d'associations génétiques détectées.

Les deux corrections sont appliquées indépendamment aux résultats d'une seule et même analyse GWAS.

### 4.9. Exportation des résultats

Les résultats de l'analyse sont automatiquement enregistrés dans le dossier `resultats_SDW_FarmCPU/`.

```r
sauver(r[order(P)], "associations.tsv")

sauver(
  r[bonf | fdr][order(P)],
  "significatifs.tsv"
)
```

Les fichiers suivants sont générés lors de l'exécution du script :

| Fichier | Contenu |
|---|---|
| [controle.tsv](resultats_SDW_FarmCPU/controle.tsv) | Résultats du contrôle qualité des marqueurs génétiques |
| [acp.tsv](resultats_SDW_FarmCPU/acp.tsv) | Scores des trois premières composantes principales |
| [associations.tsv](resultats_SDW_FarmCPU/associations.tsv) | Résultats des tests d'association présentant une valeur p valide |
| [significatifs.tsv](resultats_SDW_FarmCPU/significatifs.tsv) | SNP significatifs après correction de Bonferroni ou FDR |
| [sans_p.tsv](resultats_SDW_FarmCPU/sans_p.tsv) | Marqueurs présentant une valeur p non finie |
| [resume.tsv](resultats_SDW_FarmCPU/resume.tsv) | Résumé des paramètres et des résultats statistiques |
| [bilan.txt](resultats_SDW_FarmCPU/bilan.txt) | Bilan de l'analyse et versions des logiciels et paquets utilisés |
| [Manhattan.png](resultats_SDW_FarmCPU/Manhattan.png) | Diagramme de Manhattan |
| [QQ.png](resultats_SDW_FarmCPU/QQ.png) | Diagramme quantile-quantile |

> **Note :** Les blocs de code présentés dans cette section sont extraits ou adaptés du script `GWAS_20chr.R` afin d'expliquer les différentes étapes de l'analyse. L'exécution complète du script permet de réaliser automatiquement l'ensemble de ces opérations.


## 5. Visualisation et interprétation des résultats

### 5.1. Résultats attendus

L'analyse d'association pangénomique (GWAS) a été réalisée avec le modèle FarmCPU sur les 20 chromosomes du soja, en intégrant les trois premières composantes principales de l'ACP comme covariables afin de tenir compte de la structure de population.

Le caractère étudié correspond au rapport entre la masse sèche des parties aériennes des plantes inoculées et celle des plantes fertilisées (SDWi/SDWf).

Les résultats attendus après l'exécution du script sont présentés dans le tableau suivant.

| Paramètre | Résultat |
|---|---:|
| Nombre initial d'individus phénotypés | 281 |
| Nombre d'individus retenus | 259 |
| Nombre d'individus exclus pour données phénotypiques manquantes | 22 |
| Nombre de chromosomes analysés | 20 |
| Nombre initial de SNP | 78 453 |
| Nombre de SNP après contrôle qualité | 36 481 |
| Nombre de valeurs p valides | 36 480 |
| Seuil de significativité de Bonferroni | 1,37 × 10⁻⁶ |
| SNP significatifs après correction de Bonferroni | 4 |
| SNP significatifs après correction FDR | 5 |
| Facteur d'inflation génomique (λ) | 1,110 |

Le marqueur `17_4062323` n'a pas produit de valeur p finie lors de l'analyse. Il a été exclu des représentations graphiques, mais conservé dans le nombre total de tests utilisé pour les corrections statistiques.

Les résultats détaillés sont disponibles dans les fichiers suivants :

- [Résumé de l'analyse](resultats_SDW_FarmCPU/resume.tsv)
- [Résultats du contrôle qualité](resultats_SDW_FarmCPU/controle.tsv)
- [Résultats de l'ensemble des associations valides](resultats_SDW_FarmCPU/associations.tsv)
- [Liste des SNP significatifs](resultats_SDW_FarmCPU/significatifs.tsv)
- [Marqueur sans valeur p valide](resultats_SDW_FarmCPU/sans_p.tsv)

### 5.2. Diagramme de Manhattan

Le diagramme de Manhattan permet de visualiser la distribution des associations statistiques entre les marqueurs génétiques et le caractère phénotypique étudié à l'échelle du génome.

![Diagramme de Manhattan du ratio SDWi/SDWf](resultats_SDW_FarmCPU/Manhattan.png)

*Figure 1. Diagramme de Manhattan représentant les associations entre les SNP et le ratio SDWi/SDWf obtenues avec le modèle FarmCPU sur les 20 chromosomes du soja.*

#### Comment lire le diagramme de Manhattan ?

- **Axe des abscisses (X)** : position physique des SNP sur les 20 chromosomes du soja.
- **Axe des ordonnées (Y)** : transformation logarithmique négative des valeurs p, soit −log₁₀(p).
- **Points bleus et verts** : SNP répartis sur les chromosomes, dont les couleurs alternent afin de faciliter la lecture.
- **Ligne horizontale rouge pointillée** : seuil de significativité après correction de Bonferroni.
- **Points rouges** : SNP significatifs après correction de Bonferroni.
- **Points orange** : SNP significatifs uniquement après correction FDR.

Chaque point représente un marqueur génétique. Plus un point est élevé sur le graphique, plus sa valeur p est faible et plus l'évidence statistique d'une association avec le caractère étudié est importante.

#### Détermination du seuil de significativité

Une GWAS implique la réalisation simultanée de plusieurs milliers de tests statistiques. L'utilisation d'un seuil de significativité de 0,05 sans correction entraînerait un risque important de détecter des associations faussement positives.

Deux méthodes de correction pour les tests multiples ont donc été appliquées.

**Correction de Bonferroni**

La correction de Bonferroni vise à contrôler la probabilité d'obtenir au moins un faux positif parmi l'ensemble des tests réalisés.

Le seuil de significativité est calculé en divisant le niveau de risque α par le nombre total de marqueurs soumis à l'analyse.

$$
P_{seuil} = \frac{\alpha}{m}
$$

Dans cette analyse :

$$
P_{seuil} = \frac{0,05}{36481} \approx 1,37 \times 10^{-6}
$$

Après transformation logarithmique :

$$
-\log_{10}(1,37 \times 10^{-6}) \approx 5,86
$$

Les SNP situés au-dessus de la ligne horizontale rouge, à une hauteur de 5,86, sont donc considérés comme significatifs après correction de Bonferroni.

**Correction FDR (False Discovery Rate)**

La méthode de Benjamini-Hochberg (BH) vise à contrôler la proportion moyenne de faux positifs parmi les associations déclarées significatives.

Cette méthode est généralement moins conservatrice que la correction de Bonferroni et peut permettre de détecter davantage d'associations génétiques.

Dans cette analyse, les SNP présentant une valeur p ajustée par la méthode de Benjamini-Hochberg inférieure ou égale à 0,05 sont considérés comme significatifs selon la FDR.

Les deux corrections ont été appliquées séparément aux mêmes valeurs p brutes.

#### Interprétation des résultats obtenus

Le diagramme de Manhattan révèle cinq SNP significativement associés au ratio SDWi/SDWf après correction FDR, répartis sur les chromosomes 7, 13, 15, 16 et 17.

Parmi ces cinq marqueurs, quatre demeurent significatifs après application de la correction plus conservatrice de Bonferroni.

Le signal d'association le plus important est observé sur le chromosome 15, à la position 17 567 577 pb, avec une valeur p brute de 2,26 × 10⁻⁸. Ce marqueur présente la plus forte évidence statistique d'association avec le caractère étudié parmi les SNP analysés.

La présence de signaux d'association sur plusieurs chromosomes est compatible avec une architecture génétique polygénique du caractère. Toutefois, ces résultats ne permettent pas à eux seuls de démontrer cette architecture génétique ni d'établir une relation causale entre les marqueurs identifiés et la fixation symbiotique de l'azote.

Le SNP situé sur le chromosome 13 demeure significatif uniquement après correction FDR. Ce résultat illustre l'influence de la méthode de correction pour les tests multiples sur le nombre d'associations détectées.

### 5.3. Identification des SNP significatifs

Les cinq SNP significatifs après correction FDR sont présentés ci-dessous, en ordre croissant de valeur p brute.

| SNP | Chromosome | Position (pb) | Valeur p brute | Bonferroni | FDR (BH) |
|---|---:|---:|---:|---:|---:|
| 15_17567577 | 15 | 17 567 577 | 2,26 × 10⁻⁸ | 0,000823 | 0,000823 |
| 17_4062322 | 17 | 4 062 322 | 1,14 × 10⁻⁷ | 0,00416 | 0,00208 |
| 7_32115284 | 7 | 32 115 284 | 3,46 × 10⁻⁷ | 0,01262 | 0,00317 |
| 16_3895332 | 16 | 3 895 332 | 3,47 × 10⁻⁷ | 0,01267 | 0,00317 |
| 13_32628970 | 13 | 32 628 970 | 2,60 × 10⁻⁶ | 0,09502 | 0,01900 |

Les quatre premiers SNP sont significatifs selon les deux méthodes de correction. Le marqueur `13_32628970` présente une valeur p ajustée de 0,09502 avec Bonferroni et de 0,01900 avec la FDR.

Les cinq marqueurs représentent des loci d'intérêt pour des analyses génétiques et fonctionnelles complémentaires.

### 5.4. Diagramme quantile-quantile (QQ plot)

Le diagramme quantile-quantile permet d'évaluer la distribution des valeurs p observées par rapport à leur distribution théorique attendue sous l'hypothèse nulle d'absence d'association génétique.

Il constitue un outil de diagnostic permettant d'évaluer la calibration des statistiques de test et de détecter une éventuelle inflation ou déflation de celles-ci.

![Diagramme QQ du ratio SDWi/SDWf](resultats_SDW_FarmCPU/QQ.png)

*Figure 2. Diagramme quantile-quantile comparant les valeurs −log₁₀(p) observées et attendues pour le ratio SDWi/SDWf avec le modèle FarmCPU.*

#### Comment lire le diagramme QQ ?

- **Axe des abscisses (X)** : valeurs −log₁₀(p) attendues sous l'hypothèse nulle.
- **Axe des ordonnées (Y)** : valeurs −log₁₀(p) observées lors de la GWAS.
- **Ligne diagonale rouge** : concordance théorique entre les valeurs observées et attendues.
- **Points bleus** : distribution des valeurs p observées.
- **Bande bleu pâle** : intervalle de confiance ponctuel théorique à 95 % sous l'hypothèse d'indépendance des tests.

Cette bande doit être interprétée avec prudence, puisque les marqueurs génétiques peuvent être corrélés en raison du déséquilibre de liaison (LD).

Les différentes situations pouvant être observées sont présentées dans le tableau suivant.

| Observation | Interprétation possible |
|---|---|
| Les points suivent approximativement la diagonale | Bonne concordance entre les distributions observée et attendue |
| Les points dévient globalement au-dessus de la diagonale | Inflation des statistiques de test |
| Les points dévient globalement sous la diagonale | Déflation des statistiques de test ou modèle trop conservateur |
| Une déviation importante apparaît uniquement dans la partie supérieure droite | Présence potentielle d'associations génétiques véritables |

#### Facteur d'inflation génomique (λ)

Le facteur d'inflation génomique permet de quantifier l'écart entre les statistiques de test observées et celles attendues sous l'hypothèse nulle.

Il est calculé à partir du rapport entre la médiane des statistiques du chi carré observées et la médiane théorique d'une distribution du chi carré à un degré de liberté.

$$
\lambda = \frac{\mathrm{médiane}(\chi^2_{observé})}{\mathrm{médiane}(\chi^2_{attendu})}
$$

| Valeur de λ | Interprétation générale |
|---|---|
| λ ≈ 1 | Absence d'inflation ou de déflation importante |
| λ > 1 | Inflation des statistiques de test |
| λ < 1 | Déflation des statistiques de test |

Le facteur d'inflation génomique obtenu dans cette analyse est de :

$$
\lambda = 1,110
$$

#### Interprétation des résultats obtenus

Le diagramme QQ montre que la distribution des valeurs p observées suit approximativement la distribution théorique attendue sous l'hypothèse nulle pour une grande partie des marqueurs.

Une déviation vers le haut est toutefois observable dans la partie supérieure droite du graphique. Cette déviation indique la présence d'un excès de faibles valeurs p par rapport aux valeurs attendues sous l'hypothèse nulle et pourrait refléter de véritables associations génétiques avec le caractère étudié.

Le facteur d'inflation génomique de 1,110 indique une légère inflation des statistiques de test.

Plusieurs facteurs peuvent expliquer cette observation :

- Une structure de population résiduelle.
- Des relations de parenté entre certaines accessions.
- Une architecture génétique polygénique du caractère.
- La présence de valeurs phénotypiques extrêmes.
- Une calibration imparfaite du modèle statistique.

L'intégration des trois premières composantes principales de l'ACP vise à limiter les effets de la structure de population. Cependant, le diagramme QQ ne permet pas, à lui seul, de confirmer l'élimination complète des facteurs de confusion.

Les corrections de Bonferroni et FDR permettent de contrôler les erreurs liées à la réalisation de tests multiples. Elles ne corrigent pas directement une éventuelle inflation des statistiques de test attribuable à la structure de population ou à une mauvaise spécification du modèle.

Les associations significatives doivent donc être interprétées avec prudence et faire l'objet d'analyses de validation complémentaires.

### 5.5. Interprétation des effets alléliques

En complément des valeurs p, l'analyse GWAS permet d'estimer l'effet associé à chaque marqueur sur le caractère phénotypique étudié.

Le script utilise un codage additif des génotypes correspondant au nombre de copies du deuxième allèle indiqué dans la colonne `alleles` du fichier de génotypes.

| SNP | Allèles | Allèle dont l'effet est estimé | MAF | Effet estimé | Erreur type |
|---|---|---|---:|---:|---:|
| 15_17567577 | A/C | C | 0,058 | +0,228 | 0,045 |
| 17_4062322 | T/C | C | 0,073 | +0,205 | 0,040 |
| 7_32115284 | C/T | T | 0,062 | +0,199 | 0,043 |
| 16_3895332 | T/G | G | 0,058 | +0,213 | 0,045 |
| 13_32628970 | C/A | A | 0,120 | +0,169 | 0,044 |

Le SNP `15_17567577`, qui présente la plus faible valeur p, possède un effet allélique estimé à +0,228 et une fréquence allélique mineure de 0,058.

Selon le modèle additif utilisé, chaque copie supplémentaire de l'allèle C est associée à une augmentation estimée de 0,228 unité du ratio SDWi/SDWf, compte tenu des autres variables incluses dans le modèle.

Cependant, la faible fréquence de cet allèle invite à la prudence, puisque l'estimation de son effet repose sur un nombre relativement limité de copies observées dans la population étudiée.

Les cinq SNP significatifs présentent des effets estimés positifs pour le deuxième allèle codé. Ces résultats suggèrent une association avec une augmentation du ratio de biomasse aérienne entre les plantes inoculées et fertilisées.

Une augmentation de ce ratio pourrait être attribuable à une meilleure croissance des plantes inoculées, à une diminution de la biomasse des plantes fertilisées ou à une combinaison de ces deux phénomènes.

Il demeure donc nécessaire de distinguer les effets associés à la croissance générale de ceux spécifiquement liés à la fixation symbiotique de l'azote.

### 5.6. Synthèse des résultats

L'analyse GWAS réalisée avec FarmCPU a permis d'identifier cinq SNP significatifs après correction FDR, dont quatre demeurent significatifs après correction de Bonferroni.

Les principaux résultats sont les suivants :

- Identification de cinq marqueurs significatifs répartis sur cinq chromosomes différents.
- Identification du signal d'association le plus important sur le chromosome 15.
- Mise en évidence d'un marqueur supplémentaire grâce à la correction FDR.
- Observation d'une légère inflation des statistiques de test (λ = 1,110).
- Identification de régions génomiques d'intérêt pour la recherche de gènes candidats.

La concordance de certaines associations avec les résultats de la littérature, leur sensibilité aux valeurs phénotypiques extrêmes ainsi que les pistes de validation biologique sont discutées dans les sections suivantes.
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

Le script fourni analyse SDWi/SDWf chez le soja. Pour conserver les résultats de référence, travailler dans une copie du dossier et choisir un nouveau nom de sortie avant de cliquer sur **Source**.

### Choisir un autre phénotype dans les données Figshare

Par exemple, pour analyser le nombre de nodules (NN) sur les mêmes 20 chromosomes, remplacer les instructions commençant par `trait <-`, `utiliser_test <-`, `p <- lire(` et `racine <-` par celles-ci, chacune à son emplacement.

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

Pour cet exemple, remplacer le bloc d’importation depuis `trait <-` jusqu’à `racine <-` inclusivement, par le bloc suivant. Conserver la fonction `analyser` qui vient ensuite.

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
