# BVG-7003 · Devoir 3 — Association pangénomique chez le soja ----
# FarmCPU | SDWi/SDWf | 20 chromosomes du soja
# Enregistrer le script puis cliquer sur Source, ou utiliser Rscript.
# Le répertoire de travail de la session reste inchangé.

# 1. Préparer la session et localiser le projet ----
dossier_script <- function() {
  # Repérer le chemin transmis par source(). Ignorer le document temporaire
  # que RStudio peut créer pendant l’exécution.
  for (cadre in rev(sys.frames())) {
    chemin <- cadre$ofile
    if (length(chemin) == 1L && file.exists(chemin) &&
        !startsWith(basename(chemin), ".active-rstudio-document"))
      return(dirname(normalizePath(chemin, mustWork = TRUE)))
  }
  # Avec Rscript, récupérer le chemin dans les arguments de lancement.
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args) && args[1] != "--file=-")
    return(dirname(normalizePath(sub("^--file=", "", args[1]), mustWork = TRUE)))
  # En dernier recours, consulter le fichier actif dans l’éditeur RStudio.
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    chemin <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(chemin) && file.exists(chemin))
      return(dirname(normalizePath(chemin, mustWork = TRUE)))
  }
  stop("Enregistrer le fichier R puis utiliser Source ou Rscript avec son chemin.")
}
base_script <- dossier_script()
dossier_donnees <- file.path(base_script, "donnees")
# data.table lit et écrit les tableaux. bigmemory fournit le format de
# matrice attendu par rMVP, qui exécute FarmCPU. Si un paquet manque, la
# commande d’installation porte sur les trois.
paquets <- c("data.table","bigmemory","rMVP")
manquants <- setdiff(paquets,rownames(installed.packages()))
if(length(manquants)) install.packages(c("rMVP", "data.table", "bigmemory"))
library(data.table)
library(bigmemory)
library(rMVP)
# Fixer la graine pour reproduire les éventuels tirages aléatoires.
set.seed(7003)
# SDW_ratio = masse sèche aérienne des plantes inoculées divisée par celle
# des plantes fertilisées. Une valeur de 1 indique des masses égales.
trait <- "SDW_ratio"
mod <- "FarmCPU"
# Harmoniser les identifiants pour l’appariement. Par exemple, « TGx 1951-9F
# » et « 1951-9F » donnent la même clé. Les noms originaux restent
# disponibles.
cle <- function(x) gsub("^(TGX)|[^A-Z0-9]", "", toupper(trimws(x)))


# 2. Choisir la source et apparier les accessions ----
# TRUE utilise les deux fichiers du dépôt s’ils sont présents. FALSE ou un
# fichier absent active la lecture des originaux Figshare. Les deux chemins
# analysent un seul caractère sur les 20 chromosomes.
utiliser_test <- TRUE
fgeno <- file.path(base_script,"test","geno.tsv.gz")
fpheno <- file.path(base_script,"test","pheno.tsv")
if (utiliser_test && file.exists(fgeno) && file.exists(fpheno)) {
  message("Données de test : SDWi/SDWf sur 20 chromosomes")
  # p contient une ligne par accession. h contient une ligne par SNP. Lire le
  # fichier compressé en mémoire et conserver les noms exacts des colonnes.
  p <- fread(fpheno,sep="\t")
  flux <- gzfile(fgeno,"rt")
  lignes <- tryCatch(readLines(flux),finally=close(flux))
  h <- fread(text=paste(lignes,collapse="\n"),sep="\t",header=TRUE,check.names=FALSE)
  rm(lignes)
} else {
  message("Données originales Figshare")
  # Réutiliser les fichiers déjà téléchargés. Comparer leur empreinte MD5 à
  # celle de la version attendue avant de lire les données.
  dir.create(dossier_donnees,showWarnings=FALSE)
  lire <- function(id, empreinte) {
    f <- file.path(dossier_donnees,as.character(id))
    options(timeout=max(600, getOption("timeout")))
    if (!file.exists(f)) download.file(paste0("https://ndownloader.figshare.com/files/",id), f, mode="wb")
    stopifnot(unname(tools::md5sum(f)) == empreinte)
    fread(f, sep="\t", header=TRUE, check.names=FALSE)
  }
  # Sélectionner SDWi/SDWf parmi les neuf caractères et lui donner le même nom
  # que dans le jeu de test.
  p <- lire(16115900,"3ac526c7e837aaddabe841a1ac61b69a")[,.(Sample,SDW_ratio=`SDWi/SDWf`)]
  h <- lire(16115897,"f66d9991eb65d85669029e570a883996")
  # Les 11 premières colonnes HapMap décrivent les marqueurs. match() repère
  # ensuite chaque accession dans l’ordre du tableau phénotypique.
  ids <- names(h)[-(1:11)]
  i <- match(cle(p$Sample), cle(ids))
  # Arrêter l’analyse si une clé est ambiguë ou si un individu manque.
  stopifnot(!anyDuplicated(cle(ids)), !anyDuplicated(cle(p$Sample)), !anyNA(i))
  p[, ID := ids[i]]
  # Conserver quatre colonnes descriptives, puis les génotypes appariés. Le
  # décalage de 11 tient compte des colonnes initiales du HapMap.
  h <- h[, c(1:4,11+i), with=FALSE]
}
# Les exécutions successives remplacent les résultats dans ce dossier.
racine <- file.path(base_script, "resultats_SDW_FarmCPU")

# 3. Contrôler la qualité des individus et des marqueurs ----
analyser <- function(h,p,d) {
  dir.create(d,recursive=TRUE,showWarnings=FALSE)
  sauver <- function(x, nom) fwrite(x,file.path(d,nom),sep="\t")
  # Comparer les identifiants avant tout calcul. Un décalage associerait le
  # phénotype d’une plante au génotype d’une autre.
  stopifnot(identical(p$ID,names(h)[-(1:4)]), !anyDuplicated(p$ID),
            all(cle(p$Sample)==cle(p$ID)))
  # Conserver l’effectif initial pour le bilan. Retirer les ratios absents ou
  # non finis, puis sélectionner les mêmes individus dans h (259 sur 281).
  n0 <- nrow(p)
  p <- p[is.finite(get(trait))]
  x <- as.matrix(h[,p$ID,with=FALSE])

  # 3.1. Convertir les appels HapMap en dosages diploïdes ----
  # Pour A/C, A vaut 0, M (hétérozygote A/C) vaut 1 et C vaut 2. Le dosage
  # compte les copies du deuxième allèle, qui peut être majoritaire.
  a <- substr(h$alleles,1,1)
  b <- substr(h$alleles,3,3)
  het <- c(AC="M",AG="R",AT="W",CG="S",CT="Y",GT="K")
  # Trier les deux bases pour trouver le code IUPAC quelle que soit leur
  # orientation. Vérifier le format biallélique avant le codage.
  code <- unname(het[paste0(pmin(a,b),pmax(a,b))])
  stopifnot(!anyNA(code), all(grepl("^[ACGT]/[ACGT]$",h$alleles)))
  G <- ifelse(x==a,0,ifelse(x==b,2,ifelse(x==code,1,NA_real_)))
  # Les appels non reconnus sont manquants. Diviser le dosage moyen observé
  # par deux pour obtenir la fréquence du deuxième allèle. La MAF est la plus
  # petite des deux fréquences alléliques.
  freq <- rowMeans(G,na.rm=TRUE)/2
  qc <- data.table(SNP=paste(h$chrom,h$pos,sep="_"), CHR=h$chrom, BP=h$pos,
                   alleles=h$alleles, MAF=pmin(freq,1-freq), manquant=rowMeans(is.na(G)))
  # Garder les SNP dont la MAF atteint 5 % et dont au plus 10 % des appels
  # manquent. Exporter les décisions avant d’écarter les autres marqueurs.
  qc[, garde := is.finite(MAF) & MAF>=0.05 & manquant<=0.1]
  sauver(qc,"controle.tsv")
  G <- G[qc$garde,,drop=FALSE]
  # Repérer les cases manquantes par ligne et colonne. Chaque ligne de G
  # correspond à un SNP. Sa moyenne fournit le dosage de remplacement. Cette
  # étape est sans effet si aucun appel ne manque.
  ij <- which(is.na(G),arr.ind=TRUE)
  if(nrow(ij)) G[ij] <- rowMeans(G,na.rm=TRUE)[ij[,1]]
  # Appliquer le même filtre à la carte et à G pour conserver leur ordre. Les
  # identifiants combinent chromosome et position physique en bases.
  carte <- as.data.frame(qc[garde==TRUE,.(SNP,CHR,BP)])
  stopifnot(!anyDuplicated(carte$SNP), nrow(G)>3, !anyNA(G))

  stopifnot(setequal(carte$CHR,1:20))

  # 3.2. Calculer les trois covariables de structure par ACP ----
  # Transposer G pour obtenir un individu par ligne et un SNP par colonne.
  # Conserver les dosages X pour FarmCPU et standardiser une copie Z pour
  # l’ACP.
  X <- t(G)
  Z <- scale(X)
  # Diagonaliser Z multipliée par sa transposée. Cette matrice a une ligne par
  # individu et reste petite même avec des milliers de SNP.
  eig <- eigen(tcrossprod(Z),symmetric=TRUE)
  # Multiplier chaque vecteur propre par la racine de sa valeur propre pour
  # obtenir les scores des individus sur les trois premiers axes. Le nombre
  # d’axes est fixé à trois pour cette démonstration.
  pc <- sweep(eig$vectors[,1:3],2,sqrt(eig$values[1:3]),"*")
  colnames(pc) <- paste0("PC",1:3)
  sauver(data.frame(ID=p$ID,pc),"acp.tsv")

  # 4. Tester les associations avec FarmCPU dans rMVP ----
  geno <- as.big.matrix(X,type="double")
  # phe associe chaque ID à son ratio. map décrit les colonnes de geno.
  # CV.FarmCPU ajuste les tests sur les trois axes d’ascendance. FarmCPU
  # alterne les tests à effets fixes et la sélection de marqueurs servant de
  # covariables. Un seul cœur est utilisé et le script gère les sorties.
  fit <- MVP(phe=as.data.frame(p[,c("ID",trait),with=FALSE]),geno=geno,
             map=carte,method=mod,CV.FarmCPU=pc,ncpus=1,file.output=FALSE)
  # Vérifier l’ordre des SNP avant de joindre les résultats à la carte.
  # L’effet estimé correspond à une copie supplémentaire du deuxième allèle,
  # en unités du ratio SDWi/SDWf.
  stopifnot(identical(as.character(fit$map[,1]),carte$SNP))
  r <- as.data.table(fit$farmcpu.results)
  setnames(r,c("effet","erreur_type","P"))
  r <- cbind(qc[garde==TRUE,.(SNP,CHR,BP,alleles,MAF)],r)

  # 4.1. Corriger les tests multiples au seuil de 5 % ----
  # Compter tous les SNP soumis avant d’isoler ceux sans valeur p finie. Sur
  # les données fournies, 36 480 valeurs p sont valides pour 36 481 SNP. Les
  # deux corrections conservent le dénominateur initial.
  total <- nrow(r)
  sauver(r[!is.finite(P)],"sans_p.tsv")
  r <- r[is.finite(P)]
  stopifnot(nrow(r)>0,all(r$P>=0 & r$P<=1))
  # Bonferroni contrôle le risque d’au moins un faux positif. Le seuil brut de
  # 0,05 divisé par le nombre de SNP sert aussi au graphique de Manhattan.
  seuil <- 0.05/total
  r[, P_Bonferroni := p.adjust(P,"bonferroni",n=total)]
  # Benjamini-Hochberg vise à contrôler la proportion moyenne de fausses
  # découvertes parmi les rejets. Appliquer les deux corrections séparément
  # aux mêmes valeurs p brutes.
  r[, P_FDR_BH := p.adjust(P,"BH",n=total)]
  r[, bonf := P_Bonferroni <= .05]
  r[, fdr := P_FDR_BH <= .05]
  # Classer par valeur p croissante. Le symbole | retient les marqueurs
  # significatifs selon au moins une méthode, sans les compter deux fois.
  sauver(r[order(P)],"associations.tsv")
  sauver(r[bonf | fdr][order(P)],"significatifs.tsv")


  # 5. Visualiser les associations et évaluer la calibration ----
  # Limiter les valeurs très proches de zéro pour éviter un logarithme infini.
  # Une petite valeur p donne un point haut sur le graphique.
  logp <- function(z) -log10(pmax(z,.Machine$double.xmin))
  # Placer les chromosomes bout à bout avec une marge de deux millions de
  # bases. Ces décalages ne modifient pas les coordonnées exportées.
  offset <- c(0,cumsum(tapply(r$BP,r$CHR,max)+2e6))
  pos <- (r$BP+offset[r$CHR])/1e6
  # Écrire le PNG, fermer le périphérique même en cas d’erreur, puis
  # reproduire la figure dans la session interactive si elle est disponible.
  figure <- function(nom, tracer) {
    png(file.path(d, nom), width=1500, height=950, res=160)
    tryCatch(tracer(), finally=dev.off())
    if (interactive()) {
      tryCatch(tracer(), error=function(e)
        warning("PNG enregistré, affichage impossible : ", conditionMessage(e)))
    }
  }

  # 5.1. Manhattan — position génomique et force de l’association ----
  figure("Manhattan.png", function() {
    plot(pos,logp(r$P),pch=16,cex=.6,col=c("#135478","#159482")[1+(r$CHR-1)%%2],
         xaxt="n",xlab="Chromosome",ylab=expression(-log[10](p)),
         ylim=c(0,max(logp(c(seuil,r$P)))+.5),main=paste(trait,"|",mod))
    axis(1,at=tapply(pos,r$CHR,mean),labels=sort(unique(r$CHR)),cex.axis=.8)
    # La ligne pointillée indique le seuil de Bonferroni. Tracer les SNP retenus
    # par la FDR en orange puis superposer les SNP Bonferroni en rouge. Seuls
    # les signaux propres à la FDR restent orange.
    abline(h=logp(seuil),col="firebrick",lty=2,lwd=2)
    points(pos[r$fdr],logp(r$P[r$fdr]),pch=19,col="darkorange")
    points(pos[r$P<=seuil],logp(r$P[r$P<=seuil]),pch=19,col="firebrick")
  })


  # 5.2. QQ — comparaison des valeurs p observées et attendues ----
  m <- nrow(r)
  # Comparer les valeurs p brutes triées aux quantiles attendus sous une loi
  # uniforme en l’absence d’association.
  k <- seq_len(m)
  att <- logp(ppoints(m))
  obs <- logp(sort(r$P))
  # Les quantiles bêta donnent une enveloppe ponctuelle à 95 % sous
  # indépendance. La liaison entre marqueurs rend cette bande indicative. Le
  # logarithme négatif inverse l’ordre des bornes.
  haut <- logp(qbeta(.025,k,m+1-k))
  bas <- logp(qbeta(.975,k,m+1-k))
  # Convertir les valeurs p en statistiques du chi carré à un degré de
  # liberté. Diviser leur médiane par la médiane théorique. Un lambda
  # supérieur à 1 suggère une inflation, sans en identifier la cause.
  lambda <- median(qchisq(r$P,1,lower.tail=FALSE))/qchisq(.5,1)
  figure("QQ.png", function() {
    plot(att,obs,type="n",ylim=range(0,haut,obs),xlab="-log10(p) attendu",
         ylab="-log10(p) observé",main=sprintf("%s | Diagramme QQ   (lambda = %.3f)",paste(trait,mod),lambda))
    polygon(c(att,rev(att)),c(haut,rev(bas)),border=NA,col="#D6EBEB")
    abline(0,1,col="firebrick",lty=2,lwd=2)
    points(att,obs,pch=16,cex=.65,col="#135478")
  })

  # 5.3. Enregistrer le bilan et les versions des logiciels ----
  capture.output(cat("Individus avant et après exclusion :",n0,nrow(p),
                     "\nSNP avant et après filtrage :",nrow(h),total," p valides :",m,
                     "\nDosages imputés :",nrow(ij),"\nSeuil :",seuil,
                     "\nSNP FDR BH :",sum(r$fdr),"\nSNP Bonferroni :",sum(r$P<=seuil),"\nLambda :",lambda,"\n"),
                 sessionInfo(),file=file.path(d,"bilan.txt"))
  # Renvoyer une ligne de synthèse. En cas d’égalité, which.min indique le
  # premier SNP ayant la valeur p minimale.
  data.table(modele=mod,trait=trait,N=nrow(p),SNP=total,p_valides=m,imputes=nrow(ij),lambda=lambda,
             seuil=seuil,Bonferroni=sum(r$bonf),FDR=sum(r$fdr),min_BH=min(r$P_FDR_BH),minimum=r$SNP[which.min(r$P)],P=min(r$P))
}

# 6. Lancer l’analyse et écrire le résumé final ----
bilan <- analyser(h,p,racine)
fwrite(bilan,file.path(racine,"resume.tsv"),sep="\t")
print(bilan)

message("Résultats enregistrés dans ", racine)
