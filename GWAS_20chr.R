# FarmCPU | SDWi/SDWf | 20 chromosomes du soja
# Enregistrer le script puis cliquer sur Source, ou utiliser Rscript.
# Le répertoire de travail de la session reste inchangé.
dossier_script <- function() {
  for (cadre in rev(sys.frames())) {
    chemin <- cadre$ofile
    if (length(chemin) == 1L && file.exists(chemin) &&
        !startsWith(basename(chemin), ".active-rstudio-document"))
      return(dirname(normalizePath(chemin, mustWork = TRUE)))
  }
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args) && args[1] != "--file=-")
    return(dirname(normalizePath(sub("^--file=", "", args[1]), mustWork = TRUE)))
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
paquets <- c("data.table","bigmemory","rMVP")
manquants <- setdiff(paquets,rownames(installed.packages()))
if(length(manquants)) install.packages(c("rMVP", "data.table", "bigmemory"))
library(data.table)
library(bigmemory)
library(rMVP)
set.seed(7003)
trait <- "SDW_ratio"
mod <- "FarmCPU"
cle <- function(x) gsub("^(TGX)|[^A-Z0-9]", "", toupper(trimws(x)))

# 1. Un seul phénotype sur les 20 chromosomes, depuis le dépôt ou Figshare.
utiliser_test <- TRUE
fgeno <- file.path(base_script,"test","geno.tsv.gz")
fpheno <- file.path(base_script,"test","pheno.tsv")
if (utiliser_test && file.exists(fgeno) && file.exists(fpheno)) {
  message("Données de test : SDWi/SDWf sur 20 chromosomes")
  p <- fread(fpheno,sep="\t")
  flux <- gzfile(fgeno,"rt")
  lignes <- tryCatch(readLines(flux),finally=close(flux))
  h <- fread(text=paste(lignes,collapse="\n"),sep="\t",header=TRUE,check.names=FALSE)
  rm(lignes)
} else {
  message("Données originales Figshare")
  # 1. Télécharger, vérifier les empreintes et apparier les individus.
  dir.create(dossier_donnees,showWarnings=FALSE)
  lire <- function(id, empreinte) {
    f <- file.path(dossier_donnees,as.character(id))
    options(timeout=max(600, getOption("timeout")))
    if (!file.exists(f)) download.file(paste0("https://ndownloader.figshare.com/files/",id), f, mode="wb")
    stopifnot(unname(tools::md5sum(f)) == empreinte)
    fread(f, sep="\t", header=TRUE, check.names=FALSE)
  }
  p <- lire(16115900,"3ac526c7e837aaddabe841a1ac61b69a")[,.(Sample,SDW_ratio=`SDWi/SDWf`)]
  h <- lire(16115897,"f66d9991eb65d85669029e570a883996")
  ids <- names(h)[-(1:11)]
  i <- match(cle(p$Sample), cle(ids))
  stopifnot(!anyDuplicated(cle(ids)), !anyDuplicated(cle(p$Sample)), !anyNA(i))
  p[, ID := ids[i]]
  h <- h[, c(1:4,11+i), with=FALSE]
}
racine <- file.path(base_script, "resultats_SDW_FarmCPU")
analyser <- function(h,p,d) {
  dir.create(d,recursive=TRUE,showWarnings=FALSE)
  sauver <- function(x, nom) fwrite(x,file.path(d,nom),sep="\t")
  # 2. Exclure les phénotypes manquants avant de calculer les fréquences.
  stopifnot(identical(p$ID,names(h)[-(1:4)]), !anyDuplicated(p$ID),
            all(cle(p$Sample)==cle(p$ID)))
  n0 <- nrow(p)
  p <- p[is.finite(get(trait))]
  x <- as.matrix(h[,p$ID,with=FALSE])
  # HapMap à une lettre. Dosage du second allèle et codes IUPAC hétérozygotes.
  a <- substr(h$alleles,1,1)
  b <- substr(h$alleles,3,3)
  het <- c(AC="M",AG="R",AT="W",CG="S",CT="Y",GT="K")
  code <- unname(het[paste0(pmin(a,b),pmax(a,b))])
  stopifnot(!anyNA(code), all(grepl("^[ACGT]/[ACGT]$",h$alleles)))
  G <- ifelse(x==a,0,ifelse(x==b,2,ifelse(x==code,1,NA_real_)))
  # Les appels non reconnus sont considérés comme manquants.
  freq <- rowMeans(G,na.rm=TRUE)/2
  qc <- data.table(SNP=paste(h$chrom,h$pos,sep="_"), CHR=h$chrom, BP=h$pos,
                   alleles=h$alleles, MAF=pmin(freq,1-freq), manquant=rowMeans(is.na(G)))
  qc[, garde := is.finite(MAF) & MAF>=0.05 & manquant<=0.1]
  sauver(qc,"controle.tsv")
  G <- G[qc$garde,,drop=FALSE]
  # Imputer le dosage moyen du SNP après filtrage.
  ij <- which(is.na(G),arr.ind=TRUE)
  if(nrow(ij)) G[ij] <- rowMeans(G,na.rm=TRUE)[ij[,1]]
  carte <- as.data.frame(qc[garde==TRUE,.(SNP,CHR,BP)])
  stopifnot(!anyDuplicated(carte$SNP), nrow(G)>3, !anyNA(G))

  stopifnot(setequal(carte$CHR,1:20))
  # 3. ACP sur les dosages standardisés et GWAS FarmCPU.
  X <- t(G)
  Z <- scale(X)
  eig <- eigen(tcrossprod(Z),symmetric=TRUE)
  pc <- sweep(eig$vectors[,1:3],2,sqrt(eig$values[1:3]),"*")
  colnames(pc) <- paste0("PC",1:3)
  sauver(data.frame(ID=p$ID,pc),"acp.tsv")
  geno <- as.big.matrix(X,type="double")
  fit <- MVP(phe=as.data.frame(p[,c("ID",trait),with=FALSE]),geno=geno,
             map=carte,method=mod,CV.FarmCPU=pc,ncpus=1,file.output=FALSE)
  stopifnot(identical(as.character(fit$map[,1]),carte$SNP))
  r <- as.data.table(fit$farmcpu.results)
  setnames(r,c("effet","erreur_type","P"))
  r <- cbind(qc[garde==TRUE,.(SNP,CHR,BP,alleles,MAF)],r)
  # Conserver les marqueurs sans p dans un fichier et dans le dénominateur.
  total <- nrow(r)
  sauver(r[!is.finite(P)],"sans_p.tsv")
  r <- r[is.finite(P)]
  stopifnot(nrow(r)>0,all(r$P>=0 & r$P<=1))
  seuil <- 0.05/total
  r[, P_Bonferroni := p.adjust(P,"bonferroni",n=total)]
  # Deux corrections distinctes sur la même famille de tests par caractère.
  r[, P_FDR_BH := p.adjust(P,"BH",n=total)]
  r[, bonf := P_Bonferroni <= .05]
  r[, fdr := P_FDR_BH <= .05]
  sauver(r[order(P)],"associations.tsv")
  sauver(r[bonf | fdr][order(P)],"significatifs.tsv")

  # 4. Manhattan et QQ avec enveloppe ponctuelle indicative sous indépendance.
  logp <- function(z) -log10(pmax(z,.Machine$double.xmin))
  offset <- c(0,cumsum(tapply(r$BP,r$CHR,max)+2e6))
  pos <- (r$BP+offset[r$CHR])/1e6
  # Exporter chaque figure, puis la tracer dans Plots en session interactive.
  figure <- function(nom, tracer) {
    png(file.path(d, nom), width=1500, height=950, res=160)
    tryCatch(tracer(), finally=dev.off())
    if (interactive()) {
      tryCatch(tracer(), error=function(e)
        warning("PNG enregistré, affichage impossible : ", conditionMessage(e)))
    }
  }
  figure("Manhattan.png", function() {
    plot(pos,logp(r$P),pch=16,cex=.6,col=c("#135478","#159482")[1+(r$CHR-1)%%2],
         xaxt="n",xlab="Chromosome",ylab=expression(-log[10](p)),
         ylim=c(0,max(logp(c(seuil,r$P)))+.5),main=paste(trait,"|",mod))
    axis(1,at=tapply(pos,r$CHR,mean),labels=sort(unique(r$CHR)),cex.axis=.8)
    abline(h=logp(seuil),col="firebrick",lty=2,lwd=2)
    points(pos[r$fdr],logp(r$P[r$fdr]),pch=19,col="darkorange")
    points(pos[r$P<=seuil],logp(r$P[r$P<=seuil]),pch=19,col="firebrick")
  })

  m <- nrow(r)
  k <- seq_len(m)
  att <- logp(ppoints(m))
  obs <- logp(sort(r$P))
  haut <- logp(qbeta(.025,k,m+1-k))
  bas <- logp(qbeta(.975,k,m+1-k))
  lambda <- median(qchisq(r$P,1,lower.tail=FALSE))/qchisq(.5,1)
  figure("QQ.png", function() {
    plot(att,obs,type="n",ylim=range(0,haut,obs),xlab="-log10(p) attendu",
         ylab="-log10(p) observé",main=sprintf("%s | Diagramme QQ   (lambda = %.3f)",paste(trait,mod),lambda))
    polygon(c(att,rev(att)),c(haut,rev(bas)),border=NA,col="#D6EBEB")
    abline(0,1,col="firebrick",lty=2,lwd=2)
    points(att,obs,pch=16,cex=.65,col="#135478")
  })
  capture.output(cat("Individus avant et après exclusion :",n0,nrow(p),
                     "\nSNP avant et après filtrage :",nrow(h),total," p valides :",m,
                     "\nDosages imputés :",nrow(ij),"\nSeuil :",seuil,
                     "\nSNP FDR BH :",sum(r$fdr),"\nSNP Bonferroni :",sum(r$P<=seuil),"\nLambda :",lambda,"\n"),
                 sessionInfo(),file=file.path(d,"bilan.txt"))
  data.table(modele=mod,trait=trait,N=nrow(p),SNP=total,p_valides=m,imputes=nrow(ij),lambda=lambda,
             seuil=seuil,Bonferroni=sum(r$bonf),FDR=sum(r$fdr),min_BH=min(r$P_FDR_BH),minimum=r$SNP[which.min(r$P)],P=min(r$P))
}
bilan <- analyser(h,p,racine)
fwrite(bilan,file.path(racine,"resume.tsv"),sep="\t")
print(bilan)

message("Résultats enregistrés dans ", racine)
