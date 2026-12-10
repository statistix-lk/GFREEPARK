args <- commandArgs(FALSE)
script <- normalizePath(sub('^--file=', '', args[grepl('^--file=', args)]))
root <- dirname(dirname(script))
out <- file.path(root, '03_Ergebnisse')
d <- read.csv(file.path(root, '02_Daten/Paare.csv'), stringsAsFactors=FALSE)
aa <- c('alanine','asparagine','glutamine','glycine','isoleucine','leucine','lysine','ornithine','phenylalanine','threonine','tryptophan','tyrosine','valine')
names_de <- c('Alanin','Asparagin','Glutamin','Glycin','Isoleucin','Leucin','Lysin','Ornithin','Phenylalanin','Threonin','Tryptophan','Tyrosin','Valin')
names(names_de) <- aa
stopifnot(requireNamespace('sandwich',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE))
stopifnot(nrow(d)==57, !anyDuplicated(d$analysis_id), all(d$delta_moca==d$moca12-d$moca0))
stopifnot(identical(as.integer(table(factor(d$group,levels=c('GFD_R','GFD_N','STD_N','STD_R')))),c(18L,12L,19L,8L)))
for (a in aa) stopifnot(all(is.finite(d[[paste0(a,'_0')]])),all(d[[paste0(a,'_0')]]>0),all(d[[paste0(a,'_12')]]>0))
write <- function(x,name) write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE,na='')

dataset <- function(variant) {
  z <- d
  if(variant=='threshold3') z$group <- ifelse(z$diet==1,ifelse(z$delta_moca>=3,'GFD_R','GFD_N'),ifelse(z$delta_moca>=3,'STD_R','STD_N'))
  if(variant=='all_controls') z$group[z$diet==0] <- 'STD_N'
  z <- z[z$group!='STD_R',]
  if(variant=='ceiling28') z <- z[z$moca0<=28,]
  if(variant=='strict_nonimprovement') z <- z[z$group=='GFD_R' | z$delta_moca<=0,]
  z$group <- factor(z$group,levels=c('GFD_R','GFD_N','STD_N'))
  z
}
fit_one <- function(z,a,variant) {
  z$x <- z[[paste0(a,'_0')]]
  z$y <- z[[paste0(a,'_12')]]
  if(variant!='raw_scale') {z$x <- log2(z$x);z$y <- log2(z$y)}
  formula <- if(variant=='no_moca') y~group+x else if(variant=='age_duration') y~group+x+moca0+age+duration else y~group+x+moca0
  f <- lm(formula,data=z,na.action=na.fail)
  X <- model.matrix(f)
  stopifnot(qr(X)$rank==ncol(X), all(hatvalues(f)<1))
  V <- sandwich::vcovHC(f,type='HC3')
  rr <- do.call(rbind,lapply(c('GFD_N','STD_N'), function(g) {
    term <- paste0('group',g)
    b <- -coef(f)[term];se <- sqrt(V[term,term]);df <- df.residual(f)
    ci <- b+c(-1,1)*qt(.975,df)*se
    data.frame(analyte=a,variant=variant,contrast=paste0('GFD_R_vs_',g),n=nobs(f),n_A=sum(z$group=='GFD_R'),n_B=sum(z$group=='GFD_N'),n_C=sum(z$group=='STD_N'),parameters=ncol(X),df=df,
      estimate=unname(b),se=se,lower=ci[1],upper=ci[2],p=2*pt(-abs(b/se),df),
      ratio=if(variant=='raw_scale') NA else 2^b,ratio_lower=if(variant=='raw_scale') NA else 2^ci[1],ratio_upper=if(variant=='raw_scale') NA else 2^ci[2],
      percent=if(variant=='raw_scale') NA else 100*(2^b-1),percent_lower=if(variant=='raw_scale') NA else 100*(2^ci[1]-1),percent_upper=if(variant=='raw_scale') NA else 100*(2^ci[2]-1),
      max_leverage=max(hatvalues(f)),max_cooks=max(cooks.distance(f)),row.names=NULL)
  }))
  list(result=rr,model=f)
}
variants <- c('primary','no_moca','age_duration','raw_scale','ceiling28','all_controls','strict_nonimprovement','threshold3')
results <- list(); models <- list()
for (variant in variants) {
  z <- dataset(variant)
  rows <- list()
  for(a in aa) {
    fit <- fit_one(z,a,variant)
    rows[[a]] <- fit$result
    if(variant=='primary') models[[a]] <- fit$model
  }
  r <- do.call(rbind,rows)
  r$q_BH <- p.adjust(r$p,'BH')
  r$p_Holm <- p.adjust(r$p,'holm')
  results[[variant]] <- r
}
primary <- results$primary
write(primary,'Hauptvergleiche')
write(do.call(rbind,results[-1]),'Sensitivitaeten')
deriv <- fit_one(dataset('primary'),'dimethylglycine','primary')$result
expanded <- rbind(primary[,setdiff(names(primary),c('q_BH','p_Holm'))],deriv)
expanded$q_BH_28 <- p.adjust(expanded$p,'BH')
expanded$p_Holm_28 <- p.adjust(expanded$p,'holm')
write(expanded,'Ergaenzung_Dimethylglycin')

desc <- list()
for(a in c(aa,'dimethylglycine')) for(g in c('GFD_R','GFD_N','STD_N','STD_R')) {
  z <- d[d$group==g,];b <- z[[paste0(a,'_0')]];e <- z[[paste0(a,'_12')]];v <- log2(e/b);n <- length(v)
  ci <- mean(v)+c(-1,1)*qt(.975,n-1)*sd(v)/sqrt(n)
  desc[[length(desc)+1]] <- data.frame(analyte=a,group=g,n=n,
    baseline_median=median(b),baseline_q1=unname(quantile(b,.25)),baseline_q3=unname(quantile(b,.75)),
    month12_median=median(e),month12_q1=unname(quantile(e,.25)),month12_q3=unname(quantile(e,.75)),
    change_median=median(e-b),change_q1=unname(quantile(e-b,.25)),change_q3=unname(quantile(e-b,.75)),
    geometric_change_percent=100*(2^mean(v)-1),change_lower=100*(2^ci[1]-1),change_upper=100*(2^ci[2]-1))
}
write(do.call(rbind,desc),'Aminosaeuren_Verlauf')
base <- list()
for(g in c('GFD_R','GFD_N','STD_N','STD_R')) for(v in c('moca0','moca12','delta_moca','age','duration')) {
  x <- d[d$group==g,v]
  base[[length(base)+1]] <- data.frame(group=g,variable=v,n=sum(!is.na(x)),mean=mean(x,na.rm=TRUE),sd=sd(x,na.rm=TRUE),median=median(x,na.rm=TRUE),q1=unname(quantile(x,.25,na.rm=TRUE)),q3=unname(quantile(x,.75,na.rm=TRUE)),min=min(x,na.rm=TRUE),max=max(x,na.rm=TRUE))
}
write(do.call(rbind,base),'Gruppenbeschreibung')
write(as.data.frame(table(group=d$group,sex_code=d$sex_code)),'Geschlechtscode')
loo <- list();z <- dataset('primary')
for(a in aa) for(i in seq_len(nrow(z))) {
  r <- fit_one(z[-i,],a,'primary')$result
  loo[[length(loo)+1]] <- data.frame(analyte=a,contrast=r$contrast,removed=z$analysis_id[i],estimate=r$estimate)
}
loo <- do.call(rbind,loo)
write.csv(loo,file.path(root,'05_Pruefung/Leave_one_out_Einzeln.csv'),row.names=FALSE)
loo_summary <- do.call(rbind,lapply(seq_len(nrow(primary)),function(i) {
  r <- primary[i,];x <- loo$estimate[loo$analyte==r$analyte & loo$contrast==r$contrast]
  data.frame(analyte=r$analyte,contrast=r$contrast,full_percent=r$percent,min_percent=100*(2^min(x)-1),max_percent=100*(2^max(x)-1),direction_changes=sum(sign(x)!=sign(r$estimate)))
}))
write(loo_summary,'Einfluss_einzelner_Personen')
write(do.call(rbind,lapply(variants,function(v) {r<-results[[v]];data.frame(variant=v,n=r$n[1],n_A=r$n_A[1],n_B=r$n_B[1],n_C=r$n_C[1],raw_p_below05=sum(r$p<.05),BH_below05=sum(r$q_BH<.05),Holm_below05=sum(r$p_Holm<.05),minimum_q=min(r$q_BH))})),'Vergleich_der_Modelle')

# Scientific plots, without identifiers or data-dependent choice of analytes.
pdf(file.path(out,'Abbildung_Hauptvergleiche.pdf'),width=9,height=7,family='Helvetica',useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(5,8,4,1),mgp=c(2.8,.7,0),font.main=1,cex.main=.95)
for(g in c('GFD_N','STD_N')) {
  r <- primary[primary$contrast==paste0('GFD_R_vs_',g),];y<-rev(seq_len(nrow(r)))
  xl <- range(c(r$percent_lower,r$percent_upper,0));pad<-diff(xl)*.06
  plot(r$percent,y,xlim=xl+c(-pad,pad),ylim=c(.5,13.5),yaxt='n',ylab='',xlab='Adjustierte Differenz bei V6 (%)',pch=19,col='#7A243A',main=if(g=='GFD_N') 'Diät verbessert gegen Diät übrige' else 'Diät verbessert gegen Kontrolle übrige')
  abline(v=0,col='grey60',lty=2)
  segments(r$percent_lower,y,r$percent_upper,y,col='#7A243A')
  axis(2,at=y,labels=names_de[r$analyte],las=1,tick=FALSE,cex.axis=.82)
}
mtext('Punktweise 95 Prozent Intervalle. 13 Aminosäuren und zwei Hauptkontraste.',side=1,outer=TRUE,line=-1,cex=.75)
dev.off()
pdf(file.path(root,'05_Pruefung/Modelldiagnostik.pdf'),width=9,height=5.5,family='Helvetica',useDingbats=FALSE)
for(a in aa) {
  f<-models[[a]];par(mfrow=c(1,2),mar=c(4.5,4.5,3,1),font.main=1)
  plot(fitted(f),residuals(f),pch=19,cex=.65,xlab='Angepasster Wert auf log2 Skala',ylab='Residuum',main=names_de[a]);abline(h=0,col='grey50')
  qqnorm(rstandard(f),pch=19,cex=.65,main='Standardisierte Residuen');qqline(rstandard(f),col='#7A243A')
}
dev.off()
pdf(file.path(out,'Abbildung_MoCA_Ausgangswerte.pdf'),width=8,height=4.8,family='Helvetica',useDingbats=FALSE)
par(mar=c(5,4,2,1),font.main=1)
groups<-c('GFD_R','GFD_N','STD_N','STD_R');labels<-c('Diät verbessert','Diät übrige','Kontrolle übrige','Kontrolle verbessert')
boxplot(lapply(groups,function(g)d$moca0[d$group==g]),names=labels,outline=FALSE,ylab='MoCA bei V1',col='#F3E7CF',las=1,cex.axis=.8,ylim=c(18,30))
set.seed(20261207)
for(i in seq_along(groups)) points(jitter(rep(i,sum(d$group==groups[i])),amount=.10),d$moca0[d$group==groups[i]],pch=19,col='#7A243A',cex=.7)
abline(h=28.5,col='grey50',lty=2)
dev.off()
saveRDS(models,file.path(root,'05_Pruefung/Hauptmodelle.rds'))
capture.output(sessionInfo(),file=file.path(root,'05_Pruefung/R_Umgebung.txt'))
print(primary[,c('analyte','contrast','percent','percent_lower','percent_upper','p','q_BH')],row.names=FALSE,digits=4)
