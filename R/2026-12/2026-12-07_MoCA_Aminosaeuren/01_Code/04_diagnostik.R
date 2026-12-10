args<-commandArgs(FALSE)
root<-dirname(dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)]))))
d<-read.csv(file.path(root,'02_Daten/Paare.csv'))
aa<-c('alanine','asparagine','glutamine','glycine','isoleucine','leucine','lysine','ornithine','phenylalanine','threonine','tryptophan','tyrosine','valine')
# This diagnostic was added after inspecting the planned strict comparison.
# It evaluates influence, without selecting models or new hypothesis tests.
z<-d[d$group=='GFD_R' | (d$group %in% c('GFD_N','STD_N') & d$delta_moca<=0),]
z$group<-factor(z$group,levels=c('GFD_R','GFD_N','STD_N'))
output<-list()
for(a in aa) {
 z$x<-log2(z[[paste0(a,'_0')]]);z$y<-log2(z[[paste0(a,'_12')]])
 f<-lm(y~group+x+moca0,z)
 for(g in c('GFD_N','STD_N')) {
  term<-paste0('group',g);est<- -coef(f)[term]
  loo<-sapply(seq_len(nrow(z)),function(i) -coef(lm(y~group+x+moca0,z[-i,]))[term])
  output[[length(output)+1]]<-data.frame(analyte=a,contrast=paste0('GFD_R_vs_',g),full_percent=100*(2^est-1),min_percent=100*(2^min(loo)-1),max_percent=100*(2^max(loo)-1),direction_changes=sum(sign(loo)!=sign(est)),max_leverage=max(hatvalues(f)),max_cooks=max(cooks.distance(f)))
 }
}
write.csv(do.call(rbind,output),file.path(root,'05_Pruefung/Enger_Vergleich_Einfluss.csv'),row.names=FALSE)
overview<-do.call(rbind,lapply(c('GFD_R','GFD_N','STD_N','STD_R'),function(g) {
 x<-d[d$group==g,];data.frame(group=g,n=nrow(x),moca_min=min(x$moca0),moca_max=max(x$moca0),n_moca26_to28=sum(x$moca0>=26 & x$moca0<=28),n_ceiling=sum(x$moca0>=29))
}))
write.csv(overview,file.path(root,'05_Pruefung/MoCA_Ueberlappung.csv'),row.names=FALSE)
# Shared scales support direct visual comparison of the two planned contrasts.
r<-read.csv(file.path(root,'03_Ergebnisse/Hauptvergleiche.csv'))
labs<-c('Alanin','Asparagin','Glutamin','Glycin','Isoleucin','Leucin','Lysin','Ornithin','Phenylalanin','Threonin','Tryptophan','Tyrosin','Valin');names(labs)<-aa
pdf(file.path(root,'03_Ergebnisse/Abbildung_Hauptvergleiche.pdf'),width=9,height=7,family='Helvetica',useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(5,8,4,1),mgp=c(2.8,.7,0),font.main=1,cex.main=.95)
xl<-range(c(r$percent_lower,r$percent_upper,0));pad<-diff(xl)*.06
for(g in c('GFD_N','STD_N')) {
 s<-r[r$contrast==paste0('GFD_R_vs_',g),];y<-rev(seq_len(nrow(s)))
 plot(s$percent,y,xlim=xl+c(-pad,pad),ylim=c(.5,13.5),yaxt='n',ylab='',xlab='Adjustierte Differenz bei V6 (%)',pch=19,col='#7A243A',main=if(g=='GFD_N') 'Diät verbessert gegen Diät übrige' else 'Diät verbessert gegen Kontrolle übrige')
 abline(v=0,col='grey60',lty=2);segments(s$percent_lower,y,s$percent_upper,y,col='#7A243A')
 axis(2,at=y,labels=labs[s$analyte],las=1,tick=FALSE,cex.axis=.82)
}
mtext('Punktweise 95 Prozent Intervalle. 13 Aminosäuren und zwei Hauptkontraste.',side=1,outer=TRUE,line=-1,cex=.75)
dev.off()
print(overview,row.names=FALSE)
