out <- "revision_stage3_assembly/Fig1_workflow_v2"
cols <- c("#EEF1E7", "#DCE7D5", "#F3E6BE", "#E8D8C8", "#DCE5E8")
publication_font_family <- "Times New Roman"
draw <- function() {
  par(mar=c(.2,.2,.2,.2), family="serif"); plot.new(); plot.window(xlim=c(0,1),ylim=c(0,1))
  boxes <- list(c(.02,.69,.19,.91),c(.22,.69,.39,.91),c(.42,.69,.59,.91),c(.62,.69,.79,.91),c(.82,.69,.98,.91),
                c(.12,.25,.34,.50),c(.39,.25,.61,.50),c(.66,.25,.88,.50))
  labels <- c("Public nursery archive\n2018\u20132024","Data curation","Within-environment\npercentile ranks","Cross-year evidence\nwithout panel completion","Candidate\nprioritization","High-pressure &\nzero-inflation audit","LOCAL CHECK &\ntemporal risk checks","Prospective validation\npanel (16+3)")
  sub <- c("24 phenotype files","duplicate 15HZAN removed;\nsynonym audit","structural absence\nretained","GID-linked recurrence","14 core GIDs\n(all 2NS-linked)","28 HP1 strata;\n2 supplements rescued","shared strata;\ntraining-tail filtering","VENTRIUP-LN2 PCR +\nmulti-site RCB trials")
  for(i in seq_along(boxes)) {
    b <- boxes[[i]]; polygon(c(b[1],b[3],b[3],b[1]),c(b[2],b[2],b[4],b[4]),col=cols[(i-1)%%5+1],border="#3F5145",lwd=1.2)
    text(mean(b[c(1,3)]),mean(b[c(2,4)])+.045,labels[i],font=2,cex=.62)
    text(mean(b[c(1,3)]),b[2]+.055,sub[i],cex=.50,col="#4D5559")
  }
  arrow <- function(x0,y0,x1,y1) arrows(x0,y0,x1,y1,length=.08,lwd=1.4,col="#3F5145")
  for(i in 1:4) arrow(boxes[[i]][3],.80,boxes[[i+1]][1],.80)
  segments(.90,.69,.90,.58,lwd=1.4,col="#3F5145"); segments(.90,.58,.23,.58,lwd=1.4,col="#3F5145"); arrow(.23,.58,.23,.50)
  arrow(.34,.375,.39,.375); arrow(.61,.375,.66,.375)
  text(.53,.625,"Retrospective evidence integration",cex=.72,col="#3F5145")
  text(.5,.10,"Scope: audited candidate prioritization for VENTRIUP-LN2 genotyping and replicated field trials",font=3,cex=.72,col="#8B5E3C")
}
png(paste0(out,".png"), width=5400,height=2850,res=600); draw(); dev.off()
