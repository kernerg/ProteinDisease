# Shared construction for the environmental sensitivity. Never edit SourceData.
read_environment_settings<-function(path){e<-new.env();sys.source(path,e);s<-e$settings;source(s$shared_helpers,local=.GlobalEnv);load_backend(s);s}
environment_groups<-function(C) {
 list(smoking=grep('^SMOKING_STATUS',colnames(C),value=TRUE),
 alcohol=c(grep('^ALCOHOL_DRINKER_STATUS',colnames(C),value=TRUE),'ENV_alcohol_frequency'),
 activity='ENV_vigorous_days',deprivation='ENV_townsend',television='ENV_television_hours',
 napping='ENV_napping',sleeplessness='ENV_sleeplessness',wheat='ENV_wheat_avoidance',
 diet='ENV_diet_PC1',pollution='ENV_pollution')
}
environment_design<-function(C,E,definition) {
 pollution<-switch(definition,PM10='ENV_PM10_2010',PM25='ENV_PM25_2010',stop('Unknown pollution definition'))
 selected<-c(setdiff(colnames(E),c('ENV_PM10_2010','ENV_PM25_2010')),pollution)
 X<-E[,selected,drop=FALSE];colnames(X)[ncol(X)]<-'ENV_pollution'
 out<-cbind(C,X);stopifnot(qr(out)$rank==ncol(out),all(is.finite(out)));out
}
