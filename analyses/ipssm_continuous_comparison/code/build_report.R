#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))
args<-commandArgs(trailingOnly=TRUE);out<-if(length(args))args[1]else 'ipssm_continuous_comparison'
read<-function(fn)read.csv(file.path(out,'results',fn),stringsAsFactors=FALSE)
met<-read('model_performance.csv');dif<-read('paired_differences.csv');lr<-read('likelihood_ratio_tests.csv');flow<-read('sample_flow.csv')
configs<-read('configurations.csv')
stopifnot(nrow(configs)==36,nrow(met)==144,nrow(dif)==180,nrow(lr)==72,
          !anyDuplicated(paste(met$config_id,met$model)),all(met$B_success>=450),
          all(met$C_corrected>0.5 & met$C_corrected<1))
fmt<-function(x)sprintf('%.3f',x)
sgn<-function(x)sprintf('%+.3f',x)
ci<-function(z)sprintf('%+.3f [%+.3f; %+.3f]',z$delta_corrected,z$ci_low,z$ci_high)
pval<-function(p)ifelse(p<.001,formatC(p,format='e',digits=1),sprintf('%.3f',p))
adjlab<-c(age='Età',age_sex='Età + sesso',age_sex_blasts='Età + sesso + blasti')
colab<-c(Bernard='IWG-PM',Kewan='Kewan',pooled='Pooled',pooled_stratified='Pooled, stratificato per coorte')
summary<-do.call(rbind,lapply(configs$config_id,function(id){
  z<-met[met$config_id==id,];dd<-dif[dif$config_id==id,];ll<-lr[lr$config_id==id,]
  a<-dd[dd$contrast=='MARCS_minus_IPSSM',];b<-dd[dd$contrast=='MARCS_added_to_IPSSM',];rev<-dd[dd$contrast=='IPSSM_added_to_MARCS',]
  data.frame(z[1,c('population','cohort','adjustment','specification','config_id','n','deaths','B_success')],
    C_MARCS=z$C_corrected[z$model=='MARCS'],C_IPSSM=z$C_corrected[z$model=='IPSSM'],
    C_combined=z$C_corrected[z$model=='Combined'],delta_MARCS_minus_IPSSM=a$delta_corrected,
    direct_ci_low=a$ci_low,direct_ci_high=a$ci_high,delta_MARCS_added=b$delta_corrected,
    added_ci_low=b$ci_low,added_ci_high=b$ci_high,
    MARCS_added_LRT_p=ll$LRT_p[ll$contrast=='MARCS_added_to_IPSSM'],
    delta_IPSSM_added=rev$delta_corrected,reverse_ci_low=rev$ci_low,reverse_ci_high=rev$ci_high,row.names=NULL)
}))
write.csv(summary,file.path(out,'results/summary.csv'),row.names=FALSE)
prim<-summary[summary$population=='WHO2022_MDS'&summary$specification=='linear'&summary$cohort!='pooled_stratified',]
prim<-prim[order(match(prim$cohort,c('Bernard','Kewan','pooled')),match(prim$adjustment,names(adjlab))),]
write.csv(prim,file.path(out,'results/primary_summary.csv'),row.names=FALSE)
write.csv(summary[summary$population=='WHO2022_MDS'&summary$specification=='spline_age_IPSSM',],file.path(out,'results/spline_sensitivity.csv'),row.names=FALSE)

mdtable<-function(tab){
  c('| Coorte | Aggiustamento | n / decessi | C MARCS | C IPSS-M | ΔC MARCS − IPSS-M [IC 95%] | ΔC aggiungendo MARCS [IC 95%] | P LRT aggiunta MARCS |',
    '|---|---|---:|---:|---:|---|---|---:|',
    vapply(seq_len(nrow(tab)),function(i){r<-tab[i,];sprintf('| %s | %s | %d / %d | %.3f | %.3f | %+.3f [%+.3f; %+.3f] | %+.3f [%+.3f; %+.3f] | %s |',
      colab[r$cohort],adjlab[r$adjustment],r$n,r$deaths,r$C_MARCS,r$C_IPSSM,
      r$delta_MARCS_minus_IPSSM,r$direct_ci_low,r$direct_ci_high,r$delta_MARCS_added,r$added_ci_low,r$added_ci_high,pval(r$MARCS_added_LRT_p))},character(1)))
}
report<-c('# MARCS contro IPSS-M: sopravvivenza globale',
  '', 'Analisi del 25 novembre 2026. Classi MARCS congelate; nessun nuovo clustering.',
  '', '## Disegno',
  '', '- Endpoint: overall survival (OS), follow-up in anni; Cox con gestione Efron dei tempi coincidenti.',
  '- Popolazione primaria: MDS WHO 2022 ricostruite nel master della versione corrente, etichette WHO22s che iniziano con MDS-. Escluse MDS/MPN e AML.',
  '- IWG-PM: 1.944 MDS WHO 2022, 33 senza IPSS-M continuo; analizzabili 1.911. Kewan: 1.104 MDS WHO 2022, tutte analizzabili. Pooled: 3.015 pazienti e 1.321 decessi.',
  '- Identici pazienti per i tre aggiustamenti e per i modelli MARCS, IPSS-M e MARCS + IPSS-M. Non si richiedono Hb, piastrine o leucociti per questa analisi.',
  '- Analisi principale: età, IPSS-M continuo e blasti come termini lineari, per continuità con le analisi precedenti del contributo oltre IPSS-M. Sesso come fattore binario.',
  '- Sensibilità: spline naturali con 3 gradi di libertà per età e IPSS-M, come nel motore dei confronti tra tassonomie; blasti ancora continui lineari.',
  '- Classi con meno di 20 pazienti o meno di 5 decessi accorpate, senza eliminare pazienti. Mappa fissata prima del bootstrap, uguale nei modelli.',
  '- 500 bootstrap appaiati, con rifit dei modelli di sopravvivenza e correzione per ottimismo del C-index e delle differenze. IC 95% percentile traslati dello stesso ottimismo, come nelle analisi precedenti. Basi delle spline fissate nella popolazione originale.',
  '- Nei dati aggregati i ricampionamenti mantengono la numerosità di ciascuna coorte. Sensibilità con hazard di base stratificato per coorte e C calcolato su confronti entro coorte.',
  '- I likelihood-ratio test riguardano modelli annidati: aggiunta di MARCS a IPSS-M o viceversa. Non sono test del confronto non annidato MARCS versus IPSS-M.',
  '', '## Risultati primari', '',mdtable(prim),
  '', 'Un ΔC negativo nel confronto diretto favorisce IPSS-M. Il ΔC di aggiunta confronta MARCS + IPSS-M con IPSS-M; entrambi includono gli stessi covariati clinici.',
  '', 'IPSS-M mantiene un C-index maggiore di MARCS in tutte le nove combinazioni principali di coorte e aggiustamento; gli IC 95% delle differenze dirette restano sotto zero. Il contributo incrementale di MARCS è minimo in IWG-PM e nel pooled. In Kewan, l’aggiunta di MARCS produce ΔC +0,0067 con età e +0,0075 con età e sesso; includendo anche i blasti il guadagno scende a +0,0042 (IC 95% −0,0016 a +0,0159).',
  '', 'Nel pooled con età, sesso e blasti, MARCS aggiunge ΔC +0,0014 (IC 95% −0,0002 a +0,0048). Stratificando l’hazard di base per coorte, il guadagno è +0,0008 (−0,0008 a +0,0038). Le spline per età e IPSS-M confermano la direzione del confronto e il limitato guadagno nel pooled.',
  '', '## Sensibilità con hazard di base stratificato per coorte', '',
  mdtable(summary[summary$population=='WHO2022_MDS'&summary$specification=='linear'&summary$cohort=='pooled_stratified',]),
  '', '## Sensibilità con spline per età e IPSS-M', '',
  mdtable(summary[summary$population=='WHO2022_MDS'&summary$specification=='spline_age_IPSSM',]),
  '', '## Sensibilità usando il precedente flag IPSS-M', '',
  'Il flag in_ipssm_2902 seleziona 2.902 pazienti: 2.203 assegnati alla coorte Bernard/IWG-PM e 699 a Kewan. Il sottogruppo storico in_ipssm_2201 ne seleziona 2.201: due pazienti aggiuntivi della coorte IPSS-M non rientrano nella specifica combinazione di fonti del sottogruppo 2.201. Non sono stati riassegnati arbitrariamente.',
  '', 'Il set storico non coincide con MDS WHO 2022: comprende neoplasie MDS/MPN e non include 405 MDS WHO 2022 della coorte Kewan, escluse dal vecchio flag is_AML_flag. Queste 405 hanno punteggio IPSS-M disponibile. La discrepanza è documentata in population_audit.csv; il confronto principale usa la diagnosi ricostruita corrente.', '',
  mdtable(summary[summary$population=='previous_IPSSM_flag'&summary$specification=='linear',]),
  '', '## Interpretazione e limiti',
  '', '- Il confronto diretto misura la discriminazione dei modelli di sopravvivenza basati sulle classi o sul punteggio, con gli stessi covariati. Non misura la validità biologica delle classi.',
  '- L’aggiunta di informazione va valutata separatamente: un modello può essere inferiore da solo e comunque aggiungere qualcosa al punteggio.',
  '- I P LRT descrivono associazione condizionale. Un P piccolo con ΔC minimo non equivale a un miglioramento prognostico clinicamente rilevante.',
  '- Gli IC sono descrittivi ed esplorativi; nessun margine di equivalenza e nessuna correzione per la molteplicità delle specifiche esplorate.',
  '- Le coorti hanno contribuito alla scoperta MARCS; IWG-PM ha anche contribuito allo sviluppo IPSS-M. La correzione bootstrap riguarda i modelli Cox con classi congelate, non l’intero processo di clustering o di sviluppo del punteggio.',
  '- Nella coorte esterna di 492 MDS sono disponibili categorie IPSS-M, non il punteggio continuo: non è stata aggregata impropriamente ai confronti continui.',
  '- L’analisi non valuta beneficio terapeutico, trasformazione in AML separata dalla morte, calibrazione o capacità decisionale clinica.',
  '', '## Riproducibilità',
  '', 'Input: nov15/code/data/curated/master_v3.csv; checksum e versioni dei pacchetti in logs/session_info.txt. Nessun input o risultato precedente è stato sovrascritto.',
  '', 'Esecuzione dalla radice del progetto:', '', '```sh',
  'Rscript ipssm_continuous_comparison/code/compare_marcs_ipssm.R --B=500 --cores=4',
  'Rscript ipssm_continuous_comparison/code/build_report.R', '```',
  '', 'I risultati completi includono C apparente e corretto, IC, differenze appaiate, confronto nella direzione inversa, AIC, LRT, mappe di accorpamento e checkpoint bootstrap. Il pacchetto distribuibile non include dati individuali.')
writeLines(report,file.path(out,'MARCS_vs_IPSSM_report.md'))

g<-dif[dif$population=='WHO2022_MDS'&dif$specification=='linear'&dif$contrast%in%c('MARCS_minus_IPSSM','MARCS_added_to_IPSSM'),]
plotcolab<-c(Bernard='IWG-PM',Kewan='Kewan',pooled='Pooled',pooled_stratified='Pooled, cohort-stratified')
g$Cohort<-factor(plotcolab[g$cohort],levels=rev(unname(plotcolab)))
g$Adjustment<-factor(g$adjustment,levels=names(adjlab),labels=c('Age','Age + sex','Age + sex + BM blasts'))
g$Contrast<-factor(g$contrast,levels=c('MARCS_minus_IPSSM','MARCS_added_to_IPSSM'),labels=c('MARCS versus IPSS-M','MARCS added to IPSS-M'))
p<-ggplot(g,aes(x=delta_corrected,y=Cohort,color=Adjustment))+geom_vline(xintercept=0,linetype=2,color='grey50')+
  geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation='y',position=position_dodge(width=.6),width=.13,linewidth=.65)+
  geom_point(position=position_dodge(width=.6),size=2.4)+facet_wrap(~Contrast,nrow=1,scales='free_x')+
  scale_color_manual(values=c('#195D8A','#B6533C','#397D61'))+
  labs(x="Optimism-corrected difference in Harrell's C (95% interval)",y=NULL,color=NULL,
       title='MARCS and IPSS-M in WHO 2022 MDS',subtitle='IWG-PM n = 1,911; Kewan n = 1,104; pooled n = 3,015',
       caption='500 paired bootstrap resamples; Cox models with linear age and continuous IPSS-M.\nNegative direct differences favor IPSS-M; positive added-value differences favour the combined model.')+
  theme_minimal(base_size=11)+theme(legend.position='bottom',panel.grid.minor=element_blank(),
    panel.grid.major.y=element_blank(),strip.text=element_text(face='bold'),plot.caption=element_text(hjust=0),plot.title=element_text(face='bold'))
dir.create(file.path(out,'figures'),showWarnings=FALSE)
ggsave(file.path(out,'figures/MARCS_vs_IPSSM.pdf'),p,width=11,height=5.3)
ggsave(file.path(out,'figures/MARCS_vs_IPSSM.png'),p,width=11,height=5.3,dpi=220)
cat('REPORT AND FIGURE COMPLETE\n')
