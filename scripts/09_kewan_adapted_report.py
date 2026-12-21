#!/usr/bin/env python3
from pathlib import Path
import csv,shutil,hashlib,zipfile,json
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent if (ROOT.parent/'manuscript').exists() else ROOT
OUT=ROOT/'results/kewan_adapted'
def read(n):return list(csv.DictReader((OUT/(n+'.csv')).open()))
def table(rows,cols):
 return '| '+' | '.join(cols)+' |\n|'+'|'.join('---' for _ in cols)+'|\n'+'\n'.join('| '+' | '.join(str(r[c]) for c in cols)+' |' for r in rows)+'\n\n'
labels={'original_complete_hierarchy':'Gerarchia completa, senza ipotesi',
 'requested_only':'Modifiche richieste: MLL-PTD/MYC e TP53',
 'structural_omission':'+ Omissione di inv(3) e der(1;7) non riportate',
 'structural_U2AF1':'+ U2AF1 combinato, senza distinzione del codone',
 'structural_U2AF1_chr7':'+ Monosomia 7/del(7q) combinate con SETBP1',
 'gene_level_proxies':'+ Proxy IDH2 gene-level e TET2/SRSF2'}
cov=read('coverage');rows=[]
for p in labels:
 a=next(r for r in cov if r['profile']==p and r['population']=='all_Kewan')
 b=next(r for r in cov if r['profile']==p and r['population']=='WHO_v3_MDS')
 rows.append({'Scenario cumulativo':labels[p],'Kewan, n/1.357':a['n_assigned'],
              'WHO-MDS, n/1.104':b['n_assigned']})
metrics=read('OS_metrics');diffs=read('OS_differences');flows=read('OS_sample_flow')
modelrows=[]
for profile,pop in [(p,q)for p in ['requested_only','structural_omission']for q in ['frozen_MDS','WHO_v3_MDS']]:
 f=next(r for r in flows if r['profile']==profile and r['population']==pop)
 def val(model):return float(next(r['c_corrected'] for r in metrics if r['profile']==profile and r['population']==pop and r['model']==model))
 d=next(r for r in diffs if r['profile']==profile and r['population']==pop and r['contrast']=='MARCS_IPSSM minus taxonomy_IPSSM')
 modelrows.append({'Regole':'Richieste' if profile=='requested_only' else '+ Omissioni strutturali',
 'Popolazione':'Precedente (699)' if pop=='frozen_MDS' else 'WHO v3 (1.104)',
 'n / decessi':f['n']+' / '+f['deaths'],
 'C MARCS + IPSS-M':f"{val('MARCS_IPSSM'):.3f}",
 'C taxonomy adattata + IPSS-M':f"{val('taxonomy_IPSSM'):.3f}",
 'Differenza (IC95%)':f"{float(d['difference']):+.3f} ({float(d['lo']):+.3f} a {float(d['hi']):+.3f})"})
text='''# Kewan: gerarchia adattata e strategie per aumentare la numerosità

Analisi dell'11 novembre 2026. Risultati aggiuntivi, separati dal manoscritto già preparato.

## Risultato principale

Le modifiche richieste aumentano le assegnazioni univoche **condizionate alle nuove regole da 21 a 580 su 1.357 pazienti**. Aggiungendo l'omissione di inv(3) e der(1;7) non riportate si arriva a **956**. Il termine "univoche" si riferisce alle regole adattate; non certifica conformità alla gerarchia completa originale.

## Regole richieste effettivamente applicate

- **AML-like:** NPM1 oppure inv(3) oppure WT1 e FLT3 entrambi mutati. I termini MLL-PTD e MYC sono omessi; il requisito di almeno due eventi non viene abbassato a un solo WT1 o FLT3.
- **TP53-complex:** assegnazione basata sul cariotipo complesso, anche in assenza di una mutazione TP53, rispettando le precedenze di DDX41 e AML-like.
- **TP53 senza cariotipo complesso:** trattato come single-hit *presunto*. Sono 16 pazienti mutati senza cariotipo complesso. Non è una misurazione dello stato allelico e non costituisce una nuova diagnosi WHO/ICC.
- Tutte le altre informazioni mancanti restano ignote nel profilo richiesto. In particolare, l'assenza di dati su inv(3) continua a poter bloccare una classe successiva, anche TP53-complex.

## Recupero di pazienti con strategie cumulative

'''+table(rows,['Scenario cumulativo','Kewan, n/1.357','WHO-MDS, n/1.104'])+'''
Le prime modifiche sono state analizzate come richiesto. L'omissione delle due lesioni strutturali è una sensibilità distinta, con confronto OS separato. Gli ultimi tre scenari sono **stime di copertura sotto ipotesi alternative**: non sono stati scelti in base alle performance di sopravvivenza e non hanno sostituito le analisi principali.

**Valutazione delle strategie.** Combinare i due gruppi U2AF1 conserva la positività del gene senza inventare il codone, ma costituisce una classificazione più grossolana. Combinare monosomia 7 e del(7q) modifica il criterio della taxonomy e richiede un nome esplicito per il gruppo proxy. Assegnare ogni IDH2 alla categoria IDH e usare TET2/SRSF2 senza stato allelico o VAF produce il recupero maggiore, ma sostituisce due definizioni biologiche importanti: non chiamerei il gruppo risultante bi-TET2. Lo scenario quasi completo rimane pertanto una sensibilità con proxy, non una riproduzione della classificazione pubblicata. I 21 casi ancora irrisolti in quest'ultimo scenario hanno incertezza sui gruppi residuali; si possono conservare come residual-unresolved, senza attribuire loro una classe originale non osservata.

## Una seconda strada: correggere il perimetro del confronto MDS

Il confronto precedente usava 699 pazienti selezionati tramite il flag AML preesistente e la disponibilità delle categorie IPSS-M. Le annotazioni WHO v3 congelate identificano invece **1.104 MDS**. Tra questi, 405 erano esclusi dal flag AML precedente. Le variabili continue IPSS-M, età, sesso e sopravvivenza sono complete per tutti i 1.357 pazienti: la perdita non dipende da dati mancanti in queste variabili.

Ho quindi mantenuto il campione precedente e aggiunto una popolazione WHO-MDS ampliata, senza cambiare diagnosi o selezionare i pazienti in base agli esiti. Le annotazioni WHO v3 conservano le assunzioni già segnalate in rosso nella tabella S1, comprese le diagnosi TP53 presumptive; questa espansione richiede pertanto lo stesso controllo diagnostico degli autori. Un controllo alternativo basato su diagnosi sorgente MDS e blasti midollari <20% individua 1.109 pazienti; è riportato nei file di copertura, non è stato scelto come ulteriore modello prognostico.

## Confronto OS sullo stesso campione per ogni scenario

'''+table(modelrows,['Regole','Popolazione','n / decessi','C MARCS + IPSS-M','C taxonomy adattata + IPSS-M','Differenza (IC95%)'])+'''
Le C sono corrette per ottimismo. Ogni modello include IPSS-M continuo ed età con spline naturali a tre gradi di libertà, più sesso. Sono disponibili anche i modelli aggiustati per sola età/sesso, i likelihood-ratio test, le assegnazioni individuali e le mappe di pooling.

Tutti i quattro confronti utilizzano 500 resample bootstrap validi su 500. I gruppi con meno di 20 pazienti o 5 decessi sono accorpati solo per la stima; la mappa è fissata prima del bootstrap. Le differenze sono appaiate entro ogni scenario e gli intervalli percentile sono traslati per l'ottimismo medio. Gli intervalli sono condizionati alla partizione congelata, alle regole adattate, alla popolazione e al pooling fissato. I gradi di libertà effettivi non coincidono necessariamente con il numero di gruppi nominali.

I confronti con IPSS-M non identificano una differenza chiara tra MARCS e la gerarchia adattata. La mancanza di una differenza non dimostra equivalenza. Le metriche di scenari con pazienti diversi non devono essere confrontate per scegliere la regola più favorevole.

## Interpretazione per il manoscritto

La strategia più prudente per aumentare la numerosità è presentare una **ricostruzione adattata esplicita**, con le modifiche richieste, e una sensibilità che omette le lesioni strutturali non riportate. L'unificazione U2AF1 è una possibile ulteriore armonizzazione. Il proxy esteso TET2/IDH2 massimizza la copertura, ma si allontana maggiormente dalla taxonomy originale.

Il confronto completo IWG-PM rimane il riferimento principale per il messaggio sulla parsimonia di MARCS. Kewan fornisce una verifica condizionale di concordanza prognostica con una taxonomy adattata. Non è una validazione indipendente del fit MARCS, perché Kewan ha partecipato al training; per quella finalità occorrono le assegnazioni del refit senza Kewan. Non è disponibile un endpoint di trasformazione AML in questa coorte.

## Riproducibilità

Eseguire da code_github:

```sh
Rscript --vanilla tests/test_taxonomy_adapted.R
Rscript --vanilla scripts/06_kewan_adapted_coverage.R
Rscript --vanilla scripts/07_kewan_adapted_OS.R
Rscript --vanilla scripts/08_kewan_adapted_coverage_plot.R
python scripts/09_kewan_adapted_report.py
```

Codice in R/taxonomy_adapted.R; 12 controlli di precedenza, proxy e informazioni mancanti superati. Input originali, modelli MARCS e documenti del manoscritto non sono modificati da questa estensione. Le assegnazioni paziente per paziente conservano tutte le regole irrisolte e le ipotesi applicate. I dati sorgente sono quelli già inclusi nel pacchetto originale.
'''
report=BASE/'Kewan_taxonomy_adapted_report.md';report.write_text(text)
shutil.copy2(report,OUT/report.name)
archive=BASE/'Kewan_taxonomy_adapted_report_code_results.zip'
files=[ROOT/'R/taxonomy.R',ROOT/'R/taxonomy_adapted.R',ROOT/'tests/test_taxonomy_adapted.R',
 ROOT/'scripts/06_kewan_adapted_coverage.R',ROOT/'scripts/07_kewan_adapted_OS.R',
 ROOT/'scripts/08_kewan_adapted_coverage_plot.R',ROOT/'scripts/09_kewan_adapted_report.py']
files+=list(OUT.rglob('*'))
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(files):
  if p.is_file():z.write(p,p.relative_to(ROOT))
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(report);print('Code/results archive verified:',archive.stat().st_size,'bytes')
