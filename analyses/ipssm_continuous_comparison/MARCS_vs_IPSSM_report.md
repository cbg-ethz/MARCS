# MARCS contro IPSS-M: sopravvivenza globale

Analisi del 25 novembre 2026. Classi MARCS congelate; nessun nuovo clustering.

## Disegno

- Endpoint: overall survival (OS), follow-up in anni; Cox con gestione Efron dei tempi coincidenti.
- Popolazione primaria: MDS WHO 2022 ricostruite nel master della versione corrente, etichette WHO22s che iniziano con MDS-. Escluse MDS/MPN e AML.
- IWG-PM: 1.944 MDS WHO 2022, 33 senza IPSS-M continuo; analizzabili 1.911. Kewan: 1.104 MDS WHO 2022, tutte analizzabili. Pooled: 3.015 pazienti e 1.321 decessi.
- Identici pazienti per i tre aggiustamenti e per i modelli MARCS, IPSS-M e MARCS + IPSS-M. Non si richiedono Hb, piastrine o leucociti per questa analisi.
- Analisi principale: età, IPSS-M continuo e blasti come termini lineari, per continuità con le analisi precedenti del contributo oltre IPSS-M. Sesso come fattore binario.
- Sensibilità: spline naturali con 3 gradi di libertà per età e IPSS-M, come nel motore dei confronti tra tassonomie; blasti ancora continui lineari.
- Classi con meno di 20 pazienti o meno di 5 decessi accorpate, senza eliminare pazienti. Mappa fissata prima del bootstrap, uguale nei modelli.
- 500 bootstrap appaiati, con rifit dei modelli di sopravvivenza e correzione per ottimismo del C-index e delle differenze. IC 95% percentile traslati dello stesso ottimismo, come nelle analisi precedenti. Basi delle spline fissate nella popolazione originale.
- Nei dati aggregati i ricampionamenti mantengono la numerosità di ciascuna coorte. Sensibilità con hazard di base stratificato per coorte e C calcolato su confronti entro coorte.
- I likelihood-ratio test riguardano modelli annidati: aggiunta di MARCS a IPSS-M o viceversa. Non sono test del confronto non annidato MARCS versus IPSS-M.

## Risultati primari

| Coorte | Aggiustamento | n / decessi | C MARCS | C IPSS-M | ΔC MARCS − IPSS-M [IC 95%] | ΔC aggiungendo MARCS [IC 95%] | P LRT aggiunta MARCS |
|---|---|---:|---:|---:|---|---|---:|
| IWG-PM | Età | 1911 / 936 | 0.692 | 0.757 | -0.066 [-0.080; -0.052] | +0.000 [-0.001; +0.003] | 0.108 |
| IWG-PM | Età + sesso | 1911 / 936 | 0.692 | 0.757 | -0.066 [-0.080; -0.051] | +0.000 [-0.001; +0.004] | 0.069 |
| IWG-PM | Età + sesso + blasti | 1911 / 936 | 0.701 | 0.759 | -0.058 [-0.071; -0.043] | +0.000 [-0.001; +0.004] | 0.030 |
| Kewan | Età | 1104 / 385 | 0.705 | 0.731 | -0.025 [-0.046; -0.002] | +0.007 [+0.000; +0.020] | 1.2e-06 |
| Kewan | Età + sesso | 1104 / 385 | 0.708 | 0.734 | -0.026 [-0.049; -0.001] | +0.007 [+0.000; +0.020] | 4.6e-07 |
| Kewan | Età + sesso + blasti | 1104 / 385 | 0.712 | 0.740 | -0.028 [-0.049; -0.003] | +0.004 [-0.002; +0.016] | 1.1e-06 |
| Pooled | Età | 3015 / 1321 | 0.700 | 0.752 | -0.052 [-0.063; -0.039] | +0.002 [-0.000; +0.005] | 2.8e-04 |
| Pooled | Età + sesso | 3015 / 1321 | 0.702 | 0.753 | -0.051 [-0.061; -0.039] | +0.002 [+0.000; +0.005] | 9.2e-05 |
| Pooled | Età + sesso + blasti | 3015 / 1321 | 0.707 | 0.755 | -0.048 [-0.058; -0.036] | +0.001 [-0.000; +0.005] | 4.8e-04 |

Un ΔC negativo nel confronto diretto favorisce IPSS-M. Il ΔC di aggiunta confronta MARCS + IPSS-M con IPSS-M; entrambi includono gli stessi covariati clinici.

IPSS-M mantiene un C-index maggiore di MARCS in tutte le nove combinazioni principali di coorte e aggiustamento; gli IC 95% delle differenze dirette restano sotto zero. Il contributo incrementale di MARCS è minimo in IWG-PM e nel pooled. In Kewan, l’aggiunta di MARCS produce ΔC +0,0067 con età e +0,0075 con età e sesso; includendo anche i blasti il guadagno scende a +0,0042 (IC 95% −0,0016 a +0,0159).

Nel pooled con età, sesso e blasti, MARCS aggiunge ΔC +0,0014 (IC 95% −0,0002 a +0,0048). Stratificando l’hazard di base per coorte, il guadagno è +0,0008 (−0,0008 a +0,0038). Le spline per età e IPSS-M confermano la direzione del confronto e il limitato guadagno nel pooled.

## Sensibilità con hazard di base stratificato per coorte

| Coorte | Aggiustamento | n / decessi | C MARCS | C IPSS-M | ΔC MARCS − IPSS-M [IC 95%] | ΔC aggiungendo MARCS [IC 95%] | P LRT aggiunta MARCS |
|---|---|---:|---:|---:|---|---|---:|
| Pooled, stratificato per coorte | Età | 3015 / 1321 | 0.694 | 0.753 | -0.059 [-0.070; -0.046] | +0.001 [-0.001; +0.004] | 4.2e-04 |
| Pooled, stratificato per coorte | Età + sesso | 3015 / 1321 | 0.695 | 0.753 | -0.058 [-0.070; -0.045] | +0.001 [-0.001; +0.004] | 1.2e-04 |
| Pooled, stratificato per coorte | Età + sesso + blasti | 3015 / 1321 | 0.704 | 0.756 | -0.052 [-0.062; -0.041] | +0.001 [-0.001; +0.004] | 3.8e-04 |

## Sensibilità con spline per età e IPSS-M

| Coorte | Aggiustamento | n / decessi | C MARCS | C IPSS-M | ΔC MARCS − IPSS-M [IC 95%] | ΔC aggiungendo MARCS [IC 95%] | P LRT aggiunta MARCS |
|---|---|---:|---:|---:|---|---|---:|
| IWG-PM | Età | 1911 / 936 | 0.691 | 0.758 | -0.067 [-0.082; -0.053] | -0.000 [-0.001; +0.004] | 0.077 |
| Kewan | Età | 1104 / 385 | 0.703 | 0.730 | -0.027 [-0.050; -0.002] | +0.007 [+0.001; +0.018] | 9.2e-07 |
| Pooled | Età | 3015 / 1321 | 0.701 | 0.753 | -0.052 [-0.062; -0.040] | +0.002 [+0.000; +0.006] | 1.7e-05 |
| Pooled, stratificato per coorte | Età | 3015 / 1321 | 0.694 | 0.753 | -0.059 [-0.071; -0.047] | +0.001 [-0.001; +0.004] | 4.7e-05 |
| IWG-PM | Età + sesso | 1911 / 936 | 0.692 | 0.759 | -0.067 [-0.080; -0.053] | +0.000 [-0.001; +0.004] | 0.044 |
| Kewan | Età + sesso | 1104 / 385 | 0.708 | 0.736 | -0.027 [-0.048; -0.005] | +0.008 [+0.002; +0.019] | 2.6e-07 |
| Pooled | Età + sesso | 3015 / 1321 | 0.701 | 0.753 | -0.052 [-0.064; -0.040] | +0.003 [+0.001; +0.006] | 2.9e-06 |
| Pooled, stratificato per coorte | Età + sesso | 3015 / 1321 | 0.695 | 0.754 | -0.059 [-0.070; -0.046] | +0.001 [-0.000; +0.005] | 8.6e-06 |
| IWG-PM | Età + sesso + blasti | 1911 / 936 | 0.703 | 0.760 | -0.057 [-0.068; -0.043] | +0.000 [-0.001; +0.004] | 0.037 |
| Kewan | Età + sesso + blasti | 1104 / 385 | 0.709 | 0.739 | -0.030 [-0.050; -0.008] | +0.005 [-0.001; +0.016] | 7.5e-07 |
| Pooled | Età + sesso + blasti | 3015 / 1321 | 0.708 | 0.757 | -0.048 [-0.058; -0.038] | +0.002 [+0.000; +0.005] | 3.5e-05 |
| Pooled, stratificato per coorte | Età + sesso + blasti | 3015 / 1321 | 0.704 | 0.756 | -0.052 [-0.062; -0.041] | +0.001 [-0.001; +0.004] | 5.4e-05 |

## Sensibilità usando il precedente flag IPSS-M

Il flag in_ipssm_2902 seleziona 2.902 pazienti: 2.203 assegnati alla coorte Bernard/IWG-PM e 699 a Kewan. Il sottogruppo storico in_ipssm_2201 ne seleziona 2.201: due pazienti aggiuntivi della coorte IPSS-M non rientrano nella specifica combinazione di fonti del sottogruppo 2.201. Non sono stati riassegnati arbitrariamente.

Il set storico non coincide con MDS WHO 2022: comprende neoplasie MDS/MPN e non include 405 MDS WHO 2022 della coorte Kewan, escluse dal vecchio flag is_AML_flag. Queste 405 hanno punteggio IPSS-M disponibile. La discrepanza è documentata in population_audit.csv; il confronto principale usa la diagnosi ricostruita corrente.

| Coorte | Aggiustamento | n / decessi | C MARCS | C IPSS-M | ΔC MARCS − IPSS-M [IC 95%] | ΔC aggiungendo MARCS [IC 95%] | P LRT aggiunta MARCS |
|---|---|---:|---:|---:|---|---|---:|
| IWG-PM | Età | 2203 / 1061 | 0.693 | 0.757 | -0.064 [-0.078; -0.052] | +0.000 [-0.001; +0.004] | 0.027 |
| Kewan | Età | 699 / 231 | 0.726 | 0.747 | -0.021 [-0.042; +0.004] | +0.004 [-0.004; +0.018] | 0.002 |
| Pooled | Età | 2902 / 1292 | 0.701 | 0.756 | -0.055 [-0.066; -0.043] | +0.001 [-0.001; +0.004] | 0.002 |
| Pooled, stratificato per coorte | Età | 2902 / 1292 | 0.694 | 0.756 | -0.062 [-0.074; -0.049] | +0.001 [-0.001; +0.004] | 0.001 |
| IWG-PM | Età + sesso | 2203 / 1061 | 0.694 | 0.757 | -0.064 [-0.076; -0.050] | +0.001 [-0.001; +0.004] | 0.012 |
| Kewan | Età + sesso | 699 / 231 | 0.730 | 0.749 | -0.019 [-0.043; +0.002] | +0.005 [-0.004; +0.018] | 0.002 |
| Pooled | Età + sesso | 2902 / 1292 | 0.703 | 0.756 | -0.053 [-0.065; -0.042] | +0.001 [-0.000; +0.005] | 6.2e-04 |
| Pooled, stratificato per coorte | Età + sesso | 2902 / 1292 | 0.697 | 0.757 | -0.060 [-0.073; -0.048] | +0.001 [-0.001; +0.005] | 3.2e-04 |
| IWG-PM | Età + sesso + blasti | 2203 / 1061 | 0.702 | 0.759 | -0.057 [-0.070; -0.044] | +0.001 [-0.001; +0.004] | 0.013 |
| Kewan | Età + sesso + blasti | 699 / 231 | 0.733 | 0.753 | -0.020 [-0.044; +0.000] | +0.002 [-0.006; +0.014] | 0.002 |
| Pooled | Età + sesso + blasti | 2902 / 1292 | 0.709 | 0.759 | -0.050 [-0.060; -0.039] | +0.001 [-0.001; +0.004] | 0.003 |
| Pooled, stratificato per coorte | Età + sesso + blasti | 2902 / 1292 | 0.704 | 0.759 | -0.055 [-0.066; -0.043] | +0.001 [-0.001; +0.004] | 0.001 |

## Interpretazione e limiti

- Il confronto diretto misura la discriminazione dei modelli di sopravvivenza basati sulle classi o sul punteggio, con gli stessi covariati. Non misura la validità biologica delle classi.
- L’aggiunta di informazione va valutata separatamente: un modello può essere inferiore da solo e comunque aggiungere qualcosa al punteggio.
- I P LRT descrivono associazione condizionale. Un P piccolo con ΔC minimo non equivale a un miglioramento prognostico clinicamente rilevante.
- Gli IC sono descrittivi ed esplorativi; nessun margine di equivalenza e nessuna correzione per la molteplicità delle specifiche esplorate.
- Le coorti hanno contribuito alla scoperta MARCS; IWG-PM ha anche contribuito allo sviluppo IPSS-M. La correzione bootstrap riguarda i modelli Cox con classi congelate, non l’intero processo di clustering o di sviluppo del punteggio.
- Nella coorte esterna di 492 MDS sono disponibili categorie IPSS-M, non il punteggio continuo: non è stata aggregata impropriamente ai confronti continui.
- L’analisi non valuta beneficio terapeutico, trasformazione in AML separata dalla morte, calibrazione o capacità decisionale clinica.

## Riproducibilità

Input: nov15/code/data/curated/master_v3.csv; checksum e versioni dei pacchetti in logs/session_info.txt. Nessun input o risultato precedente è stato sovrascritto.

Esecuzione dalla radice del progetto:

```sh
Rscript ipssm_continuous_comparison/code/compare_marcs_ipssm.R --B=500 --cores=4
Rscript ipssm_continuous_comparison/code/build_report.R
```

I risultati completi includono C apparente e corretto, IC, differenze appaiate, confronto nella direzione inversa, AIC, LRT, mappe di accorpamento e checkpoint bootstrap. Il pacchetto distribuibile non include dati individuali.
