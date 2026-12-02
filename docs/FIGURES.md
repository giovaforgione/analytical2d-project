# Guida a figure e tabelle (`figures/`, `results/`)

Una riga per file, descritta così com'è oggi nella repo: non è stato rigenerato niente.
Gli script si lanciano dalla radice del progetto:

- **P1** = `python scripts/make_phase1_results.py`
- **P1b-k** = `python scripts/make_phase1b_results.py k` (task k = 1…4)

**Verdetti:**
- **REPORT**: entra nell'informe. Sono 4 in tutto.
- **BACKUP**: resta nella repo; i numeri si possono citare nel testo.
- **ELIMINABILE**: duplicato o intermedio.

Caso di riferimento: Test 13 a t* = 1042 s (fine carica), piano medio z = L/2. Simboli:
- **Modello A**: parete a temperatura imposta T_w = T(R,t*) di Julia.
- **Modello B**: parete con coefficiente di scambio U verso il bagno a T∞ = 282.5 K (Bi_r = 3.9, Bi_L = 30).
- **q**: sorgente di calore a t*.
- **q_net**: q meno l'accumulo [ρc]·dT̄/dt.

## In sintesi: i 4 candidati REPORT

| # | File | Ruolo nell'informe |
|---|---|---|
| 1 | `figures/fig1_midplane_profile_vs_julia.pdf` | Profilo T(r) analitico vs Julia |
| 2 | `figures/fig2_LD_sensitivity.pdf` | ΔT_max e T̄ vs L/D |
| 3 | `figures/fig7_pseudo_steady_error_vs_LD.pdf` | Errore pseudo-stazionario vs L/D (Check 2) |
| 4 | `results/verification_series_vs_fd.csv` | Tabella di verifica serie vs FD e bilancio di energia |

## Figure (`figures/`)

Ogni figura esiste in due formati: `.pdf` (vettoriale, per LaTeX) e `.png` (anteprima).

| File | Script | Domanda a cui risponde | Cosa si legge (assi, curve) | Verdetto |
|---|---|---|---|---|
| `fig1_midplane_profile_vs_julia.pdf` | P1 | Il modello analitico riproduce il profilo di temperatura calcolato da Julia? | x: raggio r (mm); y: T(r, L/2) (K). Nero spesso: Julia. Blu: modello A con q (continua) e con q_net (tratteggiata). Arancio: modello B con q e con q_net. Al centro, Julia 306.45 K; A 307.78 K (+8 % sul salto centro-parete), A con q_net 307.22 K (+4.7 %), B 309.60 K. | **REPORT** |
| `fig1_midplane_profile_vs_julia.png` | P1 | Come sopra. | Copia raster del PDF. | ELIMINABILE |
| `fig2_LD_sensitivity.pdf` | P1 | Da quale L/D in giù i fondi del serbatoio raffreddano abbastanza da contare (effetto 2D)? | x: L/D (log, 0.25–10); y: ΔT_2D/ΔT_1D (rapporto con il cilindro infinito). Blu: modello A; arancio: modello B. Continua con cerchi: picco ΔT_max; tratteggiata con quadrati: media di volume T̄. Linea verticale: Test 13 (L/D = 3.85). Picco al 98 % già a L/D = 2, 80 % a L/D = 1, 41 % a L/D = 0.5 (modello A). | **REPORT** |
| `fig2_LD_sensitivity.png` | P1 | Come sopra. | Copia raster del PDF. | ELIMINABILE |
| `fig3_biot_sensitivity.pdf` | P1 | Quanto cambia la temperatura massima se la parete laterale o i fondi raffreddano meglio o peggio? | Due pannelli (L/D = 1 e 3.85). x: Bi_r (log, l'ultimo punto è ∞); y: T_max (K), modello B. Una curva per ogni Bi_L (0…∞, dal chiaro allo scuro). Linea verticale: Bi_r = 3.9 del Test 13. | BACKUP |
| `fig3_biot_sensitivity.png` | P1 | Come sopra. | Copia raster del PDF. | ELIMINABILE |
| `fig5_maps_LD.pdf` | P1 | Che forma ha il campo di temperatura 2D dentro il letto? | Due mappe a colori (L/D = 1 e 3.85), modello B. x: z (mm); y: r (mm); colore: T (K), con isoterme bianche ogni 4 K. Nel titolo il T_max di ciascuna. | BACKUP |
| `fig5_maps_LD.png` | P1 | Come sopra. | Copia raster del PDF. | ELIMINABILE |
| `fig6_transient_vs_julia.pdf` | P1b-2 | Il solutore transitorio, nel caso 1D (fondi adiabatici), segue l'evoluzione nel tempo di Julia? | x: t (s), 0–1042; y: T (K). Nero: Julia; arancio: transitorio senza H3 (continua) e con H3 (tratteggiata). Coppia di curve in alto: T(0,t); in basso: T(R,t). A t* il transitorio è 3.5 K sopra Julia al centro e 1.9 K alla parete (Julia ha l'inerzia dell'acciaio). | BACKUP |
| `fig6_transient_vs_julia.png` | P1b-2 | Come sopra. | Copia raster del PDF (usata dal notebook). | ELIMINABILE |
| `fig7_pseudo_steady_error_vs_LD.pdf` | P1b-2 | Quanto si sbaglia usando la soluzione stazionaria con le sorgenti di t* al posto del calcolo transitorio (ipotesi H1)? | Sinistra: x: t (s); y: T(0,L/2) (K), modello A transitorio per L/D = 0.5, 1, 3.85 (blu chiaro → scuro); i pallini a t* sono la soluzione pseudo-stazionaria. Destra: x: L/D (0.5, 1, 3.85); y: errore relativo su ΔT centro-parete (%). Blu: modello A; arancio: modello B. Continua: con q (A da +2.8 a +3.6 %, B da −1.2 a −4.7 %); tratteggiata: con q_net (entro ±1.3 %). | **REPORT** |
| `fig7_pseudo_steady_error_vs_LD.png` | P1b-2 | Come sopra. | Copia raster del PDF (usata dal notebook). | ELIMINABILE |
| `fig9_truck_scale_design.pdf` | P1b-4 | Un serbatoio unico da camion (0.1–0.5 m³) può restare sotto 20–40 K di riscaldamento? | Due pannelli (V = 0.1 e 0.5 m³). x: L/D (0.5–6); y: ΔT_max pseudo-stazionario sopra il bagno (K, log). Colori: U = 35.8 / 200 / 500 W/(m²K); continua: t_ch = 1042 s; tratteggiata: 900 s. Linee orizzontali: 20 K, 40 K e il limite adiabatico di 54 K. Tutte le curve sono a 160–1500 K, cioè sopra il limite adiabatico: qui l'ipotesi pseudo-stazionaria non vale. Esempio indicativo. | BACKUP |
| `fig9_truck_scale_design.png` | P1b-4 | Come sopra. | Copia raster del PDF (usata dal notebook). | ELIMINABILE |

(Non esistono fig4 e fig8: il risultato 4, sorgente variabile ΔH(n_a), è della fase 2; il risultato 8 è una tabella.)

## Tabelle (`results/`)

| File | Script | Domanda a cui risponde | Cosa si legge (colonne) | Verdetto |
|---|---|---|---|---|
| `verification_series_vs_fd.csv` | P1 | La serie analitica è corretta, cioè coincide con un solutore numerico indipendente e conserva l'energia? | Una riga per caso (A con L/D 1 e 3.85; B con L/D 0.5, 1, 3.85 e il Test 13). `rel_err_axis_mid`: scarto serie-FD al centro (≤ 6e-6); `max_err_over_max`: scarto massimo sul campo (≤ 0.018 %); `series_energy_rel_err`: bilancio della serie (A −0.10 % per troncamento, B < 1e-6); `fd_energy_rel_err`: bilancio FD (~1e-13). | **REPORT** |
| `series_convergence.csv` | P1 | Quanti termini della serie servono? | Θ al centro, alla parete e a ξ = 0.98 al crescere del numero di termini N (5…200), modelli A e B. | BACKUP |
| `midplane_profile_vs_julia.csv` | P1 | Dati della fig1. | r, ξ e T(r) di Julia, A, A con q_net, B, B con q_net, B 1D, sulla griglia radiale di Julia. | BACKUP |
| `midplane_summary_vs_julia.csv` | P1 | Di quanto sbaglia ogni variante rispetto a Julia, in numeri? | Per ogni caso: T al centro e alla parete, ΔT centro-parete, T media sul piano medio, errore al centro (K e relativo), errore massimo. | BACKUP |
| `julia_state_at_tstar.csv` | P1 | Quali ingressi prende il modello da Julia a t*? | Una riga: t*, T centro/parete/acciaio/media, P, dP/dt, n̄_a, dn̄_a/dt, ΔH̄, le sorgenti q_ads, q_comp, q_acc, q_inlet e i totali q e q_net. | BACKUP |
| `LD_sensitivity.csv` | P1 | Dati della fig2. | Per L/D da 0.25 a 10: Θ_max e Θ medio e i rapporti con il 1D per A e B, ΔT_max (K) di A, T_max e T̄ (K) di B. | BACKUP |
| `biot_sensitivity.csv` | P1 | Dati della fig3. | Per L/D, Bi_r, Bi_L: Θ_max, Θ medio, T_max e T̄ (K). | BACKUP |
| `map_T_LD1.00.csv` | P1 | Dati della mappa L/D = 1 della fig5. | Matrice T (righe z, colonne r), 241×81 punti, 360 kB. | ELIMINABILE |
| `map_T_LD3.85.csv` | P1 | Dati della mappa L/D = 3.85 della fig5. | Come sopra. | ELIMINABILE |
| `h3_accumulation_table.csv` | P1b-1 | Quanto si avvicina il modello a Julia aggiungendo l'entalpia del gas in ingresso (H3) e/o togliendo l'accumulo? | 8 righe: modello A/B × H3 sì/no × accumulo sì/no. T centro e parete, ΔT centro-parete, errore vs Julia. Migliore: A con entrambe le correzioni, 16.64 K vs 16.60 K (+0.3 %). | BACKUP |
| `h3_closed_form_check.csv` | P1b-1 | La serie con H3 coincide con la formula chiusa del cilindro infinito? | ΔT dalla formula chiusa (con T(R,t*) o con la T dell'acciaio) e da Julia: 17.14/17.15 K e 16.64/16.65 K. Lo stesso controllo è già in un test. | ELIMINABILE |
| `h3_series_vs_fd.csv` | P1b-1 | La serie con il termine H3 è corretta? | Come `verification_series_vs_fd.csv`, ma con Π = 0.61: scarti ≤ 0.02 %, bilanci come sopra. | BACKUP |
| `transient_vs_julia_timeseries.csv` | P1b-2 | Dati della fig6. | Ogni 10 s: T(0), T(R), T̄ e T dell'acciaio di Julia; q; T(0), T(R), T̄ del transitorio senza e con H3. | BACKUP |
| `transient_vs_julia_summary.csv` | P1b-2 | Di quanto si discosta il transitorio 1D da Julia, in numeri? | A t*: T(0), T(R), ΔT, T̄; errori a t* e massimi nel tempo; bilancio di energia (~0). Una riga per H3 no/sì e una per Julia. | BACKUP |
| `pseudo_steady_error_vs_LD.csv` | P1b-2 | Dati della fig7 (Check 2). | Per modello A/B e L/D 0.5, 1, 3.85: T(0), T(R), ΔT, T̄ e dT̄/dt del transitorio a t*; gli stessi valori pseudo-stazionari con q e con q_net; errori in K e relativi; bilancio di energia (~1e-15). | BACKUP |
| `transient_convergence.csv` | P1b-2 | Il transitorio è convergente in griglia e in passo temporale? | 3 griglie (25×50, 50×100, 100×200) e 4 passi (4, 2, 1, 0.5 s): T(0,L/2) a t*, differenza dal caso più fine (≤ 0.006 K), ordine osservato (2.0 in griglia). | BACKUP |
| `transient_LD_timeseries.csv` | P1b-2 | Storie temporali delle simulazioni del Check 2. | Ogni 10 s per modello A/B e L/D: T(0,L/2), T(R,L/2), T̄, T_max ed energie cumulate (generata, accumulata, uscita). Nessuna figura legge questo file. | ELIMINABILE |
| `computational_cost.csv` | P1b-3 | Quanto è più veloce il modello analitico rispetto ai solutori numerici e a Julia? | Metodo, risoluzione, tempo mediano (s). Serie circa 1–4 ms, FD stazionario circa 0.25 s, transitorio 2D circa 0.5 s, Julia 31.85 s (carica) e 60 s (ciclo). | BACKUP |
| `truck_design_curves.csv` | P1b-4 | Dati della fig9. | Per V, U, t_ch, L/D: R, L, Bi, ΔT_max 2D e 1D, numero di Fourier, limite adiabatico. | BACKUP |
| `truck_design_limits.csv` | P1b-4 | Che raggio serve per stare sotto 20 K o 40 K? | Per V, U, t_ch e limite: L/D minimo nel range (sempre vuoto), raggio massimo (3.6–6.9 cm), L/D necessario con un solo serbatoio, numero di tubi a L/D = 6. | BACKUP |

## Note sugli ELIMINABILE

Nessun file è stato cancellato. Prima di cancellarli:
- I `.png` di fig6, fig7 e fig9 sono mostrati dal notebook (`notebooks/results.ipynb`).
- `h3_closed_form_check.csv` è letto dal notebook.
- Tutti gli ELIMINABILE vengono riscritti dagli script a ogni esecuzione.

Per toglierli davvero bisogna quindi modificare anche gli script e il notebook, non solo cancellare i file.
