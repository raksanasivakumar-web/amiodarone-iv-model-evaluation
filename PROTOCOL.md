# Protocol (written before the final run)

**Title:** Do two published population models of intravenous amiodarone agree on whether the labelled infusion keeps ICU patients in the 1.0–2.5 mg/L window?

**Question.** Published PK models disagree. Does the answer to "is the labelled IV regimen adequate?" depend on which model is used?

**Models.** Korth-Bradley 1996 (2-compartment, 245 patients with VT/VF) and Vadiei 1997 (4-compartment, 93 healthy and medically stable adults, single 5 mg/kg dose). Parameters taken from the papers; nothing is refitted.

**Step 1 – external evaluation.** Simulate each model against (a) the Korth-Bradley trial arms (C24 and AUC0-24 ranges from Table II) and (b) Watt 1986 (8 patients, 175 mg/h for 2 h then 50 mg/h; mean 0.5, 2, 5, 48 h). Report which model reproduces which data set.

**Step 2 – labelled regimen.** 150 mg over 10 min, 1 mg/min for 6 h, 0.5 mg/min for 18 h, in 4000 virtual adults (weight N(78, 17) kg, truncated 40–200). The same patients receive every regimen.

**Outcomes (fixed in advance).** Time in 1.0–2.5 mg/L from hour 1 to 24; % of patients ever below 1.0; % below 1.0 after the step-down (6–24 h); % ever above 2.5; % in range at 24 h; results by weight band.

**Comparators (exploratory).** Step-down delayed to 12 h; Watt two-step regimen. Sensitivity: window 0.5–2.5 mg/L.

**Assumptions to state.** (1) The 1.0–2.5 mg/L window comes from chronic oral therapy; no IV concentration–response is established (Korth-Bradley found none). (2) Korth-Bradley between-patient variances (1.52, 0.37, 0.37, 0.44) are treated as squared CVs with lognormal draws. (3) No residual error, no tubing adsorption, no covariates beyond weight. (4) Simulation only; not a dosing recommendation.

**Seed:** 2026. Software: R, tidyverse.
