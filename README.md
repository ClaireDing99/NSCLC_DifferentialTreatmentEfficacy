# NSCLC_DifferentialTreatmentEfficacy

R-based survival analysis of IMpower133 RNA-seq data using Cox models to explore gene-by-treatment interactions and differential atezolizumab benefit in ES-SCLC.

This project investigates whether gene expression levels are associated with differential overall survival benefit of atezolizumab in patients with extensive-stage small-cell lung cancer (ES-SCLC). It uses RNA sequencing and clinical data from 271 participants in the IMpower133 trial (NCT02763579), comparing atezolizumab plus carboplatin and etoposide with placebo plus carboplatin and etoposide.

The analysis evaluates approximately 29,000 genes using Cox proportional hazards models with gene-by-treatment interaction terms to assess whether treatment effects differ by gene expression levels. Selected genes are further examined using Kaplan–Meier survival curves and adjusted treatment hazard ratios, accounting for age, sex, baseline ECOG performance status, and brain and liver metastases.

Exploratory findings highlighted ZNF562 and PLA2G4F as candidate markers of differential treatment benefit. These findings require independent validation.

This work was presented at the Pittsburgh Regional Science & Engineering Fair and won the 3rd place award in Senior Division, Medicine/Health/Microbiology, and the Sponsor Award by American Statistical Association Pittsburgh Chapter.
