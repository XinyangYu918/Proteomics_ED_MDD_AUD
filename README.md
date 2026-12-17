# proteomics_ED_MDD_AUD

# Shared and distinct plasma proteomic signatures across eating disorders, depression and alcohol use disorder

This repository accompanies a plasma proteomics study of anorexia nervosa, bulimia nervosa, major depressive disorder and alcohol use disorder. 

We examined case-control protein associations in ESTRA and STRATIFY, sought external support in UK Biobank, and followed up the findings using PheWAS and sCCA in IMAGEN, bidirectional Mendelian randomisation and colocalisation. 
We also trained elastic-net classifiers, evaluated proteomic scores in participants outside model development, and assessed their contribution to multimodal models in IMAGEN.

| Analysis | Main scripts |
| --- | --- |
| Case–control PWAS | `estra_pwas.R`, `stratify_pwas.R` |
| PWAS with separate and joint adjustment for BMI and lifetime smoking | `pwas_bmi_smoking.R`, `pwas_matched_sensitivity.R` |
| GO enrichment, protein annotation and STRING networks | `go_enrichment.R`, `go_enrichment_by_direction.R`<br>`protein_annotation.R`, `plot_string_networks.R` |
| UK Biobank support and IMAGEN PheWAS | `ukb_support.R`, `imagen_phewas.R`<br>`phewas_health_items.R`, `phewas_fdr.R` |
| sCCA and bootstrap confidence intervals | `run_scca_missing_le20.R`, `bootstrap_fixed_outer_scores.R` |
| Forward and reverse Mendelian randomisation | `forward_mr.R`, `forward_mr_sensitivity.R`, `reverse_mr.R` |
| Colocalisation | `colocalisation.R` |
| Elastic-net case–control prediction and AUC | `an_classification.R`, `bn_classification.R`<br>`mdd_classification.R`, `aud_classification.R`, `classification_auc.R` |
| Classification sensitivity to BMI and lifetime smoking | `an_bmi_sensitivity.R`, `smoking_sensitivity.R`, `smoking_residualised.R` |
| Proteomic score evaluation in IMAGEN and STRATIFY | `proteomic_score_validation.R` |
| Structural brain scores | `brain_scores.R`, `bn_brain_scores.R`, `run_mdd_direct_full_sample.R` |
| Multimodal models in IMAGEN | `multimodal_analysis.R`, `bmi_pgs_sensitivity.R` |

## Analysis code

R scripts and their input requirements will be added here once the paper is submitted.
