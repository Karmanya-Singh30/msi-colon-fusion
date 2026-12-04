# References and data sources

Bibliographic details are from memory and not re-checked against the publishers; verify before submission.

- Kather JN et al., Deep learning can predict microsatellite instability directly from histology in gastrointestinal cancer, Nature Medicine (2019). Literature context only; AUROC value quoted from PLAN.md, unverified.
- Bilal M et al., IDaRS (iterative draw-and-rank sampling) for MSI/mutation prediction from histology, Lancet Digital Health. Literature context only; value quoted from PLAN.md, unverified.
- Ilse M, Tomczak J, Welling M, Attention-based deep multiple instance learning, ICML (2018). ABMIL.
- Filiot A et al., Scaling self-supervised learning for histopathology with masked image modeling (Phikon), medRxiv. Model: `owkin/phikon`, Hugging Face licence "other", terms not read.
- He K et al., Deep residual learning for image recognition, CVPR (2016). ResNet-50; weights `timm/resnet50.a1_in1k` (timm, Apache-2.0).
- Macenko M et al., A method for normalizing histology slides for quantitative analysis, ISBI (2009).
- Sundararajan M, Taly A, Yan Q, Axiomatic attribution for deep networks, ICML (2017). Integrated gradients.
- Adebayo J et al., Sanity checks for saliency maps, NeurIPS (2018). Model-randomisation test.
- The Cancer Genome Atlas Research Network (colorectal cancer, TCGA-COAD/READ). Data via cBioPortal study `coadread_tcga_pan_can_atlas_2018`; Cerami E et al. 2012 and Gao J et al. 2013 describe cBioPortal.

Data sources
- Zenodo record 3832231 (H&E tiles, MSI-H vs non-MSI-H), CC BY 4.0.
- cBioPortal datahub and public API, study `coadread_tcga_pan_can_atlas_2018`.
- `timm/resnet50.a1_in1k` and `owkin/phikon` on Hugging Face.
