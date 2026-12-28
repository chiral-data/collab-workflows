# collab-workflows

A collection of scientific computing workflows for drug discovery, molecular analysis, and proteomics research. Each workflow is a containerized, modular pipeline with visualization.

## Workflows

1. :checkered_flag:
2. :checkered_flag:
3. Virtual screening (by [Diego Lima](https://www.linkedin.com/in/diego-de-souza-lima-3113b8128/))
4. AutoDock Vina Virtual Screening by [Esraa Mohammedrida](https://www.linkedin.com/in/esraa-mohammedrida-60292b226/) and [Abdelrahman Mohamed Taha MAHMOUD](https://www.linkedin.com/in/abdelrahman-mohamed-taha-mahmoud/)
5. [QSAR Modeling Pipeline](#workflow-005--qsar-modeling-pipeline) - ML-based drug binding prediction based on [Divya Karade's QSAR model](https://github.com/charulagrl/QSAR) by [Divya Karade](https://www.linkedin.com/in/divya-karade)
6. :construction:
7. Protein pocket detection based on [Pocketeer](https://github.com/cch1999/pocketeer) from [Charlie Harris](https://www.linkedin.com/in/charlie-harris-388285156/) by Chiral Dev Team
8. Metabolomics data processing by [Abdelrahman Mohamed Taha MAHMOUD](https://www.linkedin.com/in/abdelrahman-mohamed-taha-mahmoud/)
9. [FEgrow](https://github.com/cole-group/FEgrow) An Open-Source Molecular Builder and Free Energy Preparation Workflow by [Koki Shinbara](https://www.linkedin.com/in/koki-shinbara-07244919a/) and Chiral Dev Team
10. Chiral #1 Online Challenge - Molecular Docking
11. [QSAR Modeling Pipeline](#workflow-011--qsar-modeling-pipeline) - ML-based drug binding prediction by [Abdelrahman Mohamed Taha MAHMOUD](https://www.linkedin.com/in/abdelrahman-mohamed-taha-mahmoud/)
12. [Boltz-2](https://github.com/jwohlwend/boltz) Structure Prediction by Chiral Dev Team
13. [BoltzGen](https://github.com/HannesStark/boltzgen) Binder Design by Chiral Dev Team
14. [ADMET-AI](https://github.com/swansonk14/admet_ai) Prediction Pipeline by [Allison Cheng](https://github.com/allisongcheng)
15. [mDeepFRI Protein Function Prediction](workflows/workflow-015/README.md) based on [Metagenomic-DeepFRI](https://github.com/bioinf-mcb/Metagenomic-DeepFRI) by [Allison Cheng](https://github.com/allisongcheng)
16. [DiffDock-PP Antibody-Antigen Docking Pipeline](workflows/workflow-016/README.md) by [Abdelrahman Mohamed Taha MAHMOUD](https://www.linkedin.com/in/abdelrahman-mohamed-taha-mahmoud/)
17. [LightDock Protein-Protein Docking](workflows/workflow-017/README.md) based on [LightDock](https://github.com/lightdock/lightdock) by [Allison Cheng](https://github.com/allisongcheng)
18. [Boltz-2 vs Chai-1 Structure Comparison](workflows/workflow-018/README.md) based on [Boltz-2](https://github.com/jwohlwend/boltz) and [Chai-1](https://github.com/chaidiscovery/chai-lab) by [Priyam Baruah](https://github.com/PriyamBaruah1199)
19. [Cyclic AMP Antimicrobial Peptide Design Pipeline](https://github.com/SauravKulkarni3999/cyclic-amp-design-pipeline) — DPO-aligned generative design with biophysics scoring and physics validation by [Saurav Kulkarni](https://www.linkedin.com/in/sauravkulkarni/)
20. [RNA-Seq Differential Expression Analysis](workflows/workflow-020/README.md) — featureCounts → DESeq2 → MA/Volcano/PCA plots by [Chelsea Uju Amajirionwu](https://github.com/ChelseaSeqs)
21. [MVRBind RNA Binding Site Prediction](https://github.com/rogerwq/mvrbind-workflow) — per-nucleotide RNA-small molecule binding site prediction using multi-view GCN by Chiral Dev Team
22. [RiNALMo RNA Secondary Structure Prediction](https://github.com/rogerwq/rinalmo-workflow) — secondary structure prediction using the 650M-param RiNALMo language model (bpRNA fine-tuned) by Chiral Dev Team
23. [AI-ADMET Property Prediction](https://github.com/AliGhiami/ai-admet-chiral-workflow) — 49 ADMET property predictions with DrugBank percentile scoring and MPO-ranked HTML report by [Ali Ghiami](https://github.com/AliGhiami)
24. [AI-Solubility Prediction](https://github.com/AliGhiami/ai-solubility-chiral-workflow) — organic solubility prediction using MIT fastsolv, ranking solvents by log(S) across temperatures for experimental candidate shortlisting by [Ali Ghiami](https://github.com/AliGhiami)
25. [Docking Comparison: AutoDock Vina vs GNINA](workflows/workflow-025/README.md) — side-by-side virtual screening comparison with redocking QC and HTML report by [Allison Cheng](https://github.com/allisongcheng)
26. [ColabFold Structure Prediction](workflows/workflow-026/README.md) — AlphaFold2-based 3D structure prediction via ColabFold with MSA from MMseqs2 by [johnandrian](https://github.com/johnandrian)
27. [qPCR Primer/Probe Design](workflows/workflow-027/README.md) — end-to-end qPCR primer/probe design and validation by [ajaypavan1004](https://github.com/ajaypavan1004)
28. Structure-to-Docking Prediction (Boltz-2 → P2Rank → Uni-Mol Docking V2) :construction:
29. Binder Design Pipeline (RFdiffusion → ProteinMPNN → PRODIGY) :construction:
30. [Polymer MD — Specific Modulus Prediction (PP/GAFF2/GROMACS) (Mock Run)](workflows/workflow-030/README.md) — all-atom MD pipeline predicting Young's modulus and specific modulus of neat or GF-filled polypropylene for EV lightweighting by Chiral Dev Team
31. [Barrier Films — Plastics That Protect Food (PET/LDPE/PP/EVOH/PA6, GAFF2/GROMACS) (Mock Run)](workflows/workflow-031/README.md) — all-atom MD pipeline computing O₂/H₂O diffusivity D (Einstein relation) and solubility S (test particle insertion), reporting permeability P = D × S for food-packaging barrier ranking by Chiral Dev Team
32. [Heat-Resistant Plastics — Tg / Thermal Stability MD (PPS/PA66/PBT/PEEK/PP, GAFF2/GROMACS) (Mock Run)](workflows/workflow-032/README.md) — all-atom MD pipeline estimating glass-transition temperature via a melt-quench cooling series, thermal expansion, and high-temperature dimensional stability for EV battery-case/separator resins, with a Mol* structure view, by Chiral Dev Team
33. [Protein Binder Design — De Novo NIM Pipeline](workflows/workflow-033/README.md) — RFdiffusion → ProteinMPNN → Boltz2 end-to-end binder design campaign with ipTM / pLDDT / sc-RMSD scoring and HTML report by Chiral Dev Team
34. [Polymer MD — Specific Modulus Prediction (PP/GAFF2/GROMACS)](workflows/workflow-034/README.md) — real-pipeline counterpart of #30: same GAFF2/GROMACS Young's-modulus/specific-modulus prediction, running the actual MD simulation instead of downloading pre-computed outputs, by Chiral Dev Team
35. [Barrier Films — Plastics That Protect Food (PET/LDPE/PP/EVOH/PA6, GAFF2/GROMACS)](workflows/workflow-035/README.md) — real-pipeline counterpart of #31: same O₂/H₂O diffusivity/solubility/permeability pipeline, running the actual MD simulation instead of downloading pre-computed outputs, by Chiral Dev Team
36. [Heat-Resistant Plastics — Tg / Thermal Stability MD (PPS/PA66/PBT/PEEK/PP, GAFF2/GROMACS)](workflows/workflow-036/README.md) — real-pipeline counterpart of #32: same melt-quench Tg/thermal-stability pipeline, running the actual MD simulation instead of downloading pre-computed outputs, by Chiral Dev Team
37. [RFD4-Proteina De Novo Design](workflows/workflow-037/README.md) — generative protein design (binders, motif scaffolds, monomers, binder redesign) with [RFD4-Proteina](https://huggingface.co/nvidia/RFD4-Proteina), condition-spec validated on CPU before GPU generation by [johnandrian](https://github.com/johnandrian) :construction:
38. [BioEmu2 Equilibrium Ensemble Emulation](workflows/workflow-038/README.md) — conformational ensemble emulation with [BioEmu2](https://github.com/microsoft/bioemu2): equilibrium ensembles, folded-structure prediction and time-lagged propagation from a sequence, structure or RCSB accession, with RMSF/cluster analysis and an animating 3D report by [johnandrian](https://github.com/johnandrian)
40. [Binder Design Validation](workflows/workflow-040/README.md) — refolds workflow-037's designed sequences with [ColabFold](https://github.com/sokrypton/ColabFold), which never saw the design, and filters them on self-consistency (sc-RMSD, pLDDT); optional interface scoring reports ipTM and PAE-interaction without gating on them by [johnandrian](https://github.com/johnandrian) :construction:
41. [Display Campaign Repertoire Analysis](workflows/workflow-041/README.md) — turns FASTQ from each round of an antibody display selection into a ranked shortlist of clones to express, with a target-versus-control specificity contrast, [abstar](https://github.com/brineylab/abstar) annotation against OGRDB germlines or germline-free CDR3 extraction for short amplicons and species abstar has no database for, and a panel exported in workflow-039's format by [johnandrian](https://github.com/johnandrian) :construction:
