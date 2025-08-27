> *The following script was submitted in part fullfilment of the requirements for the degree of Master of Science (Bioinformatics) at the University of Glasgow.*

## Description
Senescence is defined as “a state of indefinite growth arrest” causing irreversible loss of any potential for somatic cells to proliferative; this state is known to be induced by cellular stressors such as DNA damage or shortened telomeres among other causes (Casella et al., 2019; Correia-Melo et al., 2016). It is also known that mitochondria play an important role in the cell and in cellular senescence, likely via generating ROS-mediated molecular damage which can cause genomic damage and therefore induce a state of senescence (Correia-Melo et al., 2016).

The research question we are aiming to answer is regarding the transcriptome of the fibroblast when senescence occurs in proliferating cells. Investigating the upregulated and downregulated genes individually and the overall enriched pathways, in the transition from proliferating cell to senescent, chromosome segregation is shown to be downregulated and structural organization is shown to be upregulated. Biologically, this makes sense as the transition senescence would require slowing down cellular division to stop proliferation, and typically senescence is induced due to stress so increasing structure as the cells stopped moving to prevent any further damage is also necessary (Luna-Maldonado et al., 2021; Gorgoulis et al., 2019).

This study showed both similarities and differences in individual genes and in enriched pathways that are up and downregulated under different conditions, highlighting the changes the transcriptome undergoes when a cell goes through senescence and when that cell loses mitochondria. The implications of this change lie in cell cycle changes, upregulated to slow mitosis, and in cells involved in the immune system. Future work regarding the importance of mitochondria could be important in understanding diseases of the cell cycle such as cancer or aging. Additional exploration of the specific genes under each signature condition can also be done in the future to investigate the changes in regulation and expression between states.

# assessmentcode.R
Running the assessment script generates 
1. PCA 
2. MA plots comparing de tables 
3. volcano plots comparing de tables 
4. pathway analysis 
5. boxplots corresponding to the pathway and volcano
6. comparison of differential datasets
7. fold - v- fold plots 
8. venn diagrams of significant genes 
9. heatmap 
10. signature analysis 

## Structure 
The structure of the folder originally is as follows: 

```markdown
    Data_Exploration_In_R/
    ├── DE_Senes_MtD_vs_Prolif.csv
    ├── DE_Senes_MtD_vs_Senes.csv
    ├── DE_Senes_vs_Prolif.csv
    ├── EM.csv
    ├── Human_Background_GRCh38.p13.csv
    ├── sample_sheet.csv
    ├── assessmentcode.R
    ├── functions.R
    └── README.md
```

## References 
Casella, G. et al. (2019) “Transcriptome signature of cellular senescence,” Nucleic Acids Research, 47(14), pp. 7294–7305. Available at: https://doi.org/10.1093/nar/gkz555.

Correia-Melo, C. et al. (2016) “Mitochondria are required for pro-ageing features of the senescent phenotype,” The EMBO Journal, 35(7), pp. 724–742. Available at: https://doi.org/10.15252/embj.201592862.

Gorgoulis, V. et al. (2019) “Cellular Senescence: Defining a Path Forward,” Cell, 179(4), pp. 813–827. Available at: https://doi.org/10.1016/j.cell.2019.10.005.

Luna-Maldonado, F. et al. (2021) “Mitotic and DNA Damage Response Proteins: Maintaining the Genome Stability and Working for the Common Good,” Frontiers in Cell and Developmental Biology, 9. Available at: https://doi.org/10.3389/fcell.2021.700162.