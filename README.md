# Gut-microbiota-and-martial-arts-training-in-children
Analysis notebooks of MSc thesis on gut microbiota

**Study design**

Full length 16S rRNA (V1-V9) Oxford Nanopore sequencing of stool samples from 30 healthy participants:

**Group	Description	n**
  BC Control group physical education only: 	**12** |
  BSL	Physical education + less than 1 year of Taekwondo: 	**9** |
  BSM	Physical education + more than 2 years of Taekwondo: 	**9**

**Workflow**
**Processing:** NanoASV and PRONAME (QIIME 2 v2025.7), SILVA 138.2 reference
**Diversity:** alpha diversity, Bray-Curtis, UniFrac, PERMANOVA
**Taxonomy:** relative abundance, Firmicutes/Bacteroidetes ratio, Venn diagrams, clustering
**Networks:** Spearman co-occurrence networks (NetworkX)
**Function:** PICRUSt2 (KO, EC, CAZy), KEGG REST API, ggpicrust2 (R)

**Requirements:**
Python (pandas, NumPy, scikit-bio, seaborn, matplotlib, matplotlib-venn, NetworkX, requests, Jupyter); R (ggpicrust2, tidyverse, ggtext)

**Data:**
Sequences are deposited in the NCBI Sequence Read Archive under BioProject PRJNA1195688. Raw sequence files and participant metadata are not included in this repository.
