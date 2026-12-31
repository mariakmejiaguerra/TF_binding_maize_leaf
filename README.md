# README #
This repository includes data and code to generate the figures
for the paper "[Decoding the regulatory architecture of the maize leaf](https://pubmed.ncbi.nlm.nih.gov/33037196/)"

The R_notebook folder includes text in line with main and supplementary
figures and the Data folder includes supplementary tables

### Systems view of gene regulation in the maize leaf ###

![picture](notebooks/reports/png_files/Figure1A_cartoon.png)

### Summary ###
Integration of 104 ChIP-seq experiments highlights TF binding redundancy and modularity as key properties of the regulatory network

### Abstract ###
* Transcription factors (TF) mediate the information flow from genotype to phenotype, yet cost effective in-vivo profiling of TF-DNA binding remained prohibitive. With a new scalable ChIP-seq approach, we annotated the regulatory landscape of the maize genome with binding data from 104 leaf expressed TFs   
* TF binding regions co-localized with open chromatin regions, with 70% of TF binding within 2.5kb of genes, but distal binding over 20kb was frequently observed
* Consistent with functional relevance, binding sites showed enrichment for GWAS-hits, cis-expression QTLs, and sequence conservation   
* Furthermore, the regulatory network shows a “scale-free” topology and modularity larger than random graphs, as typical “real world” networks  
* Finally, machine learning analyses found; redundancy in sequence recognition within families, often similar to Arabidopsis TF motifs, and TF binding co-localization as a key predictive feature of TF binding specificity  
* The TF-DNA regions and models derived from maize provide a detailed view of how monocot and plant leaves are regulated

### Who do I talk to? ###
* Maria Katherine Mejia-Guerra (mm2842@cornell.edu)

Copy from this repository in BitBucket 

### Repository layout

```
code/                       analysis code brought over from the Bitbucket repository
  visualize_predictions.py  plots for the TF binding predictions
  tfids.tsv                 the 104 TF identifiers used throughout
  test.fasta                small input example
  README_analyses_original.md   the original notes that came with this code
notebooks/reports/          the R notebooks that produce Figures 1 to 4 of the paper
notebooks/exploratory/      Jupyter notebooks: variant enrichment, k-mer importance
                            scores and the occlusion scores behind Figure 4B
docker/                     the RStudio image these notebooks were run in
data/                       where the data goes (not tracked, see below)
```

### Data

The data is **not** in this repository: `data/.gitignore` excludes everything in that
folder. The notebooks read it through variables defined in their first chunk or cell, so
nothing needs to be edited to run them somewhere else:

| variable | default | holds |
| --- | --- | --- |
| `TF_BINDING_DATA` | `data/` | tables and `.RData` files read by the figures |
| `TF_BINDING_MODELS` | `data/bok_models/` | the pickled bag-of-k-mers models |
| `TF_BINDING_SEQUENCES` | `data/trimmed_length_sequences/` | the FASTA sequences for the occlusion analysis |
| `TF_BINDING_OUTPUT` | `output/` | where the notebooks write figures |

The paths used to be absolute (`/Users/mm2842/...`, including files kept in Box), which is
why none of the notebooks ran anywhere else.

### Licence

The `LICENSE` file is an MIT licence naming Breeding Insight, inherited from the template
this repository was created from. It does not reflect the authorship of this work and needs
to be settled before publishing.
