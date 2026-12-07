# STA426 project

## Group Members 
- Mateusz Starnawksi (GitHub: starnma1)
- Timo Payer (GitHub: tpayer-eng)

## Plan
- Task
  - Concept
    - Cell-type deconvolution of spot-level spatial transcriptomics data;
    - each spot contains an aggregated transcriptomic profile (from all cells located within that spot) and spatial coordinates (though they can be selectively excluded, s. questions below).
    - a remotely fechted scRNA count matrix provides mappings between transcriptomic profiles and cell types. The two matrices (expression-spot, expression-cell_type mapping) will be subset to the overlapping genes.
    - These pieces of information are used to predict cell type proportions for each spot
    - The predicted spot-cell_type matrix (with values being proportions, rowsums=1) is compared to the simulated 'GT'-matrix thereof (s. data below) for computation of performance metrics
  - Questions: how robust are spatially aware deconvolution methods to
    - tissue complexity? By generating multiple synthetic spatial structures with varying amounts of cells, distributions of cells (and optionally similarity of cell types), the performance of the methods on deconvolution of - for example - healthy vs cancer-like tissue can be assessed
    - missing spatial structure? Random shuffling of spatial coordinates. Results differing strongly from those obtained by spatially-meaningful structure deconvolution imply importance of spatial information for spot-level cell proportion prediction.
    - an incomplete reference? Leave-one-out approach by removing one cell type's expression from the reference (i.e. cell_type - transcriptomic_profile mapping). Again, noticeably worsened results indicate sensitivity to data availability while (mostly) unaltered performance proves robustness


- Data
    - real-world scRNA dataset containing expression profiles for cell types (mapping between transcriptomic profiles and cell types, which is required for inference of cell type proportions). if required for varying complexity: two such datasets (one comprising cells in simple tissue, e.g. healthy skin, and one comprising cells in complex tissue, e.g. cancer)
    - ground truth: we simulate spatial data from the annotated scRNA-seq dataset(s). this provides us with more control and the ability to specifically adress our questions (s. above)
      - for each cell type
        - define abundance (that's the main knob which gives us control over the tissue structure and where we 'synthesize the GT')
        - define spatial distribution
          - for each cell
            - sample coordinates (from the above defined spatial distribution)
            - sample transcriptomic profile (drawing one from all expression vectors of this cell type, with replacement)
            - store location (x,y), expression, cell_type
      - for each spot
        - identify cells inside spot
        - GT proportions = abundance for each cell-type / total cell abundance 
        - spot expression = sum of cell's expression profiles
        - location = spot center
    - the scRNA-seq dataset is split, e.g. by donor, such that the methods never see the exact cells in the spots (one part is used for building the spots, the other as reference)



- Methods
  - SPADE (spatial deconvolution for domain specific cell-type estimation, not DE): https://doi.org/10.1038/s42003-024-06172-y
  - CARD: https://doi.org/10.1038/s41587-022-01273-7
          
- Outline
    - introduction to biological question/s
    - presentation of datasets
    - introduction of methods
    - implementation of methods
    - benchmarking of methods
    - biological interpretations



## Timeline
- until 09.12
  - [ ] timo
    - Restructure project
    - Optionally refine GT
    - Define GT design
  - [ ] mati
    - summarize both methods
    - comparing contrast (table)
- 09.12
  - [ ] clear outline of quarto document
  - [ ] plan methodology section
  - [ ] 
- until 17.12 
  - [ ] mati
    - pipelines
  - [ ] timo
    - GTs (all designs)
- 17.12
  - [ ] plan results section
  - [ ] split work
- christmas break
  - [ ] introduction
  - [ ] discussion
  - --> split according to comfortable feeling
- 28.12 
  - [ ] first final draft version

- 01.01
  - HAND IN
