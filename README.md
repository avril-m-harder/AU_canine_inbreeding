# AU_canine_inbreeding

#### Example code and scripts for analyses included in the manuscript:  
*Genome-based inbreeding defines an upper threshold to preserve complex trait performance: a comparison with pedigree-based estimates.* Avril M. Harder, Abbigail L. Lanier, Lori H. Handley, Yue Zhang, Pamela S. Haney, Paul Waggoner, Megan Robb, Abby Horton, Lori Beth Boston, Jeremy Schmutz, Jane Grimwood, John T. Lovell, Xu Wang

* 01_sample_read_processing.sh = Example code for processing single samples from read alignment through variant calling
* 02_genetic_dataset_processing.sh = Example code for merging variant calls across samples, filtering and thinning sites, identifying runs of homozygosity, and calculating heterozygosity
* 03_calculating_fROH.R = Calculating FROH from PLINK output
* 04_pedigree_calculations.R = Performing various pedigree-based calculations and building linear models included in manuscript
