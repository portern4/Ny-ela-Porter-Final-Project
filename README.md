README

Overview 

This project analyzes BRCA1 and TP53 protein sequences across five species (Human, Mouse, C. elegans, Chicken, and Naked mole-rat) to compare sequence lengths, molecular weights, phylogenetic relationships, and pairwise evolutionary distances, testing whether both tumor suppressors show coupled rates of evolutionary divergence. 

 Needed Input Files 

  Place both UniProt FASTA sequence files in the same working directory as the scripts before running the code: 

     BRCA1.fasta.txt 
     TP53.fasta.txt 

Dependencies  

  Python 

     Install the required packages before running the Python summary script: 
     biopython (Bio.SeqIO, Bio.SeqUtils) 
     pandas 
  Bash 

    pip install biopython pandas 

  R 

   Install the required before running the R phylogenetic and statistical analysis script: 

    BiocManager 
    
    Biostrings 
    
    msa 
    
    ape 
    
    phangorn 
    
    pheatmap 
