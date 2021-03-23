# InSilico Screening for SC2 guides

# Generate 4-neighbors 

For one SARS-CoV-2 (sc2) guide, we generate the **4-neighbors** (the set of all 20-mers with hamming distance not exceed 4), which equivalents to < 80% homology; and discover all the exact match for all the 4-neighbors against either a virus/bacteria/fungi database or metagenomics/metatranscriptomics NGS data.

```
snakemake --configfile=my_config.yml -p generate_neighbors
```

# Screening collections of genomes

## KrakenUniq
[KrakenUniq](https://github.com/fbreitwieser/krakenuniq) is a taxonomic classification method for shotgun metagenomics reads. Under the hood, it is an **exact k-mer matching** problem: matching millions of k-mers to a prebuilt k-mer database. To be specific, for a collection of genomes, KrakenUniq constructs a database that stores, with every k-mer in every genome, with the species identifier (taxonomy ID) for that k-mer. When a k-mer is found in two or more taxa, KrakenUniq stores the **lowest-common ancestor (LCA)** of those taxa with the k-mer. Database k-mers and their taxa are saved in a compressed lookup table that can be rapidly queried for exact matches to k-mers founds in the reads. Therefore, if the query k-mer is unique to one genome, then that genome would be assigned to that k-mer; when a k-mer is share between multiple genomes, then the LCA would be assigned to that k-mer. The LCA assignment is particularly valued to the specificity of the guide, e.g. only hits to sc2 genome but not sc1 genome.

## Prebuilt Databases

We built KrakenUniq databases for two collections of genomes:

(1) NCBI [Viral Neighbor Genomes](https://www.ncbi.nlm.nih.gov/genome/viruses/about/assemblies/)(viral-neighbors), includes 173779 viral genomes (downlaoded on 2020/06/07). 

- Two mislabeled taxonomy groups are removed before building the k-mer database: `Callithrix_jacchus-tax9483` and `Trichoderma_harzianum-tax5544`.

- The pre-built database `viral-neighbors-20200605-wo` is available at s3://czhao-bucket/2020-sc2-inSilicoSCR/dbs/viral-neighbors-20200605-wo.

(2) NCBI [RefSeq Complete Bacterial Genomes](https://www.ncbi.nlm.nih.gov/refseq/about/prokaryotes/), includes 17404 bacterial genomes (downloaded on 2020/06/07). 

- The pre-built database `refseq-bacteria-20200607` is available at s3://czhao-bucket/2020-sc2-inSilicoSCR/dbs/refseq-bacteria-20200607.

(3) Collections of **high priority pathogen organisms** `pathogen_taxids`: include 42522 genomes (4307296 sequences). 

  ```
  DBNAME="pathogen_strains_20200807"
  krakenuniq-download --db $DBNAME taxonomy
  
  cat pathogen_taxids  | xargs -IXX bash -c "krakenuniq-download --db pathogen_strains --threads 32 --dust genbank/bacteria/Any/species_taxid=XX"
  krakenuniq-download --db pathogen_strains_20200807 --threads 32 --dust genbank/fungi/Any/species_taxid=42068
  krakenuniq-download --db pathogen_strains_20200807 --threads 32 --dust genbank/fungi/Any/species_taxid=5476

  krakenuniq-build --db pathogen_strains_20200807 --kmer-len 20 --threads 32 --jellyfish-hash-size 6400M --taxids-for-genomes --taxids-for-sequences
  ```

- The pre-built database `pathogen_strains_20200807` is available at s3://czhao-bucket/2020-sc2-inSilicoSCR/dbs/pathogen_strains_20200807. 


# Screening DNA/RNA sequencing data

## HMP1

We used 94 (pass quality control) nasopharyngeal swab shotgun metagenomics sequencing data from [Human Microbiome Project 1](https://www.hmpdacc.org/HMASM/). We counted the canonical 20-mers for each R1 reads using [jellyfish (https://github.com/gmarcais/Jellyfish), and then query the 4-neighbors against the 20-mers tables for off-target screening.

- The generated jellyfish 20-mers table for each samples are available at: s3://microbiome-chunyu/2020-sc2-cas13/mNGS_data/hmp1

```
snakemake --configfile=my_config.yml -p --cores 64 _all_mreads_hmp
```

## MSSPE run1 

[MSSPE](https://www.nature.com/articles/s41564-019-0637-9) protocol was used to enrich sc2 viral sequences while simultaneously retaining the metagenomics sensitivity for other pathogens in the sample. The forward primer used by Biohub may be found [here](https://github.com/czbiohub/sc2-msspe-bioinfo/blob/master/data/SARS-COV-2_spikePrimers.fasta) and [here](https://github.com/czbiohub/sc2-msspe-bioinfo/blob/master/data/SARS-COV-2_spikePrimers.bed); and the reverse primers are the random hexamers primers come with the kit.  

So there are two types of reads in the sequencing file:

- **Amplified reads**: reads start with primer sequences (allow up to one mismatch).  In addition to the amplified sc2-reads in the sample, we also observed a significant amount of amplified reads starting with the forward primer on forward (R1) and reverse (R2) reads. When the forward sc2 primer is homologous to the reverse strand of "background" bacteria, the primer sequence would show up in the R2. And these "falsely" amplified non-sc2 pcr reads are due to off-targets hits of a few primers.
: amplified sc2 reads, and cross-contamination reads (other things in the sample that hit by the primer)

- **shotgun metatranscriptomic reads**: represent the microbial community and pathogen in the human respiratory tract.

### Bioinformatics Preprocessing

The raw `msspe reads` were "cleaned" in the following sequential order:

1) remove any reads that aligned to the host
2) trim Illumina adapters from 3' of the read: when the sequenced DNA insert is short, the adapter sequencing would be sequenced at the 3'; once identified the adapter sequences in the reads, anything following the adapters would be trimmed.
3) identify sc2-pcr-reads using ivar (used by Biohub), and non-sc2-pcr reads
4) separate `pcr reads` with `mngs reads` by identifying primer sequences in the reads. I didn't trim off the primer sequences from the reads for two reasons: (1) the off-targets DNA fragments share homology with part of the primer sequences, and that's why they got amplified. If we remove the primer sequences from the reads, then we would miss out the homologous relationship. (2) We want to filter out any guides that exactly match the primers that have falsely amplified non-sc2 reads. The non-sc2 pcr reads (short for pcr reads), and mngs reads are the input for the guide off-targets screening.

```
snakemake --configfile=my_config.yml -p --cores 64 _all_msspe_reads
```

## Query 4-neighbors against reads

The preprocessed sequencing data (142 Nasopharyngeal Swab samples, with 102: no virus; 40; other virus) and generated jellyfish 20-mers table for each samples are available at: s3://microbiome-chunyu/2020-sc2-cas13/mNGS_data/czb_msspe_run1

```
snakemake --configfile=my_config.yml -p --cores 64 _all_mreads_msspe
```
