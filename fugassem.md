<h1>Welcome to the FUGAsseM tutorial</h1>

**FUGAsseM** (**F**unction predictor of **U**ncharacterized **G**ene products by **Asse**ssing high-dimensional community data in **M**icrobiome) is a computational tool based on “guilt by association” to predict functions of novel gene products in the context of microbial communities. It uses machine learning methods to predict functions of microbial proteins by integrating multiple types of evidence such as gene co-expression patterns from metatranscriptomics (MTX), genomic context from metagenomic (MGX) assemblies, homology-based annotations, domain-domain interaction-based annotations, etc.


**For more information about the method and its associated publication, visit [our summary page](https://huttenhower.sph.harvard.edu/fugassem/) and read the [FUGAsseM User Manual](https://github.com/biobakery/fugassem/).** 

Support for FUGAsseM is available via [the FUGAsseM channel](https://forum.biobakery.org/c/Microbial-community-profiling/fugassem) of the bioBakery Support Forum.

---

<h2>Contents</h2>

<!-- TOC -->

- [1. Setup](#1-setup)
    - [1.1 Requirements](#11-requirements)
    - [1.2 Installation](#12-installation)
- [2. FUGAsseM utility: preparing FUGAsseM inputs](#2-fugassem-utility-preparing-fugassem-inputs)
    - [2.1 Preparing stratified MTX-based abundance input](#21-preparing-stratified-mtx-based-abundance-input)
    	- [2.1.1 Input files for preparing MTX abundance](#211-input-files-preparing-MTX-abundance)
		- [2.1.2 Demo run of preparing MTX abundance](#212-demo-run-of-preparing-MTX-abundance) 
		- [2.1.3 Output files of preparing MTX abundance](#213-output-files-of-preparing-MTX-abundance)
    - [2.2 Preparing evidence input](#22-preparing-evidence-input)
    	- [2.2.1 Input files for preparing evidence](#input-files-preparing-evidence)
		- [2.2.2 Demo run of preparing evidence](#demo-run-of-preparing-evidence) 
		- [2.2.3 Output files of preparing evidence](#output-files-of-preparing-evidence)

- [3. Predicting functions using FUGAsseM](#3-predicting-functions-using-fugassem)
    - [3.1 FUGAsseM input files](#31-fugassem-input-files)
    - [3.2 Running FUGAsseM](#32-running-fugassem)
    - [3.3 FUGAsseM outputs](#33-fugassem-outputs)
    	- [3.3.1 Integrated prediction](#331-integrated-prediction)
    	- [3.3.2 Individual prediction](#332-individual-prediction)
    	- [3.3.3 Intermediate output](#333-intermediate-output)
- [4. Predicting functions using FUGAsseM with advanced setting](#4-predicting-functions-using-fugassem-with-advanced-setting)
    - [4.1 Run FUGAsseM with union informative GO terms](#41-run-fugassem-with-union-informative-GO-terms)
    - [4.2 Run FUGAsseM with universal informative GO terms](#42-run-fugassem-with-universal-informative-GO-terms)
    - [4.3 Run FUGAsseM with taxon-specific informative GO terms](#43-run-fugassem-with-taxon-specific-informative-GO-terms)
    - [4.4 Run FUGAsseM with selecting taxa](#44-run-fugassem-with-selecting-bugs)
<!-- /TOC -->

-----



## 1. Setup

### 1.1 Requirements

1. [Python](https://www.python.org/) (version >= 3.7, requiring numpy, pandas
multiprocessing, sklearn, matplotlib, scipy, goatools, statistics, typing python packages; *tested 3.7*)
2. [AnADAMA2](https://huttenhower.sph.harvard.edu/anadama2) (version >= 0.8.0; *tested 0.8.0*)


				
### 1.2 Installation

**Note: If you are using a bioBakery machine image (e.g. in Google Cloud) you do not need to install FUGAsseM because the tool and its dependencies are already installed.**

You only need to do **any one** of the following options to install the FUGAsseM package. 	

**Option 1: Installing with conda**

* `$ conda install -c biobakery fugassem`

**Option 2: Installing with pip**

* `$ pip install fugassem`
* If you do not have write permissions to `/usr/lib/`, then add the option --user to the install command. This will install the python package into subdirectories of `~/.local/`. Please note when using the --user install option on some platforms, you might need to add `~/.local/bin/` to your $PATH as it might not be included by default. You will know if it needs to be added if you see the following message `fugassem: command not found` when trying to run FUGAsseM after installing with the --user option.



## 2. FUGAsseM utility: preparing FUGAsseM inputs

### 2.1 Preparing stratified MTX-based abundance input
FUGAsseM uses co-expression patterns to predict protein function. It includes a utility called `fugassem_generate_stratified_mtx_input` to prepare the required MTX abundance input file. Protein family abundances are normalized within each taxon. Alternatively, users can also obtain this type of input using other tools such as [HUMAnN](https://github.com/biobakery/humann). See more guidance on the [manual page](https://github.com/biobakery/fugassem).
 

#### 2.1.1 Inputs for preparing MTX abundance file

Five inputs are required including (1) QC'ed shotgun sequencing MTX file, (2) MGX-assembled, non-redundant gene catalogs, (3) nucleotide sequences of the representative genes in the catalogs, (4) protein family level clusters of representative genes, and  (5) taxonomy of the protein families. This tutorial will use demo input files distributed with the FUGAsseM installation under the `examples/raw_input/` directory. These demo files were generated using the HMP2 MGX and MTX data. If you installed with `pip` or `conda` and do not have these handy, you can obtain copies by right-clicking these links and selecting "save link as":

* QC'ed shotgun sequencing MTX files (fastq, fastq.gz, fasta, or fasta.gz format):
	- [sample1.R1.fastq.gz](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/sample1.R1.fastq.gz)
	- [sample1.R2.fastq.gz](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/sample1.R2.fastq.gz)
	- [sample2.R1.fastq.gz](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/sample2.R1.fastq.gz)
	- [sample2.R2.fastq.gz](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/sample2.R2.fastq.gz)
* Non-redundant gene catalogs(extended-fasta format): [demo_genecatalogs.clstr](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_genecatalogs.clstr)
* Nucleotide sequences of representatives in non-redundant gene catalogs (fasta format): [demo_genecatalogs.centroid.fna](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_genecatalogs.centroid.fna)
* Protein family level clusters of non-redundant gene catalogs (extended-fasta format): [demo_proteinfamilies.clstr](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_proteinfamilies.clstr)
* Taxonomy file of protein families (tsv format): [demo\_proteinfamilies\_annotation.taxonomy.tsv](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_proteinfamilies_annotation.taxonomy.tsv)


#### 2.1.2 Demo run of preparing MTX abundance
This utility (1) maps MTX shotgun reads against MGX-assembled gene catalogs, (2) sums up the quantified abundance of gene catalogs to the level of protein families, and (3) normalizes the protein-family-based MTX abundance within each taxon. The output of this utility is the input for FUGAsseM's function prediction algorithm.

If you installed from conda / pip, download them here and save them to `fugassem/examples/raw_input` directory. If you installed from source, copy them from the fugassem source package to `fugassem/examples/raw_input`. 

In the VM, navigate to the correct directory with:
```
cd ~/Tutorials/fugassem/examples/
```

Use the input files from `fugassem/examples/raw_input` to run the command:

```
fugassem_generate_stratified_mtx_input --taxon-level Species --gene-catalog raw_input/demo_genecatalogs.clstr --gene-catalog-seq raw_input/demo_genecatalogs.centroid.fna --protein-family raw_input/demo_proteinfamilies.clstr --family-taxonomy raw_input/demo_proteinfamilies_annotation.taxonomy.tsv --basename demo --input raw_input --output my_output/fugassem_input_prep
```

On the terminal, you will notice tasks being initiated and completed.

```
(Jul 27 17:47:18) [ 0/10 -   0.00%] **Ready    ** Task  0: fugassem_gene_abundance_indexRef
(Jul 27 17:47:18) [ 0/10 -   0.00%] **Started  ** Task  0: fugassem_gene_abundance_indexRef
(Jul 27 17:47:19) [ 1/10 -  10.00%] **Completed** Task  0: fugassem_gene_abundance_indexRef
...
```

**Note:**

* Required assembled gene catalogs and protein families can be generated by [MetaWIBELE](https://github.com/biobakery/metawibele).
* See the section on parallelization options to optimize the workflow run based on your computing resources. 
* The preprocessing workflow will run with the default settings for all subtasks. You can change the command line parameters to customize your settings for the preprocessing workflow. 
	* For example, if your samples have a different file type extension or different paired-end labels you can modify the default settings when running the assembly task using the command line parameters `--extension` and `--extension-paired`. Using the text that follows after `$SAMPLE` in the input file name specify: `--extension-paired "$R1_suffix,$R2_suffix"`, `--extension "$fastq_suffix"`
* To write the log and err files in the working directory, add `>prep_fugassem_mtx_input.log 2>prep_fugassem_mtx_input.err` after the command above.


#### 2.1.3 Output files

**Main output files**

The main output is a TSV file `my_output/fugassem_input_prep/demo.proteinfamilies.nrm.tsv` containing MTX abundances of protein families normalized within a taxon:

The pre-generated output file can be directly downloaded here [demo.proteinfamilies.nrm.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo.proteinfamilies.nrm.tsv) and is also stored in the `example_output` folder in the VM.

To view this file, enter:
```
less my_output/fugassem_input_prep/demo.proteinfamilies.nrm.tsv		
```
which yields:

```
ID	sample1	sample2
Cluster_100569|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	26585.4	5199.89
Cluster_1022788|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	19218.2
Cluster_1022791|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	18934.2
Cluster_1022793|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	5432.9
...
```

### 2.2 Preparing evidence input
FUGAsseM provides another utility to prepare evidence input files based on the outputs of [MetaWIBELE](https://github.com/biobakery/metawibele) and homology-based annotation that are used by FUGAsseM for function prediction. The inputs for this utility include the annotation file of MetaWIBELE, assembly (contig) information file, homology information, etc. This utility generates evidence files such as raw GO annotations, domain-based annotation evidence, and assembly-based annotation evidence.
 

#### 2.2.1 Input files for preparing evidence

This tutorial will use demo input files (generated from the HMP2 data) distributed with the FUGAsseM installation under the `examples/raw_input/` directory. If you installed with `pip` or `conda` and don't have these handy, you can obtain copies by right-clicking these links and selecting "save link as":

* MetaWIBELE's annotation file (TSV format): [demo_proteinfamilies_annotation.tsv](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_proteinfamilies_annotation.tsv)
* Protein family level clusters of non-redundant gene catalogs (extended-fasta format): [demo_proteinfamilies.clstr](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_proteinfamilies.clstr)
* Source assembled contigs of assembled genes (TSV format): [demo_gene_info.tsv](https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_gene_info.tsv)
* UniRef50-like clusters of protein families (TSV format): [demo_map_proteinfamilies.ident50.tsv] (https://github.com/biobakery/fugassem/raw/master/examples/raw_input/demo_map_proteinfamilies.ident50.tsv) 

#### 2.2.2 Demo run of preparing evidence
If you installed from conda / pip, download them here and save them to `fugassem/examples/raw_input` directory. If you installed from source, copy them from the fugassem source package to `fugassem/examples/raw_input`. 

Use the input files from `fugassem/examples/raw_input` to run the command:

```
fugassem_generate_annotation_input --clust-file raw_input/demo_proteinfamilies.clstr --contig --gene-info raw_input/demo_gene_info.tsv --homology --homology-ann raw_input/demo_map_proteinfamilies.ident50.tsv --basename demo_proteinfamilies --input raw_input/demo_proteinfamilies_annotation.tsv --output my_output/fugassem_input_prep 
```

On the terminal, you will notice tasks being initiated and completed.

```
(Jul 27 17:47:59) [0/5 -   0.00%] **Ready    ** Task 5: fugassem_prepare_annotation
(Jul 27 17:47:59) [0/5 -   0.00%] **Started  ** Task 5: fugassem_prepare_annotation
(Jul 27 17:48:01) [1/5 -  20.00%] **Completed** Task 5: fugassem_prepare_annotation
...

```

**Note:**

* The input directory must contain annotations of protein families generated by [MetaWIBELE](https://github.com/biobakery/metawibele).
* See the section on parallelization options to optimize the workflow run based on your computing resources. 
* The preprocessing workflow will run with the default settings for all subtasks. You can change the command line parameters to customize your settings for the preprocessing workflow.
* To write the log and err files in the working directory, add `>prep_fugassem_ann_input.log 2>prep_fugassem_ann_input.err` after the command above.


#### 2.2.3 Output files of preparing evidence

**Main output files**
	
The following are the main output files of preparing evidence utility that is followed the same used for FUGAsseM:
	
```
my_output/fugassem_input_prep/demo_proteinfamilies.GO.simple.tsv
my_output/fugassem_input_prep/demo_proteinfamilies.pfam.simple.tsv
my_output/fugassem_input_prep/demo_proteinfamilies.DDI.simple.tsv
my_output/fugassem_input_prep/demo_proteinfamilies.contig.simple.tsv
my_output/fugassem_input_prep/demo_proteinfamilies.GO.homology.tsv
```

The pre-generated demo files can be directly downloaded here and are also stored in the `example_output` folder in the VM:

- [demo\_proteinfamilies.GO.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo_proteinfamilies.GO.simple.tsv)
- [demo\_proteinfamilies.pfam.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo_proteinfamilies.pfam.simple.tsv)
- [demo\_proteinfamilies.DDI.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo_proteinfamilies.DDI.simple.tsv)
- [demo\_proteinfamilies.contig.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo_proteinfamilies.contig.simple.tsv)
- [demo\_proteinfamilies.GO.homology.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_input_prep/demo_proteinfamilies.GO.homology.tsv)


##### **1. demo\_proteinfamilies.GO.simple.tsv**

To view this file, enter:
```
less my_output/fugassem_input_prep/demo_proteinfamilies.GO.simple.tsv		
```
which yields:
			
```
Cluster_100559  GO:0009058
Cluster_100559  GO:0016788
Cluster_1008935 GO:0005985
Cluster_1008935 GO:0005737
...
```
		
* This file provides gene ontology (GO) i.e. functional annotations of each protein family that are used for training models (TSV format).
		

##### **2. demo\_proteinfamilies.pfam.simple.tsv**

To view this file, enter:
```
less my_output/fugassem_input_prep/demo_proteinfamilies.pfam.simple.tsv		
```
which yields:
	
```
Cluster_100559  PF00501
Cluster_100559  PF00550
Cluster_100559  PF00668
Cluster_100559  PF00975
...
```
	
* This file provides the Pfam annotations of protein families that will be used to build co-Pfam networks as one type of matrix evidence (TSV format). 
	

##### **3. demo\_proteinfamilies.DDI.simple.tsv**

To view this file, enter:
```
less my_output/fugassem_input_prep/demo_proteinfamilies.DDI.simple.tsv		
```
which yields:
```
Cluster_100559  PF00501:PF00109
Cluster_100559  PF00501:PF00975
Cluster_100559  PF00501:PF02801
Cluster_100559  PF00668:PF00109
...
```
	
* This file provides the domain-domain interaction annotations of protein families that will be used to build DDI network as one type of matrix evidence (TSV format). 


##### **4. demo\_proteinfamilies.contig.simple.tsv**

To view this file, enter:
```
less my_output/fugassem_input_prep/demo_proteinfamilies.contig.simple.tsv		
```
which yields:

```
Cluster_7792    CSM7KORG_contig_k105_16193
Cluster_10199   CSM79HI7_contig_k105_24044
Cluster_10250   HSM7J4MW_contig_k105_17216
Cluster_12531   CSM79HI7_contig_k105_3486
...
```
	
* This file provides the contig annotations of protein families that will be used to build co-contig networks as one type of matrix evidence (TSV format). 


##### **5. demo\_proteinfamilies.GO.homology.tsv**

To view this file, enter:
```
less -S my_output/fugassem_input_prep/demo_proteinfamilies.GO.homology.tsv		
```
which yields:


```
ID      GO:0000155__seqSimilarity       GO:0000166__seqSimilarity       GO:0000271__seqSimilarity       GO:0003674__seqSimilarity
Cluster_100559  0       1.0     0       1.0     0       0       0       1.0     0       0       0       0       0       0
Cluster_100569  0       0       0       0       0       0       0       0       0       0       0       0       0       0
Cluster_1008935 0       0       0       1.0     0       0       0       1.0     0       1.0     1.0     0       0       0
Cluster_101048  0       1.0     1.0     1.0     0       0       0       1.0     1.0     0       0       0       0       0
...
```
	
* This file provides information GO annotations of protein families based on homology (Uniref50) between protein families and raw GO annotations that will be used as one type of vector evidence (TSV format).



----

* **Both reference-based and assembly-based approaches allow us to profile metatranscriptomic samples. What might be some pros/cons of those approaches in real data? Which circumstance is better to use the assembly-based approach than the reference-based approach, and vice versa?**

----



## 3. Predicting functions using FUGAsseM

### 3.1 FUGAsseM input files
FUGAsseM requires MTX abundance data and annotation of protein families for function prediction. The input TSV files include:

* Normalized MTX abundance table stratified by taxa, e.g. [demo\_proteinfamilies\_rna\_CPM.stratified\_Species_mtx.tsv](https://github.com/biobakery/fugassem/raw/master/examples/input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv)
* GO (raw) annotations for protein families, e.g. [demo_proteinfamilies.GO.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/input/demo_proteinfamilies.GO.simple.tsv)
* Vector-based evidence 1: GO annotations based on homology between protein families, e.g. [demo_proteinfamilies.GO.homology.tsv](https://github.com/biobakery/fugassem/raw/master/examples/input/demo_proteinfamilies.GO.homology.tsv)
* Matrix-based evidence 1: Pfam domain annotations used for building co-pfam network for prediction, e.g. [demo_proteinfamilies.pfam.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/demo_proteinfamilies.pfam.simple.tsv)
* Matrix-based evidence 2: Domain-Domian interactions for building DDI network for prediction, e.g. [demo_proteinfamilies.DDI.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/demo_proteinfamilies.DDI.simple.tsv)
* Matrix-based evidence 3: Source MGX-based contigs of protein families for building co-contig network for prediction, e.g. [demo_proteinfamilies.contig.simple.tsv](https://github.com/biobakery/fugassem/raw/master/examples/demo_proteinfamilies.contig.simple.tsv)
	
This tutorial will use the demo input files distributed with the FUGAsseM installation under the `examples/input/` directory. If you installed with `pip` or `conda` and don't have these handy, you can obtain copies by right-clicking the links above and selecting "save link as".

Let's see the contents of these files.

#### demo\_proteinfamilies\_rna\_CPM.stratified\_Species_mtx.tsv

```
column -t -s $'\t' input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv | less -S
```

which yields:

```
ID	CSM5FZ3T_P	CSM5FZ46_P	CSM5FZ4C_P	CSM5FZ4G_P
Cluster_100559|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	0	0	0
Cluster_100569|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	0	0	0
Cluster_1008935|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	0	0	0
Cluster_101048|k__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales.f__Enterobacteriaceae.g__Escherichia.s__Escherichia_coli	0	0	0	0
```

#### demo\_proteinfamilies.GO.simple.tsv

To view this file, type:
```
less -S input/demo_proteinfamilies.GO.simple.tsv
```
which yields:
```
Cluster_100559  GO:0009058
Cluster_100559  GO:0016788
Cluster_1008935 GO:0005985
Cluster_1008935 GO:0005737
...
```

#### demo\_proteinfamilies.GO.homology.tsv 

To view this file, type:
```
less -S input/demo_proteinfamilies.GO.homology.tsv 
```
which yields:

```
ID	GO:0000155__seqSimilarity	GO:0000271__seqSimilarity	GO:0003677__seqSimilarity	GO:0003700__seqSimilarity
Cluster_100559	0	0	0	0
Cluster_100569	0	0	0	0
Cluster_1008935	0	0	0	0
Cluster_101048	0	1	0	0
```


#### demo\_proteinfamilies.pfam.simple.tsv

To view this file, type:
```
less -S input/demo_proteinfamilies.pfam.simple.tsv 
```
which yields:

```
Cluster_100559  PF00501
Cluster_100559  PF00550
Cluster_100559  PF00668
Cluster_100559  PF00975
```


### 3.2 Running FUGAsseM

The steps in the function prediction workflow of FUGAsseM include: 1) preparing protein families and annotations, 2) building co-expression profiles of proteins within each taxon, 3) building individual machine learning classifiers for function prediction per type of evidence data, and 4) integration to generate an ensemble classifier for final function prediction.

A canonical FUGAsseM run predicts functions of protein families from co-expression profiles of MTX and raw GO annotations. To run canonical function prediction, change directory to `fugassem/examples/` and run:

```
fugassem --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output my_output/fugassem_output_mtx
```

When other community-wide data are available, FUGAsseM predicts functions by integrating multiple pieces of evidence. If you're on the VM, use the files from `fugassem/examples/input/`. If you installed with `pip` or `conda`, download them here and save them to the `fugassem/examples/input` directory. If you installed from source, copy them from the fugassem source package to the `fugassem/examples/input/` directory. To run integrated function prediction, change to the `fugassem/examples/` directory and run:

```
fugassem --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --output my_output/fugassem_output
```


**Note:**

* In the command replaces `my_output/fugassem_output` with the path to the folder where you want to write the output files. 
* See the section on parallelization options to optimize the workflow run based on your computing resources. 
* The workflow runs with the default settings used to run all modules. These settings will work for most data sets. If you need to modify the default settings, you can use command line parameters to customize the characterization workflow settings. For example, you can run with one or more bypass options (for information on bypass options, see the section [Workflow bypass mode](https://github.com/biobakery/fugassem#workflow-by-bypass-mode)).
	


### 3.3 FUGAsseM outputs

When FUGAsseM is run, the prediction files will be created for each taxon in the `my_output/fugassem_output`:

```
my_output/fugassem_output/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
my_output/fugassem_output/Escherichia_coli/prediction/coexp/demo_GO.Escherichia_coli.coexp_ML.prediction.tsv
my_output/fugassem_output/Escherichia_coli/prediction/vector1/demo_GO.Escherichia_coli.vector1_ML.prediction.tsv
my_output/fugassem_output/Escherichia_coli/prediction/matrix1/demo_GO.Escherichia_coli.matrix1_ML.prediction.tsv
my_output/fugassem_output/Escherichia_coli/prediction/matrix2/demo_GO.Escherichia_coli.matrix2_ML.prediction.tsv
my_output/fugassem_output/Escherichia_coli/prediction/matrix3/demo_GO.Escherichia_coli.matrix3_ML.prediction.tsv
```

The pre-generated demo files can be directly downloaded here and are also stored in the `example_output` folder in the VM:

- [demo\_GO.Escherichia\_coli.finalized\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv)
- [demo\_GO.Escherichia\_coli.coexp\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.coexp_ML.prediction.tsv)
- [demo\_GO.Escherichia\_coli.vector1\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.vector1_ML.prediction.tsv)
- [demo\_GO.Escherichia\_coli.matrix1\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.matrix1_ML.prediction.tsv)
- [demo\_GO.Escherichia\_coli.matrix2\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.matrix2_ML.prediction.tsv)
- [demo\_GO.Escherichia\_coli.matrix3\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output/demo_GO.Escherichia_coli.matrix3_ML.prediction.tsv)


#### 3.3.1 Integrated prediction

##### demo\_GO.Escherichia_coli.finalized\_ML.prediction.tsv
		
To view this file, type:
```
less -S my_output/fugassem_output/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```
or
```
less -S example_output/fugassem_output/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```
which yields:

```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271      GO      0.12    0
Cluster_100559  GO:0003677      GO      0.14    0
Cluster_100559  GO:0003700      GO      0.33    0
Cluster_100559  GO:0003979      GO      0.12    0
Cluster_100559  GO:0004564      GO      0.33    0
...
```
	
* This file details the annotation of each protein family in the community (TSV format file). 
* Protein families are groups of proteins with similar protein-coding sequences that often perform similar functions.
* FUGAsseM predicts functions of protein families by combining different types of evidence data.
* The evidence data can be supplied as vector-based evidence (via `--vector-list`) that will be formatted into a single evidence vector, representing gene-over-function relationships.
* Alternatively, evidence data can be supplied as matrix-based evidence (via `--matrix-list`) that will be formatted as an evidence matrix, representing the interplay networks among genes within species (e.g. co-expression, co-annotation, or co-occurrence patterns).


#### 3.3.2 Individual prediction

The `prediction` subfolders contain prediction results based on individual types of evidence (TSV format file).


##### demo\_GO.Escherichia_coli.coexp\_ML.prediction.tsv

To view this file, type:
```
less -S my_output/fugassem_output/Escherichia_coli/prediction/coexp/demo_GO.Escherichia_coli.coexp_ML.prediction.tsv
```
or
```
less -S example_output/fugassem_output/Escherichia_coli/prediction/coexp/demo_GO.Escherichia_coli.coexp_ML.prediction.tsv
```
which yields:

```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271      GO      0.45    0
Cluster_100559  GO:0003677      GO      0.35    0
Cluster_100559  GO:0003700      GO      0.61    0
Cluster_100559  GO:0003979      GO      0.34    0
...
```

* This file includes the predictions based on co-expression MTX evidence (TSV format file).
* This file details the prediction of each protein family per function per taxon.
* The predictions for each protein family using one type of evidence data to build an ML classifier.


##### demo\_GO.Escherichia_coli.vector1\_ML.prediction.tsv

To view this file, type:
```
less -S my_output/fugassem_output/Escherichia_coli/prediction/vector1/demo_GO.Escherichia_coli.vector1_ML.prediction.tsv
```
or
```
less -S example_output/fugassem_output/Escherichia_coli/prediction/vector1/demo_GO.Escherichia_coli.vector1_ML.prediction.tsv
```
which yields:

```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271      GO      0.04    0
Cluster_100559  GO:0003677      GO      0.02    0
Cluster_100559  GO:0003700      GO      0.02    0
Cluster_100559  GO:0003979      GO      0.0     0
...
```

* This file includes the predictions based on vector-based evidence (such as Uniref50 similarity; TSV format file).


##### demo\_GO.Escherichia_coli.matrix1\_ML.prediction.tsv

To view this file, type:
```
less -S my_output/fugassem_output/Escherichia_coli/prediction/matrix1/demo_GO.Escherichia_coli.matrix1_ML.prediction.tsv
```
or
```
less -S example_output/fugassem_output/Escherichia_coli/prediction/matrix1/demo_GO.Escherichia_coli.matrix1_ML.prediction.tsv
```

which yields:

```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271      GO      0.21    0
Cluster_100559  GO:0003677      GO      0.3     0
Cluster_100559  GO:0003700      GO      0.56    0
Cluster_100559  GO:0003979      GO      0.18    0
...
```

* This file includes the predictions based on co-Pfam network-based evidence. Similarly `matrix2` and `matrix3` predictions correspond to predictions based on DDI and co-contig information respectively. 



#### 3.3.3 Intermediate output
* Preprocessing feature tables for ML process
	* FUGAsseM preprocesses input evidence data and prepares feature tables for machine learning. Each type of feature will be used to build an ML classifier.
	* All intermediate results are in the folder `$TAXONNAME/preprocessing/`.
	

---

* **How would you customize the workflow settings to expedite your process? (Hint: applicable computational resources)**
---




## 4. Predicting functions using FUGAsseM with advanced setting
FUGAsseM can perform predictions for a defined set of functions. Considering the hierarchical structures of gene ontology, FUGAsseM provides several options to select informative terms (that contain a certain number of genes without any child term passing the criteria) for predictions. Using the informative GO terms for prediction will help us exclude too broad terms (that represent super general functions and non-informative) and too specific terms (that are specific to a few genes lacking enough data for function prediction).


### 4.1 Run FUGAsseM with union informative GO terms

```
fugassem --go-mode union --go-level 5 --threads 2 --local-job 2 --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --output my_output/fugassem_output_union
```


**Note:**

* In the command replaces `my_output/fugassem_output_union` with the path to the folder where you want to write the output files. 
* This run will assign annotations of integrated informative GO terms across species to the protein families. 
* See the section on parallelization options to optimize the workflow run based on your computing resources. 
* The workflow runs with the default settings used to run all modules. These settings will work for most data sets. If you need to modify the default settings, you can use command line parameters to customize the characterization workflow settings. For example, you can run with one or more bypass options (for information on bypass options, see the section [Workflow bypass mode](https://github.com/biobakery/fugassem#workflow-by-bypass-mode)).

**Main output file**
	
```
my_output/fugassem_output_union/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```

The pre-generated demo files can be directly downloaded here: [demo\_GO.Escherichia\_coli.finalized\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output_union/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv). To view this file, enter:
	
```
less -S my_output/fugassem_output_union/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv		
```
which yields:
				
```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271:[BP] polysaccharide biosynthetic process     BP      0.0     0
Cluster_100559  GO:0003700:[MF] DNA-binding transcription factor activity       MF      0.12    0
Cluster_100559  GO:0003979:[MF] UDP-glucose 6-dehydrogenase activity    MF      0.02    0
Cluster_100559  GO:0005737:[CC] cytoplasm       CC      0.56    0
...
```
		
### 4.2 Run FUGAsseM with universal informative GO terms

```
fugassem --go-mode universal --go-level 5 --threads 2 --local-job 2 --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv  --output my_output/fugassem_output_universal
```


**Note:**

* In the command replaces `my_output/fugassem_output_universal` with the path to the folder where you want to write the output files. 
* This run will assign annotations of universal informative GO terms across species to the protein families. 

**Main output file**
	
```
my_output/fugassem_output_universal/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```

The pre-generated demo files can be directly downloaded here: [demo\_GO.Escherichia\_coli.finalized\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output_universal/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv). To view this file, enter:
	
```
less -S my_output/fugassem_output_universal/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv		
```
which yields:
				
```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271:[BP] polysaccharide biosynthetic process     BP      0.02    0
Cluster_100559  GO:0003700:[MF] DNA-binding transcription factor activity       MF      0.15    0
Cluster_100559  GO:0003979:[MF] UDP-glucose 6-dehydrogenase activity    MF      0.02    0
Cluster_100559  GO:0005737:[CC] cytoplasm       CC      0.38    0
...
```
	
### 4.3 Run FUGAsseM with taxon-specific informative GO terms

```
fugassem --go-mode "bug-specific" --go-level 5 --threads 2 --local-job 2 --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --output my_output/fugassem_output_bug_specific
```


**Note:**

* In the command replaces `my_output/fugassem_output_bug_specific` with the path to the folder where you want to write the output files. 
* This run will assign annotations of informative GO terms specific to each taxon to the protein families. 

**Main output file**
	
```
my_output/fugassem_output_bug_specific/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```

The pre-generated demo files can be directly downloaded here: [demo\_GO.Escherichia\_coli.finalized\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output_bug_specific/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv). To view this file, enter:
	
```
less -S my_output/fugassem_output_bug_specific/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv		
```

which yields:
				
```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271:[BP] polysaccharide biosynthetic process     BP      0.06    0
Cluster_100559  GO:0003979:[MF] UDP-glucose 6-dehydrogenase activity    MF      0.02    0
Cluster_100559  GO:0005737:[CC] cytoplasm       CC      0.44    0
Cluster_100559  GO:0005886:[CC] plasma membrane CC      0.4     0
...
```
	
### 4.4 Run FUGAsseM with selecting taxa

```
fugassem --minimum-prevalence 0.01 --minimum-number 20 --minimum-coverage 0.1 --go-mode union --go-level 5 --threads 2 --local-job 2 --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output my_output/fugassem_output_union_advanced
```


**Note:**

* In the command replaces `my_output/fugassem_output_union_advanced` with the path to the folder where you want to write the output files. 
* This process will select species that contain at least a certain fraction of annotated proteins with higher abundance and prevalence than the minimums.
* This run will assign annotations of integrated informative GO terms across selected taxa to the protein families. 

**Main output file**
	
```
my_output/fugassem_output_union_advanced/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv
```

The pre-generated demo files can be directly downloaded here: [demo\_GO.Escherichia\_coli.finalized\_ML.prediction.tsv](https://github.com/biobakery/fugassem/raw/master/examples/output/fugassem_output_union_advanced/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv). To view this file, enter:
	
```
less -S my_output/fugassem_output_union_advanced/Escherichia_coli/prediction/finalized/demo_GO.Escherichia_coli.finalized_ML.prediction.tsv		
```

which yields:

```
feature func    category        score   raw_ann
Cluster_100559  GO:0000271:[BP] polysaccharide biosynthetic process     BP      0.01    0
Cluster_100559  GO:0003979:[MF] UDP-glucose 6-dehydrogenase activity    MF      0.01    0
Cluster_100559  GO:0005737:[CC] cytoplasm       CC      0.37    0
Cluster_100559  GO:0005886:[CC] plasma membrane CC      0.39    0
...
```