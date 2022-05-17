<h1>Welcome to the FUGAsseM tutorial</h1>

**FUGAsseM** (**F**unction predictor of **U**ncharacterized **G**ene products by **Asse**ssing high-dimensional community data in **M**icrobiome) is a computational tool based on a “guilt by association” approach to predict functions of novel gene products in the context of microbial communities. It uses machine learning methods to predict functions of microbial proteins by integrating multiple types of community-based data, such as co-expression patterns from metatranscriptomics (MTX), co-localization patterns from metagenomic (MGX) assemblies, homologous-based annotation, domain-based annotations, etc.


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
    - [2.2 Preparing evidence input](#22-preparing-evidence-mtx-input)
    	- [2.2.1 Input files for preparing evidence](#input-files-preparing-evidence)
		- [2.2.2 Demo run of preparing evidence](#demo-run-of-preparing-evidence) 
		- [2.2.3 Output files of preparing evidence](#output-files-of-preparing-evidence)

- [3. Predicting functions using FUGAsseM with default setting](#3-predicting-functions-using-fugassem-with-default-setting)
    - [3.1 FUGAsseM input files](#31-fugassem-input-files)
    - [3.2 Running FUGAsseM](#32-running-metawibele-characterization-module)
    - [3.3 FUGAsseM outputs](#33-metawibele-characterization-outputs)
    	- [3.3.1 integrated prediction](#331-finalized-annotations)
    	- [3.3.2 individual prediction](#332-protein-families)
    	- [3.3.3 Intermediate output](#334-domain-motif-annotations)
- [4. Predicting functions using FUGAsseM with advanced setting](#4-predicting-functions-using-fugassem-with-advanced-setting)
    - [4.1 Run FUGAsseM using merged informative GO terms](#41-run-fugassem-using-merged-informative-GO-terms)
    - [4.2 Run FUGAsseM using univeral informative GO terms](#42-run-fugassem-using-univeral-informative-GO-terms)
    - [4.3 Run FUGAsseM using bug-specific informative GO terms](#42-run-fugassem-using-bug-specific-informative-GO-terms)
    - [4.4 Run FUGAsseM with selected bugs](#41-run-fugassem-using-selected-bugs)
<!-- /TOC -->


## Running commands
* direct-default

`fugassem --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output fugassem_output_default`

* union-default

`fugassem --go-mode union --go-level 5 --threads 5 --local-job 2 --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output fugassem_output_union`

* union-restrict

`fugassem --minimum-prevalence 0.01 --minimum-number 20 --minimum-coverage 0.1 --go-mode union --go-level 5 --threads 5 --local-job 2 --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output fugassem_output_union_restrict`

* universal

`fugassem --minimum-prevalence 0.01 --minimum-number 20 --minimum-coverage 0.1 --go-mode universal --go-level 0.01 --threads 5 --local-job 2 --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output fugassem_output_universal`

* bug-specific

`fugassem --minimum-prevalence 0.01 --minimum-number 20 --go-mode "bug-specific" --go-level 5 --threads 5 --local-job 2 --vector-list input/demo_proteinfamilies.GO.homology.tsv --matrix-list input/demo_proteinfamilies.pfam.simple.tsv,input/demo_proteinfamilies.DDI.simple.tsv,input/demo_proteinfamilies.contig.simple.tsv --basename demo_GO --input input/demo_proteinfamilies_rna_CPM.stratified_Species_mtx.tsv --input-annotation input/demo_proteinfamilies.GO.simple.tsv --output fugassem_output_specific`

