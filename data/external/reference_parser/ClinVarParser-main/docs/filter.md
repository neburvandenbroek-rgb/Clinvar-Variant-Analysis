# Filter.script
Documentation of `Filter.scipt`, a c-script that filters bunch of unnecessary data from .vcf file, and saves the filtered data into apart .csv file. 

## .VCF-files

**A bit of context:** VCF files (short for **Variant Call Format**) are actively used in bioinformatics to store DNA sequences or variations in DNA sequences. The format emerged and secured its niche after 2010, becoming a relatively simple and scalable standard.

Structurally, it is designed as a table with a **header** where various metadata, additional data structures, and other information are recorded. This script works with .vcf files from **ClinVar**, where notation varies from year to year. Because of this, as of now (**April 2026**), the processing logic is built on extracting data using the keywords **"CLNSIG"** and **"CLNVC"**. The former records the variation classification according to **AMGC/AMP**, and the latter indicates the type of mutation the variation belongs to.

`VCF-file before Filter.script`
```
##fileformat=VCFv4.1
##fileDate=2018-12-17
##source=ClinVar
##reference=GRCh38
##ID=<Description="ClinVar Variation ID">
##INFO=<ID=AF_ESP,Number=1,Type=Float,Description="allele frequencies from GO-ESP">
...
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	1014042	475283	G	A	.	.	ALLELEID=446939;CLNDISDB=MedGen:C4015293,OMIM:616126,Orphanet:ORPHA319563;CLNDN=Immunodeficiency_38_with_basal_ganglia_calcification;CLNHGVS=NC_000001.11:g.1014042G>A;CLNREVSTAT=criteria_provided,_single_submitter;CLNSIG=Benign;CLNVC=single_nucleotide_variant;CLNVCSO=SO:0001483;GENEINFO=ISG15:9636;MC=SO:0001583|missense_variant;ORIGIN=1;RS=143888043
```

As a result, the output file is significantly smaller, slightly more readable, and more convenient for further use—though it is possible that some additional important information is currently being lost.

`After Filter.script`
```
CHROM,POS,ID,REF,ALT,CLNSIG,CLNVC
1,1014042,475283,G,A,Benign,single_nucleotide_variant
```
### Algorithm

For faster filtering, **C** was chosen as the language along with a **multiprocessing** architecture. The script logic in this regard is as follows:

1.  **Determine file size** and the number of threads, then distribute the load so that each thread processes an approximately equal amount of calculations. 
2. **Launch threads** to filter their respective file segments into "chunks," which are temporarily saved in the script's directory (this should be fixed to avoid accidental deletion of important files).
	- The thread **splits each string** into 8 components.
	- The thread **extracts keywords** from the 8th column(CLNSIG, CLNVC).
	- A **simplified string** containing the essential information is formed.
	- The process **writes the result** into a shared chunk (CSV format).
3. **Final assembly** of all chunks into a single unified file.