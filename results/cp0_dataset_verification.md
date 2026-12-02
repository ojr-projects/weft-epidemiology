# CP0 Live Dataset Verification Report — `WEFT-Epidemiology`

*Generated programmatically by `pilot/cp0_verify_datasets.py` at `2026-12-02T16:49:16Z`. `VAULT_FINAL` files were HEAD-probed only (zero content opened).*

## 1. CRyPTIC *M. tuberculosis*
- **Zenodo `15679731`:** ok=`True`, title=`The CRyPTIC Consortium Dataset`, DOI=`10.5281/zenodo.15679731`, license=`cc-by-4.0`, total=`4588.692 MB` across `19` files.
  - `UKMYC_PLATES.csv.gz`: `1.073 MB`, md5=`md5:aeb429a20759b1adba74c5ba39e846af`
  - `GENOMES.csv.gz`: `4.985 MB`, md5=`md5:71d6bd1aa8bd05882cb8d3fe60534ef0`, speed=`0.47 MB/s`, hdr=`UNIQUEID,SITEID,SUBJID,LABID,ISOLATENO,SEQREPS,BELONGS_GPI,PER_SAMPLE_VCF_PRESENT,REGENOTYPED_VCF_PRESENT,CLOCKWORK_VERS`
  - `DST_MEASUREMENTS.csv.gz`: `4.205 MB`, md5=`md5:376859bbbad25acc43c08bfc71515aff`, speed=`0.485 MB/s`, hdr=`,UNIQUEID,DRUG,SOURCE,METHOD_1,METHOD_2,METHOD_3,METHOD_CC,METHOD_MIC,PHENOTYPE`
  - `MUTATIONS_SAMPLE.csv.gz`: `9.85 MB`, md5=`md5:eecd4504b94587dc06be52f8abb65e46`
  - `UKMYC_GROWTH.csv.gz`: `20.488 MB`, md5=`md5:41f0747925d33a8a01e60982b65bfd46`
  - `DST_SAMPLES.csv.gz`: `1.299 MB`, md5=`md5:cb68aa9741b6c863b17bf88c67fd436f`
  - `COUNTRIES_LOOKUP.csv.gz`: `0.004 MB`, md5=`md5:a6c0d7bea0a54cbb3c292dac9ecff94a`
  - `VARIANTS.csv.gz`: `2893.179 MB`, md5=`md5:577b26418ea7fa0e633c1095aeed2124`, speed=`0.463 MB/s`, hdr=`UNIQUEID,VARIANT,IS_SNP,REF,ALT,GENOME_INDEX,GENE,ELEMENT_TYPE,MUTATION_TYPE,POSITION,NUCLEOTIDE_NUMBER,AMINO_ACID_NUMBE`
  - `MUTATIONS.csv.gz`: `1417.175 MB`, md5=`md5:c22908f449130ddfc37413ebdda22fe9`, speed=`0.426 MB/s`, hdr=`UNIQUEID,GENE,MUTATION,POSITION,AMINO_ACID_NUMBER,GENOME_INDEX,NUCLEOTIDE_NUMBER,REF,ALT,IS_SNP,IS_INDEL,IN_CDS,IN_PROMO`
  - `UKMYC_PHENOTYPES.csv.gz`: `3.843 MB`, md5=`md5:abce384a79dde87780c0032065aae8c3`
  - `SAMPLES.csv.gz`: `0.239 MB`, md5=`md5:915527ef1b24222711d77a16e498d317`
  - `DRUG_CODES.csv.gz`: `0.0 MB`, md5=`md5:c1a863f518c41a6ec04e652d3fccc6d5`
  - `EFFECTS.csv.gz`: `183.008 MB`, md5=`md5:03a03698c1acc20dcb768282a8ca9282`, speed=`0.466 MB/s`, hdr=`UNIQUEID,DRUG,GENE,MUTATION,CATALOGUE_NAME,CATALOGUE_VERSION,CATALOGUE_GRAMMAR,SITEID,PREDICTION,DEFAULT_CATALOGUE`
  - `SITES.csv.gz`: `0.001 MB`, md5=`md5:bdcdf5c1d98ca1e821ba5aa8631ebe4d`
  - `VARIANTS_SAMPLE.csv.gz`: `19.964 MB`, md5=`md5:9e8b67cc7b42e40bd96cbd9b07c1515a`
  - `PREDICTIONS.csv.gz`: `29.233 MB`, md5=`md5:117970815fdd9646b391d2b00eda30bc`
  - `SUBJECTS.csv.gz`: `0.053 MB`, md5=`md5:8eb1accb0d8c42af44db71239e7ae94c`
  - `PLATE_LAYOUT.csv.gz`: `0.001 MB`, md5=`md5:e6ff5063111eba4896b6ac3aa45e42bb`
  - `DATA_SCHEMA.pdf`: `0.092 MB`, md5=`md5:e978ba40e6af68d6e6b3c00381f7bce7`
- **EMBL-EBI `CRyPTIC_reuse_table_20221019.csv`:** ok=`False`, size=`None MB`, speed=`None MB/s`.
- **EMBL-EBI `pubs/gwas2022/`:** ok=`False`, entries=`[]`

## 2. *Neisseria gonorrhoeae* (GISP + External)
- **Zenodo `2618836`:** ok=`True`, title=`Data for "Genomic Epidemiology of Gonococcal Resistance to Extended-Spectrum Cephalosporins, Macrolides, and Fluoroquinolones in the United States, 2000-2013"`, total=`691.979 MB` across `2` files.
  - `gcgs.tree.nw`: `0.03 MB`, md5=`md5:2d8c2023213151a88abb3b9f5f0a97ed`
  - `gcgs-contigs.tar.gz`: `691.949 MB`, md5=`md5:fb93e97d22814f2dbe008dbeb2efd72c`
- **GitHub `c2-d2/rase-db-ngonorrhoeae-gisp`:** ok=`True`, size=`508977 KB`, license=`MIT`, root=`['.gitignore', '.gitmodules', 'LICENSE', 'Makefile', 'Snakefile', '_output', 'conf.mk', 'docs', 'index', 'init.mk', 'isolates', 'plots', 'published', 'rase', 'readme.md', 'resistance', 'tree', 'unpublished']`
- **GitHub `gradlab/mtrD-resistance`:** ok=`True`, size=`1584 KB`, license=`MIT`, root=`['LICENSE.txt', 'README.md', 'blast', 'distances', 'metadata', 'mtrD-resistance-notebook.ipynb', 'mtrD', 'scripts']`
- **GitHub `gradlab/gwas`:** ok=`False`, size=`None KB`, license=`None`, root=`[]`

## 3. Conditional *Streptococcus pneumoniae*
- **Figshare `14091179` (`VAULT_FINAL`, HEAD-only):** ok=`True`, size=`377.165 MB`, vault_sealed=`True`.
- **GitHub `pathogenwatch-oss/spn-resistance-pbp`:** ok=`True`, size=`222897 KB`, root=`['.dockerignore', '.github', '.gitignore', 'Dockerfile', 'ExtractGene.pl', 'LICENSE', 'PBP-Gene_Typer.pl', 'README.md', 'SPN_Reference_DB', 'bLactam_MIC_Rscripts', 'entrypoint.sh', 'install_r_dependencies.R', 'pw_wrapper.sh', 'tests', 'to_json.pl', 'transeq.pl']`
- **GitHub `GlobalPneumoSeq/GPS_metadata`:** ok=`False`, size=`None KB`, root=`[]`
