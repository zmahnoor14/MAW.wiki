# Tutorial of MAW-R Workflow

## Input files and Directories

An input directory (/input_dir) should have the following files.
1. All LCMS-2 spectra .mzML files
2. (optional) Suspect List in .csv format (important column - "SMILES")

Since the repository is cloned to local system (-see [How to install MAW on your system](https://github.com/zmahnoor14/MAW/blob/main/README.md#install-maw)), Keep your files in the MAW/Tutorial directory. In case if you plan to keep your input files elsewhere, give the right path to Workflow_R_Functions.r and Workflow_Python_Functions.py

## MAW-R
Here, we present the detailed tutorial on using R part of the workflow which is further divided into two part.
### 1. MAW-R Input MS2 data pre-processing
Follow the jupyter notebook: MAW/Tutorial/Workflow_R_Script.ipynb
1. Load Dependencies:
```R
library(Spectra)
library(MsBackendMgf)
library(MsBackendHmdb)
library(MsCoreUtils)
library(MsBackendMsp)
library(readr)
library(dplyr)
library(stringr)
```

2. Define the input directory. Make sure that you have input LCMS-2 spectra files in .mzML format in the input directory.
```R
input_dir <- "/usr/MAW/Tutorial"
```

3. Load the functions file
```R
# load the functions file
source("usr/MAW/Workflow_R_Functions.r")
```
4. ms2_rfilename function creates a result directory for your input file.
```R
input_table <- data.frame(ms2_rfilename(input_dir = "/usr/MAW/Tutorial"))
```
|no.| mzml_files |ResultFileNames|File_id|
|---|------------|---------------|-------|
| 1 |./File1.mzML|    ./File1/   |file_1 |
| 2 |./File2.mzML|    ./File2/   |file_2 |
| 3 |./File3.mzML|    ./File3/   |file_3 |

5. Once, there is a table of input files, the resulting folder and an id, we can start with the MS2 data pre-processing which includes reading the mzML files, removing empty spectra and extracting precursor m/z values. Here x is the mzML input file.
```R
spec_pr <- spec_Processing(input_dir = "/usr/MAW/Tutorial",
                           x = "./File1.mzML", 
                           input_table[i, "ResultFileNames"])

This results into two files. One file saves the pre-processed spectra in mzML format, accessed by spec_pr[[1]] (e.g: /usr/MAW/Tutorial/File1/processedSpectra.mzML) and other file keeps a list of precursor m/z(s) as a txt file, accessed by spec_pr[[2]] (e.g: /usr/MAW/Tutorial/File1/premz_list.txt)
```

### 2. MAW-R Spectral Databases Dereplication
#### 2.1 Download Spectral Databases

MAW integrates three open-source spectral Databases: GNPS, HMDB and MassBank. Each of these databases can be downloaded using their specific file formats.
1. GNPS (ALL_GNPS) can be downloaded via [this link](https://gnps-external.ucsd.edu/gnpslibrary/ALL_GNPS.mgf) in mgf format.
2. MassBank_NIST can be downloaded with [this link](https://github.com/MassBank/MassBank-data/releases) in msp format.
3. HMDB (All Spectra Files)can be downloaded with this link(https://hmdb.ca/downloads) in xml format.
<br>
However, all these spectra information needs to be read and loaded in R in the same format to be used. To perform this, a function ```download_specDB_new``` can be used to download all these databases as an R object and can be loaded to R session whenever required.

```
download_specDB_new(input_dir, db = "all")
```
This function will take a lot of computational resources. If you want to skip this function, you can download the following versions of these databases from <https://zenodo.org/deposit/6528931> (linked embargoed). <br>
GNPS (2022.03) <br>
MassBank Version (2021.12)<br> 
HMDB Version 4 <br>
Store these .rda files in the same directory as your inputs and jupyter notebooks e.g: MAW/Tutorial

#### 2.2 Spectral Database Dereplication

The module called ```spec_dereplication_file``` is used to perform Spectral database dereplication against the input data present in the mzML files. The function can be used in the following way:

```R
df_derep <- spec_dereplication_file(mzml_file = "/usr/MAW/Tutorial/File1.mzML",
                                   pre_tbl =  "/usr/MAW/Tutorial/File1/premz_list.txt", 
                                   proc_mzml = "/usr/MAW/Tutorial/File1/processedSpectra.mzML"
                                   db = "all", 
                                   result_dir = "./File1",
                                   file_id = "file_1", 
                                   input_dir = "/usr/MAW/Tutorial", 
                                   no_of_candidates = 30,
                                   ppmx = 15)
```
Here, mzml_file is the input file, pre_tbl is the list of precursor m/z(s) saved in a text file and proc_mzml is the pre-processed data saved as mzML file. db can be either "gnps", "hmdb", "mbank" or "all". no_of_candidates define how many candidates will be considered.

The function first performs further pre-processing steps needed for spectral database dereplication, such as removing low intensity peaks from MS2 fragmentation spectra, normalisation of the peak intensities and removal of any peaks higher or equal to precursor m/z value. This is performed for both the input spectra and the spectra in all the databases which matches the precursor m/z of the input mzML files. Once the preprocessing is done, the input spectra and the database candidate spectra are matched resulting in a score matrix.

Here, based on the score observation, GNPS >= 0.85, MassBank and HMDB >= 0.75 is the threshold for cosine similarity score. Another function within this module calculates the difference between matching peaks intensity and individual peak m/z. Based on the above functions, each precursor m/z from each file has a GNPS, MassBank and HMDB .CSV files based on the selection of the database. e.g: /usr/MAW/Tutorial/File1/spectral_dereplication/GNPS/gnps_results_for_file_1M151R22ID1.csv would look like this

|no.| GNPSmax_similarity |GNPSmzScore|GNPSintScore|GQMatchingPeaks|GNPSTotalPeaks|gQueryTotalPeaks|GNPSSMILES|GNPSspectrumID|GNPScompound|Source|
|---|--------------------|-----------|------------|---------------|--------------|----------------|----------|------|---|---|
| 1 | 0.882125945704908  |0.454545455|0.7711491034|5|7|15|C1=CC=C2C(=C1)C(=CN2)CC(C(=O)O)O|CCMSLIB00003139328| Indole-3-lactic acid|GNPS|
| 2 | 0.862782002530131  |    0.4    |0.8583911074|4|7|13|C1=CC=C2C(=C1)C(=CN2)CC(C(=O)O)O|CCMSLIB00003136556| Indole-3-lactic acid|GNPS|

Here the name of the file indicates the file id which is file_1, the precursor m/z which is M151 and the retention time R22, with the id ID1. The .csv file contains information on GNPSmax_similarity which is the matching spectra cosine similarity score, GNPSmzScore which is the score for matching m/z of the peaks and ranges from 0-1, GNPSintScore which is the score for matching intensity of the peaks and ranges from 0-1, GQMatchingPeaks which is the number of matching peaks between GNPS and Query spectra, and other columns names are self-explanatory. This form of result follows for MassBank and HMDB as well.

### 2. MAW-R Compound Databases Dereplication

After the pre-processing steps from section 1, we can also do the compound database dereplication. This module is also divided into further independent functions. Here we use SIRIUS as a tool for insilico fragmentation spectral matching. SIRIUS requires an input in .ms format which consists of the following entries:

![](https://drive.google.com/file/d/19VZ-6ht0Qmr-dDFUl2pyU_PK46pEYQBr/view?usp=sharing)
1. First, the fragmentation 
1. The input files also contain the MS1 data and isotopic peaks and can be used for formula identification in SIRIUS. For this case, we use the library "CAMERA" which is loaded directly inside the function and once the function is done, it is unloaded from the R session, as both "Spectra" and "CAMERA" share an argument name "ppm" which can cause conflicts.
      
```R
# first section
cam_funcMode(path = paste(input_dir, "QC", sep =""), pattern = ".mzML")
merge_qc(path = paste(input_dir, "QC", sep =""))
```

```R
# second section
cam_func(path = "QC/", f = "01pos.mzML", mode = "pos")
cam_func(path = "QC/", f = "02neg.mzML", mode = "neg")
```

7. (optional, if followed 6.) Add the QC files to input_table. This can be done simply by adding one more column to the input_table and adding the pos files against pos mode LCMS-2 data and neg files against neg mode LCMS-2 files. An example is given below:             
```R
for (i in 1:nrow(input_table)){
    if (grepl("pos", input_table[i, "mzml_files"], fixed=TRUE)){
        input_table[i, "qcCAM_csv"] <- "./QC/Combined_Camera_pos.csv"
    }
    if (grepl("neg", input_table[i, "mzml_files"], fixed=TRUE)){
        input_table[i, "qcCAM_csv"] <- "./QC/Combined_Camera_neg.csv"
    }
}
```

8. After the previous steps, we have all the inputs, directories, and the QC .csv files optionally. Next is to initiate the workflow, (assuming we want to process only one LCMS-2 .mzML file). Use the spec_Processing function to read and pre-process the MS2 spectra. The output is processed spectra and a list of precursor m/z(s) present in the .mzML file.                                     
```R
spec_pr <- spec_Processing(as.character(input_table[i, "mzml_files"]), input_table[i, "ResultFileNames"])
```

9. Using the above-processed spectra, the workflow is ready to perform spectral database deprelication. In this workflow, "GNPS", "HMDB" and "MassBank" or all of these databases can be used. This function can be performed for all precursor m/z(s) in a loop. The function ```spec_dereplication``` takes one precursor m/z at a time, the result directory path, either from the input_table or as a whole written path e.g: "usr/s_cost/file_pos_01". The file_id is also taken from the input_table, but is customizable as any other id given as a string e.g: "IDfile_pos_01". ppmx is the ppm value used by the function to match the two spectra which have their m/z values at most 15 ppm apart to be considered a match. This results in a directory called spectral_dereplication and contains results in .csv files for each database.
```R
df_derep <- spec_dereplication(pre_tbl = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/premz_list.txt", sep = ""), "./"), sep =""),
                                   proc_mzml = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/processedSpectra.mzML", sep = ""), "./"), sep =""),
                                   db = "all",
                                   result_dir = input_table[i, "ResultFileNames"],
                                   file_id = input_table[i, "File_id"],
                                   input_dir,
                                   ppmx = 15)
```

10. In order to perform dereplication using compound databases, the Workflow uses SIRIUS and MetFrag. For these tools, we need MS-2 fragmentation peak lists. The next function ```ms2_peaks``` extracts MS-2 fragmentation spectra and stores the peaks for each precursor m/z in "/insilico/peakfiles_ms2/Peaks_01.txt".             
```R
spec_pr2 <- ms2_peaks(pre_tbl = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/premz_list.txt", sep = ""), "./"), sep =""),
                          proc_mzml = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/processedSpectra.mzML", sep = ""), "./"), sep =""),
                          input_dir,
                          input_table[i, "ResultFileNames"],
                         file_id = input_table[i, "File_id"])
```

11. For Formula identification in SIRIUS, a fragmentation tree generates a tree score and isotopic peaks generate an isotopic score, both of which form the Sirius score. In order to utilize the isotopic score, isotopic peak annotation is required. For this purpose, the CAMERA results, are utilized here to extract the isotopic peaks for each precursor m/z and store them in "/insilico/peakfiles_ms2/Peaks_01.txt". The function ```ms1_peaks``` takes results from ms2_peaks, the associated QC CSV file, the result directory and whether the QC file is being used or not. If there is not QC .csv file, enter NA and QC = FALSE.

```R
ms1p <- ms1_peaks(x = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"],'/insilico/MS2DATA.csv', sep = ""), "./"), sep =""),
                      y = input_table[i, "qcCAM_csv"],
                      input_table[i, "ResultFileNames"],
                      input_dir,
                      QC = FALSE)
```


11. To create SIRIUS input files, use ```sirius_param_files``` function, which takes the output table from ```ms1_peaks``` and the result directory. If a suspect list is used, then SL = TRUE.
```R
sirius_param_files <- sirius_param(x = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"],'/insilico/MS1DATA.csv', sep = ""), "./"), sep =""),
                                       result_dir = input_table[i, 'ResultFileNames'],
                                       input_dir,
                                       SL = TRUE)
```

12. Run SIRIUS. Give the output of sirius_param_files as an argument to this function, which contains a table of all the input and output paths for SIRIUS. Keep QC = TRUE, if QC files were used. If a suspect list is used, then SL = TRUE. Give path to the fragmentation tree directory. Candidates are the number of molecular formulas considered for further SIRIUS calculations. If SL = FALSE, keep the SL_path = NA
```R
run_sirius(files = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"],'/insilico/MS1DATA_SiriusPandSL.csv', sep = ""), "./"), sep =""),
               ppm_max = 5,
               ppm_max_ms2 = 15,
               QC = FALSE,
               SL = TRUE,
               SL_path = paste(input_dir, 'SL_Frag/', sep = ""),
               candidates = 30)
```

12. To run MetFrag, SIRIUS results are preprocessed to extract the best scored Molecular formula and its adduct. The Adduct annotation is important to run Metfrag. In this function, give the result directory and whether a suspect list was used or not.
```R
sirius_pproc <- sirius_postprocess(input_table[i, "ResultFileNames"], SL = TRUE)
```

13. Generate MetFrag parameter files. Give the SIRIUS processed results as input. Add the path of the MetFrag_AdductTypes.csv. Add the path of the suspect list InChIKeys generated by python function ```slist_metfrag``` for Metfrag.
```R
met_param <- metfrag_param(x = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/insilico/MS1DATAsirius.csv", sep = ""), "./"), sep =""),
                               result_dir = input_table[i, "ResultFileNames"],
                               input_dir,
                               adducts = paste(input_dir, "MetFrag_AdductTypes.csv", sep = ""),
                               sl_mtfrag = paste(input_dir, "SL_metfrag.txt", sep = ""),
                               SL = TRUE,
                               ppm_max = 5,
                               ppm_max_ms2= 15)
```

14. Run MetFrag.
```R
run_metfrag(met_param = paste(input_dir, str_remove(paste(input_table[i, "ResultFileNames"], "/insilico/metparam_list.txt", sep = ""), "./"), sep =""),
               MetFragjarFile = paste(input_dir, "MetFragCommandLine-2.4.8.jar", sep =""))
```

### Python
## Functions to use a Suspect List(in-house library) [Python]
A suspect list of compounds can be used within the workflow to provide confidence in the predictions. This library is matched against results from Spectral and Compound Databases. MAW provides two functions to generate the input suspect list compounds for SIRIUS and MetFrag. The only important information in the SuspectList.csv file should be a column with SMILES.
1. SIRIUS requires a folder with many .tpt files which contain a fragmentation tree for each SMILES. To generate suspect list input for SIRIUS, use the function ```slist_sirius```. This function generates a result folder /input_dir/SL_Frag.
```
slist_sirius(input_dir, slist_csv, substring = ["NA+", "Zn+"])
```
2. MetFrag requires a text file with InChIKeys. This can be obtained with the function ```slist_metfrag```.
```
slist_metfrag(input_dir, slist_csv, name)
```
Once R workflow has been run for each file and there are results generated, python is used to preprocess that data. Follow the jupyter notebook Workflow_Python_Script.ipynb.
1. Import the python function file
```python
from Workflow_Python_Functions import *
```
2. Define input directory, keep all files in same directory and scripts so getwd works.
```python
input_dir = os.getcwd()+'/'
input_dir
```
3. Store the suspect list in a variable to be used in the functions later.
```python
slistcsv = input_dir + "SkeletonemaSuspectListV1.csv"
```
4. This function states SIRIUS Post processing part 2. Here additionally maximum common substructures (MCSS) from the top scoring candidates are calculated by RDKit.
```python
sirius_postProc2(input_dir,
                 input_tablecsv = input_dir + "input_table.csv")
```                 
5. This function performs metfrag post processing; from selecting the best candidate from KEGG and PubChem results, and also calcultaing MCSS for each feature.
```python
metfrag_postproc(input_dir,
                 input_tablecsv = input_dir + "input_table.csv")
```
6. Combine results from different files. Note that source can be either all_insilico, SIRIUS, or MetFrag. The result will be combined from different files either with SIRIUS or MetFrag or both.
```python
combine_insilico(input_dir,
                 input_tablecsv = input_dir + "input_table.csv",
                Source = "all_insilico")
```
7. This function performs curation of results from SIRIUS. It checks if the candidate selected has a good score for explained intensity. It also checks if there was any similarity to a compound from the suspect list.
```python
sirius_curation(input_dir,
                 siriuscsv = input_dir + "MetabolomicsResults/SIRIUS_combined.csv",
                 sl = True)
```
8. Curation of results from MetFrag.
```python
metfrag_curation(input_dir,
                 metfragcsv = input_dir + "MetabolomicsResults/MetFrag_combined.csv",
                 sl = True)
```
9. Combine results from SIRIUS and MetFrag.
```python
combineSM(input_dir,
          metfragcsv = input_dir + 'MetabolomicsResults/metfrag_curated.csv',
          siriuscsv = input_dir + 'MetabolomicsResults/sirius_curated.csv')
```
10. Check each mzml file and each database csv result file; perform post processing
```python
spec_postproc(input_dir,
             Source = "all")
```
11. combine all spectral databases for each mzml file
```python
combine_specdb(input_dir)
```
12. combine all spectral databases for all mzml file
```python
combine_allspec(input_dir)
```
13. only keep good scoring spectral database results
```python
scoring_spec(input_dir,
             spec_file = input_dir + 'MetabolomicsResults/SD_post_processed_combined_results.csv')
```
14. This function performs suspect list screening against spectal databases. The inputs can be db(str): all, gnps, mbank, hmdb, gm(gnps, mbank), hg(hmdb and gnps), hm(hmdb and mbank). It runs tanoimoto similarity score to between compounds from the results from spectral DBs and suspect list.
```python
suspectListScreening(input_dir,
                     slistcsv,
                     SpectralDB_Results = input_dir + 'MetabolomicsResults/scoredSpecDB.csv',
                     db = "all")
```
15. combine_CuratedR prioritizes in the following manner: sirius>metfrag(kegg)>gnps>mbank>metfrag(pubchem)>hmdb + Suspectlist
```python
specDB_Curation(input_dir,
                combinedx = input_dir + 'MetabolomicsResults/SpecDBvsSL.csv',
                sl = True,
                db = "all")
```
16. Combine curated results from SIRIUS, MetFrag and Spectral Databases
```python
combine_CuratedR(input_dir,
                 combinedSDBs = input_dir + 'MetabolomicsResults/curatedSDB.csv',
                 combinedSMs = input_dir + 'MetabolomicsResults/combinedSM.csv',
                 data_type = "standards")
```
17. This function is to check the vailidity of SMILES of the tentative candidate.
```python
checkSMILES_validity(input_dir,
                     resultcsv = input_dir + 'MetabolomicsResults/final_curation_without_classes.csv')
```
18. Classification function is performed for any feature which is not predicted by SIRIUS/CANOPUS. Such features have classification based on their SMILES, which are taken as input by ClassyFire to generate chemical classes. Since both CANOPUS and ClassyFire use ChemONT, so the results are comparable.
```python
classification(input_dir,
               resultcsv = input_dir + 'MetabolomicsResults/final_curation_with_validSMILES.csv')
```


## Integrate Results from GNPS Classical Molecular Networking

To analyze or compare results from GNPS Classical MN, download the Direct Cytoscape Preview/Download from Advanced Views - External Visualization. Download Cytoscape from (https://cytoscape.org/download-platforms.html). Open the downloaded .cys file in Cytoscape and download the Node Table and Edge Table in .csv format. These will be taken as input CSV files for MN Results analysis.





