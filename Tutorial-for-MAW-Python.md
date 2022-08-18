# Tutorial of MAW-Python Workflow
## Input and result directories
MAW-Python is dependent on the results obtained from MAW-R. So, the input directory must have the input .mzML file and its corresponding result folder.

### 1. Using Suspect List(in-house library) for SIRIUS <perform this before running MAW-R>
A suspect list of compounds can be used within the workflow to provide confidence in the predictions. This library is matched against results from Spectral and Compound Databases. MAW provides a function to generate the input suspect list compounds for SIRIUS. The only important information in the SuspectList.csv file should be a column with SMILES. <br>
SIRIUS requires a folder with many .tpt files which contain a fragmentation tree for each SMILES. To generate such suspect list input  (.tpt files) for SIRIUS, use the function ```slist_sirius```. This function generates a result folder /input_dir/SL_Frag.
```python
slist_sirius(input_dir = "/usr/MAW/Tutorial",
             slist_csv = "/usr/MAW/Tutorial/Suspect_List.csv", 
             substring = ["NA+", "Zn+"])
```
The substring removes the ions listed above. This function removes any double-charged molecules or wild card SMILES because as of now SIRIUS cannot process such molecules.
### 2.  MAW-R Results Post-processing
To start with MAW-Python, follow the jupyter notebook: MAW/Tutorial/Workflow_Python_Script.ipynb
```python
# import the function file
from Workflow_Python_Functions import *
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





