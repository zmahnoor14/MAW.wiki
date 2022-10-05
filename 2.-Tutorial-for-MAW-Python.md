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
1. # import the function file
from Workflow_Python_Functions import *
```
2. Define input directory.
```python
input_dir = "/usr/MAW/Tutorial"
```
#### 2.1  Spectra Results Post-processing
1. First post-processing is performed on results from Spectral Databases. For GNPS, the Compound names and SMILES need to be curated, so MAW-python uses RDKit and PubChemPy to retrieve this information. First the function ```spec_postproc``` checks whether the compound name is correct and whether a SMILES is present, if not then it uses PubChemPy to check for the SMILES. For MassBank, the InChIKey need to be converted to SMILES, which is achieved by RDKit. For HMDB, the original results only have the ID, so a sdf file is downloaded from this [link](https://hmdb.ca/downloads) to extract further information. It also removes any low scoring candidates.
```python
specdb_postprocessing = spec_postproc(input_dir = "/usr/MAW/Tutorial", 
                                      Source = "all")
```
2. Secondly, a function MCSS_for_SpecDB is defined which calculates the Maximum common Substructure from the SMILES present in all three database results. The purpose for this function is to provide a common structure present in all high scoring candidates, using RDKit.
```python
mcss_specdb_res = MCSS_for_SpecDB(input_dir = "/usr/MAW/Tutorial", Source = "all")
```
Source can be "gnps", "hmdb", "mbank" or "all". The resulting files are names with a proc.csv at the end. e.g: the post processed file for gnps_results_for_file_3M151R22ID1.csv would be gnps_results_for_file_3M151R22ID1proc.csv
#### 2.2  SIRIUS Results Post-processing
1. The first step in this case is also to post process results from SIRIUS. To do so, put a threshold of explained intensity which is recommended to be 0.9 (exp_int) and the CSI:FingerID score as a default of -150. Results from CANOPUS are also extracted with this function.
```python
compdb_postprocessing = sirius_postproc(input_dir = "/usr/MAW/Tutorial", exp_int = 0.90, csi_score = -150)
```
The result here is a csv result file for each feature in the SIRIUS folder.<br>

2. ```MCSS_for_SIRIUS``` function calculates the MCSS for the top candidates.
```python
mcss_compdb_res = MCSS_for_SIRIUS(input_dir = "/usr/MAW/Tutorial")
```
### 3.  Candidate Selection

### 4. Classification

### 5. Further Post-processing

17. This function is to check the validity of SMILES of the tentative candidate.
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





