> [!WARNING]
> **THIS REPO IS CURRENTLY UNDER DEVELOPMENT.**
> APIs, file formats and results may change without notice, and parts of the code have not yet been fully tested or validated. Use it at your own discretion, and check results carefully before relying on them in production or published work.
> 
## How To Use This Repo

  **To generate a database of fragments and energies**
  
        1. First extract substructures using the binding site information within the json files 
           (we already have these json files, but if you dont you can use fetch&extract option)
           
        2. Then perform sanity check and prepare dataset in pickle/json format using the 
           minimized fragments we obtained at step 1
           
        3. Then compute energies using the pickle file we generated at step 2

  There are additional options for personal use such as fetching binding site information or capping.

 ## Fetch dictionary and extract substructures using pdb ids

Using an input file containing pdb ids, we can get json file containing dictionary of binding site information. Then this json file is used to extract substructures

```python prep_src/run.py --config fetch.yaml```

using the following config file fetch.yaml

```
runtype: 'fetch' #run type
infile: pdbids.txt #input with pdbids
outpdbdir: mmcif_files #output directory for fetching
outjson: sites.json #output json file for binding site information
cctype: 'organic' #only organic ligands
logfile: 'fetch.log'
protonate: True
debug: False
```

Please check **test/fetch_and_extract_test/**   

## Requires:

in .bashrc (or .bash_profile)

      replace PATH_TO_OMEGA_LICENSE with your path
         export OE_LICENSE=PATH_TO_OMEGA_LICENSE/oe_license.txt

         export OMP_NUM_THREADS=1
         export OMP_MAX_ACTIVE_LEVELS=1
         export OMP_STACKSIZE=4G
         ulimit -s unlimited

      source .bashrc

Create conda env and install pkgs

     conda create -n "binding" python=3.10  
     conda activate binding

     mamba install conda-forge::pymol-open-source
     mamba install conda-forge::ambertools
     mamba install conda-forge::parmed
     mamba install conda-forge::ase
     mamba install qcelemental
     mamba install xtb-python
     mamba install conda-forge::biopython
     mamba install conda-forge::rdkit
     mamba install -c openeye openeye-toolkits
     mamba install anaconda::pyyaml
     mamba install anaconda::requests
     mamba install conda-forge::openbabel

        
     
Since we can compute energies using aimnet models we also need

     mamba install conda-forge::psutil
     
     example (cuda): 
        mamba install pytorch torchvision torchaudio pytorch-cuda=11.8 -c pytorch -c nvidia

     
## Extract Substructures (Peptide-Ligand complexes with caps and H atoms)

![Extraction workflow](extraction-how.png)
Extract fragments using input json file containing binding site information and input CIF/PDB files. 

```
python prep_src/run.py --config config.yaml 
```
Please check folder **test/extract_test/** for more details.

* Currently can handle structure that doesnt have any unnatural amino acid such as selenomethionine (MSE), so stick to structures that doesnt have them

* Structures that have covalently bound ligands cannot be handled since their preparation will require parametrization for ambertools. 
So stick to ligands that are not bound covalently. 

* Right now I have a list of pdb structures that has covalent ligands (covalent_ligands.txt). This list contains only some of the identified structures and so far from complete.
If you find any, you can update this file to make sure the pdb structure is skipped.

* **cctype** can be:
   * organic &rarr; ligands can be organic, active site residues can be natural amino acids
   * ion &rarr; ligands can be ions, active site residues can be natural amino acids
   * peptide &rarr; ligands can be peptide-like molecules (eg. MSE), active site residues can be natural amino acids
   * all &rarr; ligands can be anything

     **Currently tested only organic option**
     
     The chemical names are obtained from chemical component dictionary for PDB (under prep_src/pdbx_types_chemical_components_dict).
     These dictionaries also have information if Aimnet2 can handle them.
     

**Outputs will be under final_substructures (or directory given with outdir) which will have following subfolders**

            
* **binding_site_pdbs/**      will have extracted substructures without H atoms
              
* **substructures/**          will have protein fragments (pdb) and ligand (sdf)

* **minimized_fragments (or directory given with mindir)** will have minimized complexes, and amino acids and ligands in their respective complex folder.
  
  <ins>These structures are candidates for Aimnet calculations</ins>. After minimization, which removes possible steric clashes,
  a re-fragmentation is formed using minimized structures to get smaller single amino acid fragments, 
  All minimizations are performed with **GFN-FF**. User's should make sure to add the following lines into their  /.bash_profile (or /.bashrc) to prevent
  segmentation fault with **XTB** when number of threads are large etc.

       export OMP_NUM_THREADS=1
       export OMP_MAX_ACTIVE_LEVELS=1
       export OMP_STACKSIZE=4G
       ulimit -s unlimited
  
  <ins>This folder will also have a dictionary for charges</ins>. Complex and protein charges are given in an array and the 1st and 2nd values in this array must
  be equal to each other (eg. should be  complex:[-1 -1] not complex:[-1 0], or should be protein:[-2 -2] not protein:[-1 -2]).
  The main keys in this dictionary will point to the folder/structure_name which will make it easier to match keys with files.
  
  ![fragmentation after min workflow](min-fragment-how.png)
  
  **1.** Lets say binding site residues are
     
      ASP25-GLY26  PHE70-ALA71-VAL72
      These will first generate 3 fragments
         fragment 1: ASP25-GLY26
         fragment 2: ASH25-GLY26
         fragment 3: PHE70-ALA71-VAL72
       
     After fragments are generated, I perform minimization with 
     GFN-FF with XTB/ASE (fmax=0.1). I apply positional constraints to 

          a. Protein backbones (including caps): Calpha, Cbeta, C
          b. Ligand heavy atoms (I observed without constraints, ligand can move around)
  
  
  **2.** Using minimized complexes, I split them into single amino acids
  
       fragment 1: ASP25-GLY26 (parent fragment)
                   i.  ASP25 (child fragment)
                   ii. GLY26 (child fragment)
                   
       fragment 2: ASH25-GLY26 (parent fragment)
                   i.  ASH25 (child fragment)
                   ii. GLY26 (child fragment)
                                     
       fragment 3: PHE70-ALA71-VAL72  (parent fragment)
                   i.  PHE70 (child fragment)
                   ii. ALA71 (child fragment)   
                  iii. VAL72 (child fragment)  
       
  As you can see we have GLY26 both from fragment 1&2. Since these 
  can have different conformation due to minimization with different protonation states of ASP,
  I keep both of them. 
  To ensure that, I generate folders per parent fragment and put any structure
  that corresponds to it (parent and childeren) under it. Such as
  
           PDBID_LIG_RES_CHAIN_ASP25-GLY26/
                All the following are obtained from parent fragment
                   PDBID_LIG_RES_CHAIN_ASP25-GLY26 complex
  
                -PDBID_LIG_RES_CHAIN_ASP25-GLY26 (complex, protein, ligand) (parent)
                -PDBID_LIG_RES_CHAIN_ASP25 (complex, protein, ligand) (child)
                -PDBID_LIG_RES_CHAIN_GLY26 (complex, protein, ligand) (child)

           PDBID_LIG_RES_CHAIN_ASH25-GLY26/
                All the following are obtained from parent fragment
                   PDBID_LIG_RES_CHAIN_ASH25-GLY26 complex
  
                -PDBID_LIG_RES_CHAIN_ASH25-GLY26 (complex, protein, ligand) (parent)
                -PDBID_LIG_RES_CHAIN_ASH25 (complex, protein, ligand) (child)
                -PDBID_LIG_RES_CHAIN_GLY26 (complex, protein, ligand) (child)
  
       
  As a result the charge dictionary keys also involve the directory.
  For example dictionary will have the following format;
        
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_ASP25-GLY26":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           },
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_ASP25":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           },
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_GLY26":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           },
           
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_ASH25-GLY26":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           },
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_ASH25":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           },
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_GLY26":{
                  "complex": [chg1,chg2],
                  "protein": [chg1,chg2],
                  "ligand": chg
           }
           
           and so on
     

## Only fetch and do not extract substructure
We can fetch protein structure and extract binding site information which will be written into a json file (no fragment extraction):

Please check **test/fetch_test/**

## Sanity check and preparing dataset in pickle/json format

This option will check if there is a clash between atoms of protein-ligand complex
then generated a dictionary that has charge, atomic numbers, coordinates, residues etc for ligand and protein pairs.

For an example use, check **/test/sanity_and_get_dataset**

Keys of dictionary are generated randomly using date & time. Normally they can correspond to complex name but 
this helps us preventing long/duplicate keys etc.

Dictionary will have the following format.

   
           "slK353uYDRJ1icQ-PpFXEQzQiEYTTZl-Vi5O7fwf6CIRQaU":  
           { 
               "ligand": {
                  "charge": 0,                    #charge of ligand
                  "atomic_numbers": [],           #list of atomic numbers of atoms
                  "coord": [[x,y,z],[x,y,z],...], #coordinates of atoms  
                  "sdf_file": "path_to_sdf_file" 
               },
               "protein": {
                  "charge": 0,                    #charge of protein
                  "atomic_numbers": [],           #list of atomic numbers of atoms
                  "coord": [[x,y,z],[x,y,z],...], #coordinates of atoms  
                  "atom_residues": [],            #residue name of each atom (which residue each atom belongs to)
                  "residues": [],                 #residues within the protein, 
                  "pdb_file": "path_to_pdb_file"
               }
           },
    
## Running AIMNET 

* **After we performed sanity check, and generated pickle file containing our data**, we can use AIMNET to compute energies.

* Currently we can use **b973c** and **wb97m** gas models. 

* Energies are computed with each model in the original ensemble; meaning that for each molecule we will have 4 different energies. 

* In the original pickle file we only have **ligand** and **protein** information. Using these we also generate **protein-ligand complex**. Energies for this complex is also computed.

* Since we compute the complex energies, we also compute **protein-ligand interaction energies**.

* After these calculations, the original dictionary (the one in the pickle file) is updated to have all the computed energies (in hartrees), and standard deviation (in kcal/mol).

* Please check **test/enegy_calculation/** for example runs.

* Final dataset will have the following format

       "slK353uYDRJ1icQ-PpFXEQzQiEYTTZl-Vi5O7fwf6CIRQaU":  
       { 
           "ligand": {
              "charge": 0,                    #charge of ligand
              "atomic_numbers": [],           #list of atomic numbers of atoms
              "coord": [[x,y,z],[x,y,z],...], #coordinates of atoms  
              "sdf_file": "path_to_sdf_file" 
              "E0": -344.6240614702229,       #energy with model 0
              "E1": -344.62295781812344,      #energy with model 1
              "E2": -344.62291650484434,      #energy with model 2
              "E3": -344.62325443679566,      #energy with model 3
              "std_kcal": 0.2885942322932625  #standard deviation
           },
           "protein": {
              "charge": 0,                    #charge of protein
              "atomic_numbers": [],           #list of atomic numbers of atoms
              "coord": [[x,y,z],[x,y,z],...], #coordinates of atoms  
              "atom_residues": [],            #residue name of each atom (which residue each atom belongs to)
              "residues": [],                 #residues within the protein, 
              "pdb_file": "path_to_pdb_file"
              "E0": -1214.3889433452816,      #energy with model 0
              "E1": -1214.3879118959853,      #energy with model 1
              "E2": -1214.3868525583025,      #energy with model 2
              "E3": -1214.3890448514612,      #energy with model 3
              "std_kcal": 0.5581293826491056  #standard deviation   
           },
           "complex": {
              "E0": -1559.0177613019425,      #energy with model 0
              "E1": -1559.0142002053683,      #energy with model 1
              "E2": -1559.0113728127653,      #energy with model 2
              "E3": -1559.0159654612726,      #energy with model 3
              "std_kcal": 1.4793302379490145  #standard deviation
           },
           "interaction": {
              "E0": -0.004756486438054708,    #energy with model 0
              "E1": -0.0033304912594758207,   #energy with model 1
              "E2": -0.0016037496184253541,   #energy with model 2
              "E3": -0.003666173015744789,    #energy with model 3
              "std_kcal": 0.710464654024432   #standard deviation
           }           
       },

## Cap proteins with ACE and NME

We can cap (ACE & NME) a pdb file or multiple pdb files.

Please check **test/capping_test/**




 
          

