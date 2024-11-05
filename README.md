## Extract Substructures (Peptide-Ligand complexes with caps and H atoms)

![Extraction workflow](extraction-how.png)
Extract fragments using input json file containing binding site information and input CIF/PDB files. 

```
python prep_src/get_substructures.py --config config.yaml 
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
              
* **substructure_complexes/** will have fragment-ligand complexes and a dictionary containing charges for complex, protein, and ligand. 
Complex charges are given in an array and the 1st and 2nd values in this array must be equal to each other (eg. complex:[-1 -1] not complex:[-1 0]).
Same applies for protein charge array (eg. protein:[-2 -2] not protein:[-1 -2])

* **minimized_fragments (or directory given with mindir)** will have minimized complexes, and amino acids and ligands in the respective complex folder.
  These structures are better candidates for Aimnet calculations since substructure_complexes doesnt have single amino acid fragments.
  Additionally some fragments can have clashes without minimization after addition of H atoms and caps.
  Minimization, however, lets us have all possible fragments (multiple amino acids and single) and reduces the possibility of a clash.
  
  There is also a dictionary for charges. Complex and protein charges are given in an array and the 1st and 2nd values in this array must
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
     RDKIT-MMFF. I apply;      

      a. Positional constraints to 

          Protein backbones (including caps): Calpha, Cbeta, C, N
          Ligand heavy atoms (I observed without constraints, ligand moves around)
   
      b. Torsional constraints to side chains of

          GLU/GLH and ASP/ASH:  
            improper CCOO for charged/neutral, and improper COOH for neutral ones
             carboxyl isnt flat after min so I apply this constraint
  
          GLN and ASN:
             improper NH2 isnt flat with MMFF, so I make sure that I get flat
       
          HIE/HID/HIP:
             ring and improper torsions are not flat with MMFF,so I make sure that I get flat 
           
          ARG:
             improper torsions are not flat with MMFF,so I make sure that I get flat        
       
      c. WAT is free to move
   
      d. Minimize with RDKIT, 500 steps with MMFF 
     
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
  For example;
        
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_ASP25-GLY26"
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_ASP25"
           "PDBID_LIG_RES_CHAIN_ASP25-GLY26/PDBID_LIG_RES_CHAIN_GLY26"
           
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_ASH25-GLY26"
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_ASH25"
           "PDBID_LIG_RES_CHAIN_ASH25-GLY26/PDBID_LIG_RES_CHAIN_GLY26"
           
           and so on

              
         
                                     


## Fetch dictionary and extract substructures using pdb ids

Using an input file containing pdb ids, we can get json file containing dictionary of binding site information. Then this json file is used to extract substructures

Please check **test/fetch_and_extract_test/**     
     

### Only fetch and do not extract substructure
We can fetch protein structure and extract binding site information which will be written into a json file (no fragment extraction):

Please check **test/fetch_test/**

## Cap proteins with ACE and NME

We can cap (ACE & NME) a pdb file or multiple pdb files.

Please check **test/capping_test/**

## Requires:

   all of the following should be installed in the conda env
   
   * ambertools
   * biopython
   * omega toolkit
   * pymol api


 
          

