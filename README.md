## Extract Substructures (Peptide-Ligand complexes with caps and H atoms)

![Extraction workflow](extraction-how.png)

```
python prep_src/get_substructures.py --json test.json --indir mmcif_files 
```
or more detailed with

```        
python ../../prep_src/get_substructures.py --intype cif --json test.json --indir mmcif_files \
       --outdir cif_extract_final_results --log extract_from_cif.log
```
or
```
python ../../prep_src/get_substructures.py --intype pdb --json test.json --indir pdb_files \
       --outdir pdb_extract_final_results --log extract_from_pdb.log
```
outputs will be under final_substructures (or directory given with --outdir) which will have following subfolders

            
* **binding_site_pdbs/**      will have extracted substructures without H atoms
              
* **substructures/**          will have protein fragments (pdb) and ligand (sdf)
              
* **substructure_complexes/** will have fragment-ligand complexes (sdf) and a dictionary containing charges for complex, protein, and ligand. 
Complex charges are given in an array and the 1st and 2nd values in this array must be equal to each other (eg. complex:[-1 -1] not complex:[-1 0]).
Same applies for protein charge array (eg. protein:[-2 -2] not protein:[-1 -2]) 
                                     
* Currently can handle structure that doesnt have any unnatural amino acid such as selenomethionine (MSE), so stick to structures that doesnt have them

* Structures that have covalently bound ligands cannot be handled since their preparation will require parametrization for ambertools. 
So stick to ligands that are not bound covalently. 

* Right now I have a list of pdb structures that has covalent ligands (covalent_ligands.txt). This list contains only some of the identified structures and so far from complete.
If you find any, you can update this file to make sure the pdb structure is skipped.

## Fetch dictionary and extract substructures using pdb ids

Using an input file containing pdb ids, we can get json file containing dictionary of binding site information. Then this json file is used to extract substructures

```
python ../../prep_src/get_substructures.py --run site --infile pdbids.txt \
       --opdbdir mmcif_files --ojson sites.json --cctype organic \
       --outdir cif_extract_final_results --log extract_from_cif.log
```
**--cctype** can be:
   * organic &rarr; ligands can be organic, active site residues can be natural amino acids
   * ion &rarr; ligands can be ions, active site residues can be natural amino acids
   * peptide &rarr; ligands can be peptide-like molecules (eg. MSE), active site residues can be natural amino acids
   * all &rarr; ligands can be anything

     **Currently tested only organic option**
     
     The chemical names are obtained from chemical component dictionary for PDB (under prep_src/pdbx_types_chemical_components_dict).
     These dictionaries also have information if Aimnet2 can handle them.
     
     

### Only fetch and do not extract substructure
```
python ../../prep_src/get_substructures.py --run fetch --infile pdbids.txt \
       --opdbdir mmcif_files --ojson sites.json --cctype organic
```

## Cap proteins with ACE and NME
Run as:
```
python ../../prep_src/get_substructures.py --run cap --inpdb 1bir.pdb
```

## Requires:

   all of the following should be installed in the conda env
   
   * ambertools
   * biopython
   * omega toolkit
   * pymol api


 
          

