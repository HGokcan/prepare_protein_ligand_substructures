import json
import sys,os
import numpy as np
import pdbecif.mmcif_io as mmcif
from openbabel import pybel

aimnet_atoms=["1", "5", "6", "7", "8", "9", "14", "15", "16", "17", "33", "34", "35", "53"]
#from https://www.wwpdb.org/data/ccd
#downloaded Chemical Component Dictionary --> chemical_components_dict.cif
cifin="chemical_components_dict.cif" 
#cifin="tmp.cif" 
cfr = mmcif.CifFileReader(input='data')
cif_dictionary=cfr.read(cifin, output='cif_dictionary')


hetais=dict()
hetains=dict()
atomps=dict()

for mol,vals in cif_dictionary.items():
    
    #Get smiles and identify if Aimnet can handle it
    
    try:
       #indices of canonical smiles    
       dtype=[i for i,x in enumerate(vals['_pdbx_chem_comp_descriptor']['type']) if x=='SMILES_CANONICAL']
       
       #corresponding program, will give index of the smiles we want  
       try:
          smile_idx=[i for i,x in enumerate(vals['_pdbx_chem_comp_descriptor']['program']) if x=='OpenEye OEToolkits' and i in dtype][0]
          smikey='OEToolkit_SMILES_CANONICAL'
       except:
          try:
             smile_idx=[i for i,x in enumerate(vals['_pdbx_chem_comp_descriptor']['program']) if x=='CACTVS' and i in dtype][0]
             smikey='CACTVS_SMILES_CANONICAL'
          except:
             smile_idx=None
             smikey=None  
             
    except:
       smikey=None
       
    if(smikey is not None):
       smi=vals['_pdbx_chem_comp_descriptor']['descriptor'][smile_idx]
       try:
          mol=pybel.readstring("smi", smi)
          atoms=[str(a.atomicnum) for a in mol.atoms]
          diff_atoms = list(set(atoms) - set(aimnet_atoms))
          if(len(list(set(atoms) - set(aimnet_atoms)))!=0): aimnet_defined=False
          else: aimnet_defined=True
       except:
          aimnet_defined=False
                       

      
    pdbx_type=vals['_chem_comp']['pdbx_type']
    chemid=vals['_chem_comp']['id']
    name=vals['_chem_comp']['name']
    formula=vals['_chem_comp']['formula']
    chg=vals['_chem_comp']['pdbx_formal_charge']

    cdict=dict()
    cdict['name']=name
    cdict['formula']=formula
    cdict['pdbx_formal_charge']=chg  
    
    if(smikey is not None):
       cdict[smikey]=smi
       cdict['aimnet_defined']=aimnet_defined    
    else:
       cdict['SMILES_CANONICAL']=None
       cdict['aimnet_defined']=False
       
    if(pdbx_type.strip()=='HETAI'):
       hetais[chemid]=cdict          
    elif(pdbx_type.strip()=='HETAIN'):
       hetains[chemid]=cdict
    elif(pdbx_type.strip()=='ATOMP'):
       atomps[chemid]=cdict
              
fileToSave='pdbx_type_HETAI.json'
with open(fileToSave, "w") as outfile: 
    json.dump(hetais, outfile, ensure_ascii=True, indent=4, sort_keys=False)
    
fileToSave='pdbx_type_HETAIN.json'
with open(fileToSave, "w") as outfile: 
    json.dump(hetains, outfile, ensure_ascii=True, indent=4, sort_keys=False)
    
fileToSave='pdbx_type_ATOMP.json'
with open(fileToSave, "w") as outfile: 
    json.dump(atomps, outfile, ensure_ascii=True, indent=4, sort_keys=False)
    
    
    