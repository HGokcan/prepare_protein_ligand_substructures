import sys,os
import numpy as np
import json
import pickle
from openbabel import pybel
import random
import datetime


def generate_random_string():
    """Generates a random string of length n using date and time."""
    now = datetime.datetime.now()
    # Convert the date and time to a string
    string = now.strftime("%Y%m%d%H%M%S%f")
    # Use the string to seed the random number generator
    random.seed(string)
    # Generate a random string of length n
    characters = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
    
    random_string=''
    n=15
    for i in range(3):
        result = "".join(random.choice(characters) for i in range(n))
        if(i==0): random_string=result
        else: random_string=random_string+'-'+result
    return random_string
    
    
#obtained and modified from
#Auto3D :https://github.com/isayevlab/Auto3D_pkg/blob/main/src/Auto3D/utils.py
class check_clashes():
    def __init__(self,babel_mol):

       self.in_mol=babel_mol
     
    def get_connectivity(self):
        
        obmol = self.in_mol.OBMol
        res=[r for r in pybel.ob.OBResidueIter(obmol)]
        prev_C=[]
        connectivity=[]
        
        mySG=[]
        for i,r in enumerate(res):
            myN=[a.GetIdx() for a in pybel.ob.OBResidueAtomIter(r) if r.GetAtomID(a).strip()=='N']
            myC=[a.GetIdx() for a in pybel.ob.OBResidueAtomIter(r) if r.GetAtomID(a).strip()=='C']
            #print(r.GetName())
            if(r.GetName()=='CYX'):
               SG=[a.GetIdx() for a in pybel.ob.OBResidueAtomIter(r) if r.GetAtomID(a).strip()=='SG']
               mySG.extend(SG)

            if(i>0 and len(myN)>0 and len(prev_C)>0):
                conn1=[myN[0],prev_C[0]]
                connectivity.extend(conn1)
                  
            prev_C=myC
            
        #print('mySG',mySG)  
        #print('connectivity',connectivity)  
        return connectivity,mySG
        
    def check_clash(self):
       """Check if there is a new bond formed or a bond broken in the molecule"""
       # Initialize UFF bond radii (Rappe et al. JACS 1992)
       # Units of angstroms 
       # These radii neglect the bond-order and electronegativity corrections in the original paper. Where several values exist for the same atom, the largest was used. 
       Radii = {1:0.354, 
                5:0.838, 6:0.757, 7:0.700,  8:0.658,  9:0.668,
                14:1.117, 15:1.117, 16:1.064, 17:1.044,
                32: 1.197, 33:1.211, 34:1.190, 35:1.192,
                51:1.407, 52:1.386,  53:1.382}
      
      
       
       bb_con,mySG=self.get_connectivity()
       atoms=[a for a in self.in_mol.atoms]
       
       have_clash=False
       
       n = len(atoms)
       for i in range(n):
           atom_i = atoms[i]
           atom_i_idx = atom_i.idx
           atomic_num_i = atom_i.atomicnum 
           pos_i = atom_i.coords 
           res_i = atom_i.residue.name.strip()+str(atom_i.residue.idx)#atom_i.residue #.name
           #print(res_i,bb_con)
           
           for j in range(i+1, n, 1):
      
               atom_j = atoms[j]
               
               res_j = atom_j.residue.name.strip()+str(atom_j.residue.idx)#atom_j.residue #.name
               
               if(res_i!=res_j):
                 atom_j_idx = atom_j.idx
                 atomic_num_j = atom_j.atomicnum 
                 pos_j = atom_j.coords

                 #if((res_i=='GOL3' or res_j=='GOL3')):
                 #      print(res_i,res_j,atom_i_idx,atom_j_idx,bb_con)
                       
                 if((atom_i_idx not in bb_con) and 
                    (atom_j_idx not in bb_con)):
                    
                    if(len(mySG)>1):
                       if(atom_i_idx not in mySG and atom_j_idx not in mySG): 
                          reference_length = Radii[atomic_num_i] + Radii[atomic_num_j]
                          dist = np.linalg.norm(np.array(pos_i) - np.array(pos_j))
                          if dist < reference_length * 1.1:
                             #print(res_i,res_j,dist,reference_length)
                             have_clash=True
                                                     
                    else:   
                       reference_length = Radii[atomic_num_i] + Radii[atomic_num_j]
                       dist = np.linalg.norm(np.array(pos_i) - np.array(pos_j))
                       if dist < reference_length * 1.1:
                           #print(res_i,res_j,dist,reference_length)
                           have_clash=True
                       
       return have_clash
       

class generate_dataset():

    def __init__(self,path,jsonin,outfile,print_info=True):

       self.jsonf=path+jsonin
       self.path=path
       self.outfile=outfile
       #self.outdicts is a list of dicts for structures containing
       #   1AA, 2AA, 3AA, 4AA, 5AA, 6AA and more
       self.outdicts=[dict(),dict(),dict(),dict(),dict(),dict()]
       self.print_info=print_info
       
       with open(self.jsonf) as json_file:
           self.json_data = json.load(json_file)      
           
             

    def save_json(self):     
       outname=self.outfile.split('/')[-1]
       for i,_dict in enumerate(self.outdicts):
           if(len(_dict.keys())>0):
              outn=str(i+1)+'AA_'+outname
              if(i==5):
                 outn=str(i+1)+'AA_and_more_'+outname
                 
              outf=self.outfile.replace(outname,outn)
              with open(outf, "w") as outfile: 
                   json.dump(_dict, outfile, ensure_ascii=True, indent=4, 
                            separators=(',', ': '),sort_keys=False)
                            
    def save_pickle(self):
       outname=self.outfile.split('/')[-1]
       for i,_dict in enumerate(self.outdicts):
           if(len(_dict.keys())>0):
              outn=str(i+1)+'AA_'+outname
              if(i==5):
                 outn=str(i+1)+'AA_and_more_'+outname
              outf=self.outfile.replace(outname,outn)       
              with open(outf, 'wb') as handle:
                   pickle.dump(_dict, handle, protocol=pickle.HIGHEST_PROTOCOL)
                            
    def print_key_info(self):
       # Load data (deserialize)
       with open(self.outfile, 'rb') as handle:
           unserialized_data = pickle.load(handle)
       
       #print(json.dumps(unserialized_data,sort_keys=False, indent=4))
       print('\n',file=sys.stdout , flush=True)
       print('Keys in the dictionary that is written in pickle file',file=sys.stdout , flush=True)
       for k,v in  unserialized_data.items():
           print('%s'%(k),file=sys.stdout , flush=True)
           for k1,v1 in v.items():
              print('  %s'%(k1),file=sys.stdout , flush=True)
              for k2,v2 in v1.items():
                  print('     - %s'%(k2),file=sys.stdout , flush=True)
           
     
    def outdict_idx(self,reslist):
        resids=[r for r in reslist if (r!='ACE' and r!='NME')]
        if(len(resids)==1): mydict=self.outdicts[0]
        elif(len(resids)==2): mydict=self.outdicts[1]
        elif(len(resids)==3): mydict=self.outdicts[2]
        elif(len(resids)==4): mydict=self.outdicts[3]
        elif(len(resids)==5): mydict=self.outdicts[4]
        else: mydict=self.outdicts[5]
        
        #print(len(resids))
        return mydict
        
                                                                                  
    def run(self):

       
       for k,v in self.json_data.items():
          comp_file=self.path+ k+'_complex.pdb'
          prot_file=self.path+ k+'_protein.pdb'
          lig_file =self.path+ k+'_ligand.sdf'
          
          comp_chg=v['complex']
          prot_chg=v['protein']
          lig_chg=v['ligand']
      
          if( (comp_chg[0]==comp_chg[1]) and 
              (prot_chg[0]==prot_chg[1]) ):
              
              PLcomplex = list(pybel.readfile('pdb', comp_file))[0]
              compl_coord = [a.coords for a in PLcomplex.atoms]
              compl_numb = [a.atomicnum for a in PLcomplex.atoms]
              rnames=[a.residue.name for a in PLcomplex.atoms]
              comp_atom_residues=rnames
              """
              ridx=[a.residue.idx for a in PLcomplex.atoms]
              uniqres=dict()
              for i,idx in enumerate(ridx): uniqres[idx]=rnames[i]
              comp_residues = [value for value in uniqres.values()]
              """
              
                      
              protein = list(pybel.readfile('pdb', prot_file))[0]
              prot_coord = [a.coords for a in protein.atoms]
              prot_numb = [a.atomicnum for a in protein.atoms]
              rnames=[a.residue.name for a in protein.atoms]
              prot_atom_residues=rnames
              """
              ridx=[a.residue.idx for a in protein.atoms]
              uniqres=dict()
              for i,idx in enumerate(ridx): uniqres[idx]=rnames[i]
              prot_residues = [value for value in uniqres.values()]
              
              """
              obmol = protein.OBMol
              prot_residues=[r.GetName() for r in pybel.ob.OBResidueIter(obmol)]            
      
              ligand = list(pybel.readfile('sdf', lig_file))[0]
              lig_coord = [a.coords for a in ligand.atoms]
              lig_numb = [a.atomicnum for a in ligand.atoms]
              
              checker=check_clashes(PLcomplex)
              PL_clash=checker.check_clash()
              
              #print(k,PL_clash)
              if(not PL_clash):           
              #if(PL_clash):
                 current_dict=self.outdict_idx(prot_residues)

                 mydict=dict() 
                 
                 ligdict=dict()
                 ligdict['charge']=lig_chg
                 ligdict['atomic_numbers']=lig_numb
                 ligdict['coord']=lig_coord
                 ligdict['sdf_file']=lig_file
                 mydict['ligand']=ligdict
      
                 protdict=dict()
                 protdict['charge']=prot_chg[0]
                 protdict['atomic_numbers']=prot_numb
                 protdict['coord']=prot_coord
                 protdict['atom_residues']=prot_atom_residues
                 protdict['residues']=prot_residues
                 protdict['pdb_file']=prot_file
                 mydict['protein']=protdict
      
                 """
                 compdict=dict()
                 compdict['charge']=comp_chg
                 compdict['atomic_numbers']=compl_numb
                 compdict['coord']=compl_coord
                 compdict['atom_residues']=comp_atom_residues
                 mydict['complex']=compdict
                 """
                 mykey=generate_random_string()                      
                 #self.outdict[mykey]=mydict  
                 current_dict[mykey]=mydict  
  

       if(self.outfile.split('.')[-1]=='json'):  
           print('Saving output to: #AA_%s'%(self.outfile),file=sys.stdout , flush=True)    
           self.save_json()
       else:
          if(self.outfile.split('.')[-1]!='pickle'):
             myfname=self.outfile.split('.')[0] 
             self.outfile=myfname+'.pickle'
          
          print('Saving output to: #AA_%s'%(self.outfile),file=sys.stdout , flush=True)   
          self.save_pickle()
       
       if self.print_info:
          self.print_key_info()
       
  
"""    
path='/Users/gokcan/Documents/GitRepos/prepare_protein_ligand_substructures/test/extract_test/cif_extract_final_results/minimized_fragments/'
jsonin='minimized_fragments_charges.json'
jsonout='fragments.json'
"""

"""
path='/data/hati/binding_site_extraction/protein_organics_aimnet_defined_batch_60/minimized_fragments_batch_60/'
jsonin='minimized_fragments_batch_60_charges.json'
jsonout='minimized_fragments_batch_60.pickle'
"""

"""
generator=generate_dataset(path,jsonin,jsonout,print_info=False)
generator.run()
"""

  



    
  
