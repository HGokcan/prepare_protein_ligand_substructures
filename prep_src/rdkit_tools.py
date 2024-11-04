import sys,os,shutil
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers

import warnings
warnings.filterwarnings("ignore")

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']

class rdkit_tools():
    def __init__(self, inpdb=None, ligsdf=None,
                 maxIts=500,
                 maxDispl=0.0,
                 forceConstant=1.e4,
                 prevdir='substructures',
                 debug=False):
                       
        self.inpdb=inpdb
        self.ligsdf=ligsdf
        self.maxIts=maxIts
        self.maxDispl=maxDispl
        self.forceConstant=forceConstant
        
        if(inpdb is not None):
            self.prot=Chem.MolFromPDBFile(inpdb, removeHs=False)
            self.minpdb=inpdb.split('.')[0]+'_complex.pdb'  
        else:
            self.prot=None
            print('RDKIT cannot read %s'%(prevdir+'/'+inpdb.split('/')[-1]))

        if(ligsdf is not None):
             suppl = Chem.SDMolSupplier(ligsdf,removeHs=False)
             self.lig=suppl[0]
             #self.lig=Chem.MolFromPDBFile(ligsdf, removeHs=False)
             
             self.lign=ligsdf.split('/')[-1].split('_')[1]      #ligand 3-letter name
             self.ligr=int(ligsdf.split('/')[-1].split('_')[2]) #ligand residue number
             self.ligch=ligsdf.split('/')[-1].split('_')[3]     #ligand chain id

        else:
            self.lig=None   
            self.lign='UNL'    
            self.ligr=1
            self.ligch='A'
            print('RDKIT cannot read %s'%(prevdir+'/'+ligsdf.split('/')[-1]))
             
         
        self.PLcomplex=None                 
        if(self.prot is not None and self.lig is not None):
           mol=Chem.rdmolops.CombineMols(self.prot,self.lig)
           mymol=Chem.MolToPDBBlock(mol)
           self.PLcomplex=Chem.MolFromPDBBlock(mymol, removeHs=False) #Chem.rdmolops.CombineMols(self.prot,self.lig) 
           
           if(self.PLcomplex is not None):
              for i,atom in enumerate(self.PLcomplex.GetAtoms()):
                  rn=atom.GetPDBResidueInfo().GetResidueName()
                  if(rn.strip() not in full_protein_residues):
                     atom.GetPDBResidueInfo().SetResidueName(self.lign)
                     atom.GetPDBResidueInfo().SetResidueNumber(self.ligr)
                     atom.GetPDBResidueInfo().SetChainId(self.ligch) 
              
           
           else:
              print('RDKIT cannot combine %s and %s'%(prevdir+'/'+inpdb.split('/')[-1],prevdir+'/'+ligsdf.split('/')[-1]))
              os.remove(inpdb)
              os.remove(ligsdf)
              
              
                    
    

    def get_pos_fix_idx(self,pr,rn,an):
    
       if(  rn.strip() in full_protein_residues and
           (pr.strip()=='CA' or pr.strip()=='C' or 
            pr.strip()=='CB' or pr.strip()=='N') ):
        
          return True
       
       elif ( rn.strip() not in full_protein_residues and an!=1):   
          return True
    
       else:
          return False  

    def get_his_hd2(self,i,pr,rn,in_idx):
        his1=['ND1','CG','CD2','HD2']
        in_idx.append(i)
        if(len(in_idx)==4): 
            a1=int(in_idx[0])
            a2=int(in_idx[1])
            a3=int(in_idx[2])
            a4=int(in_idx[3])
    
            deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
            #print(rn,pr,in_idx,deg)
            in_idx.append(float(deg))     
        return in_idx  
                              
    def get_oed_idx(self,i,pr,rn,in_idx):
       
        glun=['CG','CD','OE1','OE2']
        aspn=['CB','CG','OD1','OD2']
        glnn=['OE1','CD','NE2','HE21']
        asnn=['OD1','CG','ND2','HD21']
    
        his1=['CG','ND1','CE1','NE2']
        hisn=['HIS','HIE','HID','HIP']
        
        if ( (rn.strip()=='GLU' or rn.strip()=='GLH') and
              pr.strip() in glun ):
             
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg))    
                    
        elif ( (rn.strip()=='ASP' or rn.strip()=='ASH') and
              pr.strip() in aspn ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
              
        elif ( rn.strip()=='ASN' and pr.strip() in asnn ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
                
        elif ( rn.strip()=='GLN' and pr.strip() in glnn ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
        
        elif ( rn.strip() in hisn and pr.strip() in his1 ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 

                                
        return in_idx

    def get_oedh_idx(self,i,pr,rn,in_idx):
    
        glun=['CD','OE1','OE2','HE1','HE2']
        aspn=['CG','OD1','OD2','HD1','HD2']
        glnn=['OE1','CD','NE2','HE22']
        asnn=['OD1','CG','ND2','HD22']
        hisn=['HIS','HIE','HID','HIP']
        his2=['CG','CD2','NE2','CE1']
            
        if(rn.strip()=='GLH' and pr.strip() in glun):
           in_idx.append(i)     
           if(len(in_idx)==4): 
              a1=int(in_idx[0])
              a2=int(in_idx[1])
              a3=int(in_idx[2])
              a4=int(in_idx[3])
        
              deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
              #print(rn,pr,in_idx,deg)
              in_idx.append(float(deg))
    
        elif(rn.strip()=='ASH' and pr.strip() in aspn):
           in_idx.append(i)     
           if(len(in_idx)==4): 
              a1=int(in_idx[0])
              a2=int(in_idx[1])
              a3=int(in_idx[2])
              a4=int(in_idx[3])
        
              deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
              #print(rn,pr,in_idx,deg)
              in_idx.append(float(deg))

        elif ( rn.strip()=='ASN' and pr.strip() in asnn ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
                
        elif ( rn.strip()=='GLN' and pr.strip() in glnn ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
                
        elif ( rn.strip() in hisn and pr.strip() in his2 ):
              
             in_idx.append(i)
             if(len(in_idx)==4): 
                a1=int(in_idx[0])
                a2=int(in_idx[1])
                a3=int(in_idx[2])
                a4=int(in_idx[3])
        
                deg=Chem.rdMolTransforms.GetDihedralDeg(self.PLcomplex.GetConformer(0),a1,a2,a3,a4)
                #print(rn,pr,in_idx,deg)
                in_idx.append(float(deg)) 
                          
        return in_idx
     
    def get_fix_indices(self):
    
       fix_pos_indices=[]
       fix_tor_indices=[]
       oed_idx=[]
       oedh_idx=[]
       his_hd2_idx=[]  
   
       hisn=['HIS','HIE','HID','HIP']
       
       for i,atom in enumerate(self.PLcomplex.GetAtoms()):
           pr=atom.GetPDBResidueInfo().GetName()
           rn=atom.GetPDBResidueInfo().GetResidueName()
           an=atom.GetAtomicNum()
           
           if(self.get_pos_fix_idx(pr,rn,an)): fix_pos_indices.append(i)
        
           if( rn.strip()=='GLU' or rn.strip()=='GLH' ):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]  
               if(rn.strip()=='GLH'):
                  oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
                  if(len(oedh_idx)==5):
                     fix_tor_indices.append(oedh_idx)
                     oedh_idx=[]    
                   
           if( rn.strip()=='ASP' or rn.strip()=='ASH' ):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]  
               if(rn.strip()=='ASH'):
                  oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
                  if(len(oedh_idx)==5):
                     fix_tor_indices.append(oedh_idx)
                     oedh_idx=[]    

           if( rn.strip()=='ASN'):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
           
           if( rn.strip()=='GLN'):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
           
           if( rn.strip() in hisn):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
                   
               his_hd2_idx=self.get_his_hd2(i,pr,rn,his_hd2_idx)    
               if(len(his_hd2_idx)==5):
                   fix_tor_indices.append(his_hd2_idx)
                   his_hd2_idx=[]  
                  
       return fix_pos_indices,fix_tor_indices
    
    def minimize_mmff(self,pos_indices=[],tor_indices=[]):
    
        mp = rdForceFieldHelpers.MMFFGetMoleculeProperties(self.PLcomplex)
        ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(self.PLcomplex, mp,ignoreInterfragInteractions=False)
        #apply positional constraints
        for i in pos_indices:
            ff.MMFFAddPositionConstraint(i, self.maxDispl, self.forceConstant)
            
        #apply torsional constraints
        for x in tor_indices:
            a1=int(x[0])
            a2=int(x[1])
            a3=int(x[2])
            a4=int(x[3])
            deg=float(x[4])
        
            ff.MMFFAddTorsionConstraint(a1,a2,a3,a4, False, deg, deg, self.forceConstant)
    
        ff.Minimize(maxIts=self.maxIts)          
        #AllChem.OptimizeMolecule(ff, maxIters=200)  
    
        Chem.MolToPDBFile(self.PLcomplex, self.minpdb) 

        #update residue information  
        if(self.lig is not None):  
           mol=Chem.MolFromPDBFile(self.minpdb, removeHs=False)
           for i,atom in enumerate(mol.GetAtoms()):
               if(atom.GetPDBResidueInfo().GetResidueName().strip()=='UNL'):
                  atom.GetPDBResidueInfo().SetResidueName(self.lign)
                  atom.GetPDBResidueInfo().SetResidueNumber(self.ligr)
                  atom.GetPDBResidueInfo().SetChainId(self.ligch)

           Chem.MolToPDBFile(mol, self.minpdb)
        
            
    def run_min(self):
    
        if(self.PLcomplex is not None):
           fix_pos_indices,fix_tor_indices=self.get_fix_indices()
        
           self.minimize_mmff(pos_indices=fix_pos_indices,
                              tor_indices=fix_tor_indices)              
    

        
        return  self.minpdb
        
           
                    
