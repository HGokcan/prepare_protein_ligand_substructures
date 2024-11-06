import sys,os,shutil
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers

import ase, ase.io
from xtb.ase.calculator import XTB
from ase.optimize.bfgs import BFGS
from ase.constraints import FixAtoms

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
                 fmax=0.1,accuracy=1.0,
                 prevdir='substructures',
                 debug=False):
                       
        self.inpdb=inpdb
        self.ligsdf=ligsdf
        self.maxIts=maxIts
        self.maxDispl=maxDispl
        self.forceConstant=forceConstant
        self.fmax=fmax
        self.accuracy=accuracy
                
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

    def get_his_hd1(self,i,pr,rn,in_idx):

        his1=['HE1','CE1','ND1','HD1']
                
        if(pr.strip() in his1):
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
        
    def get_his_he2(self,i,pr,rn,in_idx):

        his1=['HE1','CE1','NE2','HE2']
                
        if(pr.strip() in his1):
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
        
        
    def get_his_hd2(self,i,pr,rn,in_idx):
    
        #his1=['ND1','CG','CD2','HD2']
        his1=['HE1','CE1','CD2','HD2']
        
        if(pr.strip() in his1):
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
        
    def get_arg_he(self,i,pr,rn,in_idx):

        argn=['NH1','CZ','NH2','HE']
        
        if(pr.strip() in argn):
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
        
        argn=['CZ','NH1','HH11','HH12']
        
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

        elif ( rn.strip()=='ARG' and pr.strip() in argn ):
              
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
        
        argn=['CZ','NH2','HH21','HH22']
            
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

        elif ( rn.strip()=='ARG' and pr.strip() in argn ):
              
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
       his_hd2_idx=[] #for all HIS
       his_he2_idx=[] #for HIE and HIP
       his_hd1_idx=[] #for HID and HIP
         
       arg_he_idx=[]
   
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
                   
           elif( rn.strip()=='ASP' or rn.strip()=='ASH' ):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]  
               if(rn.strip()=='ASH'):
                  oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
                  if(len(oedh_idx)==5):
                     fix_tor_indices.append(oedh_idx)
                     oedh_idx=[]    

           elif( rn.strip()=='ASN'):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
           
           elif( rn.strip()=='GLN'):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
 
           elif( rn.strip()=='ARG'):
               oed_idx=self.get_oed_idx(i,pr,rn,oed_idx)
               if(len(oed_idx)==5): 
                   fix_tor_indices.append(oed_idx)
                   oed_idx=[]   
               oedh_idx=self.get_oedh_idx(i,pr,rn,oedh_idx)
               if(len(oedh_idx)==5):
                   fix_tor_indices.append(oedh_idx)
                   oedh_idx=[]  
                   
               arg_he_idx=self.get_arg_he(i,pr,rn,arg_he_idx)    
               if(len(arg_he_idx)==5):
                   fix_tor_indices.append(arg_he_idx)
                   arg_he_idx=[]   
                   
                                                                   
           elif( rn.strip() in hisn):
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

               if(rn.strip()=='HID' or rn.strip()=='HIP' or rn.strip()=='HIS'):
                  his_hd1_idx=self.get_his_hd1(i,pr,rn,his_hd1_idx)    
                  if(len(his_hd1_idx)==5):
                      fix_tor_indices.append(his_hd1_idx)
                      his_hd1_idx=[]  
               if(rn.strip()=='HIE' or rn.strip()=='HIP' or rn.strip()=='HIS'):    
                  his_he2_idx=self.get_his_he2(i,pr,rn,his_he2_idx)    
                  if(len(his_he2_idx)==5):
                      fix_tor_indices.append(his_he2_idx)
                      his_he2_idx=[]  
                                                        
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
           if(mol is not None):
              for i,atom in enumerate(mol.GetAtoms()):
                  if(atom.GetPDBResidueInfo().GetResidueName().strip()=='UNL'):
                     atom.GetPDBResidueInfo().SetResidueName(self.lign)
                     atom.GetPDBResidueInfo().SetResidueNumber(self.ligr)
                     atom.GetPDBResidueInfo().SetChainId(self.ligch)

              Chem.MolToPDBFile(mol, self.minpdb)
              

           else:
              if(os.path.exists(self.minpdb)): os.remove(self.minpdb)        


    def minimize_gfnff(self):
    
        atoms = ase.io.read(self.minpdb,read_arrays=True)
        atomtypes=atoms.arrays['atomtypes']
        resnames=atoms.arrays['residuenames']

        backbones=['CA','C','CB']
        backbone_idx=[i for i,a in enumerate(atomtypes) if (a.strip() in backbones and resnames[i] in full_protein_residues)]
        ligatom_idx=[i for i,a in enumerate(resnames) if (a.strip()==self.lign and atoms[i].symbol!='H')]

        fix_indices=[x for x in backbone_idx]
        fix_indices.extend(ligatom_idx)
        
        pos_constraints = FixAtoms(indices=fix_indices)
        atoms.set_constraint(pos_constraints)

        print('\n',file=sys.stdout , flush=True)
        print('  Optimizing: %s'%(self.minpdb.split('/')[-1]),file=sys.stdout , flush=True)
        print('\n',file=sys.stdout , flush=True)
        print('    Positional constraints:',file=sys.stdout , flush=True)
        for i in fix_indices: 
            print('      Res: %-5s Atom: %-5s'%(resnames[i],atomtypes[i]),file=sys.stdout , flush=True)
        print('\n',file=sys.stdout , flush=True)   
             
        atoms.calc = XTB(method="GFNFF", accuracy=self.accuracy, cache_api=True)
        opt = BFGS(atoms)
        opt.run(fmax=self.fmax)
        
        print('%s'%('-'*50),file=sys.stdout , flush=True)
        print('\n',file=sys.stdout , flush=True)
        ase.io.write(self.minpdb, atoms)
        
                    
    def run_min(self):
    
        if(self.PLcomplex is not None):
           fix_pos_indices,fix_tor_indices=self.get_fix_indices()
           #short minimization with mmff
           self.minimize_mmff(pos_indices=fix_pos_indices,
                              tor_indices=fix_tor_indices)              
           """
           #min with gfnff
           if(os.path.exists(self.minpdb)):
              try:
                self.minimize_gfnff()
              except:
                os.remove(self.minpdb)      
           """
                  
                  
        return  self.minpdb
        
           
                    
