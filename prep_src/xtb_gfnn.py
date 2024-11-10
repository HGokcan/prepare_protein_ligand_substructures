import sys,os,shutil
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers

import ase, ase.io
from xtb.ase.calculator import XTB
from ase.optimize.lbfgs import LBFGS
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
    
    
class xtb_gfnn():
    def __init__(self, inpdb=None, ligsdf=None,
                 fmax=0.1,accuracy=2.0,lig_resno=None,
                 prevdir='substructures',
                 debug=False):
                       
        self.inpdb=inpdb
        self.ligsdf=ligsdf
        self.fmax=fmax
        self.accuracy=accuracy
        self.complexpdb='complex.pdb'
        
        if(inpdb is not None):
            self.prot=Chem.MolFromPDBFile(inpdb, removeHs=False)
            self.minpdb=inpdb.split('.')[0]+'_complex.pdb'  
        else:
            self.prot=None
            print('    RDKIT cannot read %s'%(prevdir+'/'+inpdb.split('/')[-1]))

        if(ligsdf is not None):
             suppl = Chem.SDMolSupplier(ligsdf,removeHs=False)
             self.lig=suppl[0]             
             self.lign=ligsdf.split('/')[-1].split('_')[1]      #ligand 3-letter name
             if(lig_resno is None):
                self.ligr=int(ligsdf.split('/')[-1].split('_')[2]) #ligand residue number
             else:
                self.ligr=int(lig_resno)   
             self.ligch=ligsdf.split('/')[-1].split('_')[3]     #ligand chain id

        else:
            self.lig=None   
            self.lign='UNL'    
            self.ligr=1
            self.ligch='A'
            print('    RDKIT cannot read %s'%(prevdir+'/'+ligsdf.split('/')[-1]))
             
        self.rn_rno=[]
        self.chain_ids=[] 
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
                  
                  xx=[rn,atom.GetPDBResidueInfo().GetResidueNumber()]
                  self.rn_rno.append(xx)
                  self.chain_ids.append(atom.GetPDBResidueInfo().GetChainId())
                  
              Chem.MolToPDBFile(self.PLcomplex, self.complexpdb)
                         
           else:
              print('    RDKIT cannot combine %s and %s'%(prevdir+'/'+inpdb.split('/')[-1],prevdir+'/'+ligsdf.split('/')[-1]))
              os.remove(inpdb)
              os.remove(ligsdf)


   
    def minimize_gfnff(self):
        
        atoms = ase.io.read(self.complexpdb,read_arrays=True)
        atomtypes=atoms.arrays['atomtypes']
        resnames=atoms.arrays['residuenames']

        backbones=['CA','C','CB']
        backbone_idx=[i for i,a in enumerate(atomtypes) if (a.strip() in backbones and resnames[i] in full_protein_residues)]
        ligatom_idx=[i for i,a in enumerate(resnames) if (a.strip()==self.lign and atoms[i].symbol!='H')]

        fix_indices=[x for x in backbone_idx]
        fix_indices.extend(ligatom_idx)
        
        pos_constraints = FixAtoms(indices=fix_indices)
        atoms.set_constraint(pos_constraints)

        print('  Optimizing: %s'%(self.minpdb.split('/')[-1]),file=sys.stdout , flush=True)
        #print('    Positional constraints:',file=sys.stdout , flush=True)
        #for i in fix_indices: 
        #    print('      Res: %-5s Atom: %-5s'%(resnames[i],atomtypes[i]),file=sys.stdout , flush=True)
        #print('\n',file=sys.stdout , flush=True) 

        atoms.calc = XTB(method="GFNFF", accuracy=self.accuracy, cache_api=True)
        opt = LBFGS(atoms,logfile='gfnff.log')
        opt.run(fmax=self.fmax)

        if(os.path.exists(self.complexpdb)): os.remove(self.complexpdb)
        if(os.path.exists('gfnff_topo')): os.remove('gfnff_topo')
        if(os.path.exists('gfnff_adjacency')): os.remove('gfnff_adjacency')
        if(os.path.exists('gfnff.log')): os.remove('gfnff.log')        

        ase.io.write(self.minpdb, atoms) 

        #ase atoms doesnt have chain ids
        #and capping requires it  
        #so use rdkit. 
        #since input and output is same, we will have same indices
        minmol=Chem.MolFromPDBFile(self.minpdb, removeHs=False)
        for i,atom in enumerate(minmol.GetAtoms()): 
             atom.GetPDBResidueInfo().SetChainId(self.chain_ids[i])             
        Chem.MolToPDBFile(minmol, self.minpdb)


      
    def run_min(self):
    
        if(self.PLcomplex is not None):
           try:
              self.minimize_gfnff()            
           except:
              os.remove(self.minpdb)   
        
        return  self.minpdb
        
           
                    

