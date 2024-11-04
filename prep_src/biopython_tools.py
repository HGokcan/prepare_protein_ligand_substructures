import sys,os

from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.mmcifio import MMCIFIO
from Bio.PDB import PDBParser
from Bio.PDB.PDBIO import PDBIO
from Bio.PDB import Select

from cap_w_pymol import cap_w_pymol

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']
                       
#find if we want current residue
class NotDisordered(Select):
    def accept_atom(self, atom):
        if(atom.get_name().strip()!='OXT' and atom.get_name().strip()!="H'"):
           return not atom.is_disordered() or atom.get_altloc() == "A"
        else: return False   
        
def is_select(residue,selected_resid_list):
    if(residue in selected_resid_list): return True
    else: return False
        
#To select only what we are interested in    
class ResidueSelect(Select):
    def __init__(self, residue,selected_resid_list):
        self.residue = residue
        self.selected_resid_list=selected_resid_list
        
    def accept_residue(self, residue):        
        if(is_select(residue,self.selected_resid_list)):
           for atom in residue:
               if((not atom.is_disordered() or atom.get_altloc() == "A") and atom.get_name().strip()!="H'"):
                  #print(residue.get_full_id(),atom.get_name().strip(),file=sys.stdout , flush=True)
                  return True
               elif((not atom.is_disordered() or atom.get_altloc() == "B") and atom.get_name().strip()!="H'"):
                  #print(residue.get_full_id(),file=sys.stdout , flush=True)  
                  return True
               else: 
                  #print('False',residue.get_full_id(),atom.is_disordered(),atom.get_altloc(),file=sys.stdout , flush=True)
                  return False   
        else:
           return False         
         


class biopython_tools():

    def __init__(self, inputf,pdbpath=None,save2pdb=False):
                       
        self.inputf=inputf
        
        if pdbpath is None: pdbpath=os.getcwd()     
        self.pdbpath=pdbpath
        
        self.save2pdb=save2pdb
        self.resid_info=[]

    def split_res(self):
        caps=['ACE','NME']
        structure=self.parse_pdb()
        resids = structure.get_residues()
        resid_list=list(resids)
        fcyx=[]
        cyx_res=[]
        outpdbs=[]
        capped_pdbs=[]
        #protein_organics_aimnet_defined_batch_65/substructures/7lje_Y2P_1701_A_HID1451-PRO1452
        spltxt=self.inputf.split('/')[-1].split('.')[0].split('_')[-1].split('-')[0]+'-'
        #7kdo_H73_201_A_WAT
        havewat=False
        if(self.inputf.split('/')[-1].split('.')[0].split('_')[-1].split('-')[0]=='WAT'):
           spltxt='_WAT'
           havewat=True
           
        #print('spltxt-0',spltxt,file=sys.stdout , flush=True)
        
        resn=[r for r in resid_list if r.get_resname() not in caps]
        if(len(resn)>1):
           for i,r in enumerate(resid_list):
               if(r.get_resname() not in caps):
       
                  ftail=r.get_resname()+str(r.get_full_id()[3][1])

                  if(r.get_resname()=='CYX'):
                     cyx_res.append(r)
                     fcyx.append(r.get_resname()+str(r.get_full_id()[3][1]))
          
                  else:   
                     
                     oname=self.inputf.split(spltxt)[0]+ftail+'.pdb'
                     if(havewat): oname=self.inputf.split(spltxt)[0]+'_'+ftail+'.pdb'
                     
                     if(not os.path.exists(oname)):
                        #print(r.get_resname(),r.get_full_id()[3][1],oname)
                        io=PDBIO()
                        io.set_structure(structure)
                        io.save(oname, ResidueSelect(resids,[r]))
                        if(os.path.exists(oname)): outpdbs.append(oname)
  
  
           if(len(cyx_res)>1):   
              ftail='_'.join(fcyx)
              oname=self.inputf.split(spltxt)[0]+ftail+'.pdb'
              if(havewat): oname=self.inputf.split(spltxt)[0]+'_'+ftail+'.pdb'
              #print(oname)
              if(not os.path.exists(oname)):
                 io=PDBIO()
                 io.set_structure(structure)       
                 io.save(oname, ResidueSelect(resids,cyx_res)) 
                 if(os.path.exists(oname)): outpdbs.append(oname)    

           #Now cap them  
           for pdbout in  outpdbs:
               #print('Capping:',pdbout) 
               capper=cap_w_pymol(inpdb=pdbout)
               otmp,cap_run_success,conn=capper.run()  
               if(cap_run_success):
                   os.rename(otmp,pdbout)
                   capped_pdbs.append(pdbout)
               else:
                   print('Error: capping unsuccessful for substructure: %s'%(pdbout.split('/')[-1]),file=sys.stdout , flush=True)


        return capped_pdbs
        
    
    def get_resid_info(self):

        #get residues, their chain ids and numbers
        struct=self.inputf
        resids = struct.get_residues()
        resid_list=list(resids)

        rnames=[resid_list[i].get_resname() for i,r in enumerate(resid_list) ]#residue number
        rchain=[resid_list[i].get_full_id()[2] for i,r in enumerate(resid_list)] # residue chain
        rnums=[resid_list[i].get_full_id()[3][1] for i,r in enumerate(resid_list) ]#residue number
        
        return  resids,resid_list,rnames,rchain,rnums

    
    def save_pdb(self,structure,sel_res=None):
    
        pdbout=os.path.join(self.pdbpath,self.inputf+'.pdb')
        io=PDBIO()
        io.set_structure(structure)
        if(sel_res is None):
            io.save(pdbout, select=NotDisordered()) 
                
            with open(pdbout, 'r') as tfile: tdata = tfile.read()
            for aa_res in full_protein_residues: tdata = tdata.replace('A'+aa_res, ' '+aa_res)
            with open(pdbout, 'w') as tfile: tfile.write(tdata) 
            
        else:
            resids=sel_res[0]
            rl=sel_res[1]
            io.save(pdbout, ResidueSelect(resids,rl))
            
        return pdbout
       
    def parse_pdb(self):
        # Create an PDBParser object 
        pdbparser = PDBParser(PERMISSIVE=1, QUIET=1)
        
        #inpdbfile=os.path.join(pdbout)
        inpdbfile=os.path.join(self.pdbpath,self.inputf+".pdb")
        structure = pdbparser.get_structure("structure", inpdbfile)
        return structure
                        
    def parse_mmcif(self):
        # Create an MMCIFParser object
        parser = MMCIFParser(QUIET=True)

        # Parse the mmCIF file
        inpdbfile=os.path.join(self.pdbpath,self.inputf+".cif")
        structure = parser.get_structure("structure", inpdbfile)
        
        if self.save2pdb:
           pdbout=self.save_pdb(structure)
           self.inputf=pdbout.split('/')[-1].split('.')[0]
           structure=self.parse_pdb()
               
        
        return structure
             
    def save_out(self):
    
        resid_list=self.inputf[0]
        r_indices=self.inputf[1]
        resids=self.inputf[2]
        structure=self.inputf[3]
        pdbid=self.inputf[4]
        site_name=self.inputf[5]
        otype=self.inputf[6]
        outdir=self.inputf[7]

        #final full list of residues we want to extract
        binding_site_res=[resid_list[i] for i in r_indices]
                 
        if(not otype=='pdb'):
           #save mmcif file for only selected residues
           cifout=pdbid+"_"+site_name+'.cif'
           io = MMCIFIO()
           io.set_structure(structure)
           io.save(cifout, ResidueSelect(resids,binding_site_res))
           os.rename(cifout,outdir+'/'+cifout) #move file
           outf=outdir+'/'+cifout
        else:    
           #save pdb file for only selected residues
           pdbout=pdbid+"_"+site_name+'.pdb'
           io=PDBIO()
           io.set_structure(structure)
           io.save(pdbout, ResidueSelect(resids,binding_site_res))           
           os.rename(pdbout,outdir+'/'+pdbout) #move file
           outf=outdir+'/'+pdbout
           
           
        return outf

