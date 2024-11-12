import sys,os,shutil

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

full_protein_residues2=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'HOH','WAT']
                                              
#find if we want current residue
class NotDisordered(Select):
    def accept_atom(self, atom):
        if(atom.get_name().strip()!='OXT'):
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
               #if((not atom.is_disordered() or atom.get_altloc() == "A") and atom.get_name().strip()!="H'"):
               if((not atom.is_disordered() or atom.get_altloc() == "A")):
                  #print(residue.get_full_id(),atom.get_name().strip(),file=sys.stdout , flush=True)
                  return True
               #elif((not atom.is_disordered() or atom.get_altloc() == "B") and atom.get_name().strip()!="H'"):
               elif((not atom.is_disordered() or atom.get_altloc() == "B")):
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
        
    def wrt_connect(self,infile,connects=None):
                
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       new_lines=[l for l in lines if ('END' not in l and 'MASTER' not in l)]
       if(connects is not None):
          ace_conn=connects[0] 
          nme_conn=connects[1]
          #nme-N with C [12, 'ALA', '11', 'I']
          #ace-C with N [8, 'SER', '9', 'I']
          con_rec=[]
          for ace in ace_conn:
              acen=ace[0]
              resncon=ace[1]
              resicon=ace[2]
              connch=ace[-1]
              #ATOM      1  C   ACE I   8
              #ATOM      7  N   SER I   9
              aceline='C   ACE %s%4s'%(connch,acen)
              resline='N   %3s %s%4s'%(resncon,connch,resicon)
              aidx=[l.strip().split()[1] for l in lines if aceline in l][0]
              ridx=[l.strip().split()[1] for l in lines if resline in l][0]
              conr='CONECT  %3s  %3s\n'%(str(aidx),str(ridx))
              #print(conr)
              new_lines.append(conr)
              con_rec.append(conr)

          for nme in nme_conn:
              nmen=nme[0]
              resncon=nme[1]
              resicon=nme[2]
              connch=nme[-1]
              #ATOM      1  C   ACE I   8
              #ATOM      7  N   SER I   9
              nmeline='N   NME %s%4s'%(connch,nmen)
              resline='C   %3s %s%4s'%(resncon,connch,resicon)
              aidx=[l.strip().split()[1] for l in lines if nmeline in l][0]
              ridx=[l.strip().split()[1] for l in lines if resline in l][0]
              conr='CONECT  %3s  %3s\n'%(str(aidx),str(ridx))
              #print(conr)
              con_rec.append(conr)
              new_lines.append(conr)
                            

       new_lines.append('END\n')
                     
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()

    def split_res(self):
        caps=['ACE','NME']
        structure=self.parse_pdb()
        resids = structure.get_residues()
        resid_list=list(resids)
        fcyx=[]
        cyx_res=[]
        outpdbs=[]
        capped_pdbs=[]

        spltxt=self.inputf.split('/')[-1].split('_complex')[0].split('_')[-1].split('-')[0]+'-'

        havewat=False
        if(self.inputf.split('/')[-1].split('_complex')[0].split('_')[-1].split('-')[0]=='WAT'):
           spltxt='_WAT'
           havewat=True
         
        mydir=self.inputf.split('_complex')[0]
        if(not os.path.exists(mydir)): os.mkdir(mydir)
        
        resn=[r for r in resid_list if (r.get_resname() not in caps and r.get_resname() in full_protein_residues2)]
        ligres=[r for r in resid_list if (r.get_resname() not in full_protein_residues)]
        
        cyx_resids=[r for r in resid_list if (r.get_resname().split()=='CYX')]

        mainsel=[ligres[0] for i,r in enumerate(resid_list) if(r.get_resname() not in full_protein_residues and len(ligres)!=0) ]        
 
        if(len(resn)>1):
           
           for i,r in enumerate(resid_list):

               if(r.get_resname() not in caps and r.get_resname() in full_protein_residues2):
       
                  ftail=r.get_resname()+str(r.get_full_id()[3][1])
                  
                  if(r.get_resname()=='CYX'):
                     cyx_res.append(r)
                     fcyx.append(r.get_resname()+str(r.get_full_id()[3][1]))
                     #print('fcyx',fcyx,file=sys.stdout , flush=True)
                     
                  else:   
                     #complex
                     #print('not cyx ftail',ftail.split('/')[-1],file=sys.stdout , flush=True)
                     if(len(ligres)!=0):
                        selres=[r]
                        selres.append(ligres[0])
                        
                        oname=self.inputf.split(spltxt)[0]+ftail+'_complex.pdb'
                        if(havewat): oname=self.inputf.split(spltxt)[0]+'_'+ftail+'_complex.pdb'
                        #print('not cyx oname',oname.split('/')[-1],file=sys.stdout , flush=True) 
                        if(not os.path.exists(oname)):
                           io=PDBIO()
                           io.set_structure(structure)
                           io.save(oname, ResidueSelect(resids,selres))
                           if(os.path.exists(oname)): 
                              destf=mydir+'/'+oname.split('/')[-1]
                              #os.rename(oname,destf)
                              shutil.move(oname,destf)
                              if(destf not in outpdbs): outpdbs.append(destf)
                        
                          
           if(len(cyx_res)>1):   
              ftail='-'.join(fcyx)
   
              #complex
              if(len(ligres)!=0):
                 cyx_res.append(ligres[0])

                 fresnames=self.inputf.split('/')[-1].split('.')[0].split('_')[-1].split('-')
                 if(len(fresnames)==2): spltxt=ftail
                 oname=self.inputf.split(spltxt)[0]+ftail+'_complex.pdb'

                 if(havewat): oname=self.inputf.split(spltxt)[0]+'_'+ftail+'_complex.pdb'

                 if(not os.path.exists(oname)):
                    io=PDBIO()
                    io.set_structure(structure)    
                    io.save(oname, ResidueSelect(resids,cyx_res)) 
                    if(os.path.exists(oname)): #outpdbs.append(oname)  
                        destf=mydir+'/'+oname.split('/')[-1]
                        #os.rename(oname,destf)
                        shutil.move(oname,destf)
                        if(destf not in outpdbs): outpdbs.append(destf) 
                                       
           #Now cap them  
           for pdbout in  outpdbs:
               try: 
                  capper=cap_w_pymol(inpdb=pdbout)
                  otmp,cap_run_success,conn,ligresnumber=capper.run()  
               except:
                  cap_run_success=False
                     
               if(cap_run_success):             
                   self.wrt_connect(otmp,connects=conn)
                   #os.rename(otmp,pdbout)
                   shutil.move(otmp,pdbout)
                   capped_pdbs.append(pdbout)
               else:
                   print('    Error: capping unsuccessful for substructure: %s'%(pdbout.split('/')[-1]),file=sys.stdout , flush=True)
                   os.remove(pdbout)
                   
        destf=mydir+'/'+self.inputf.split('/')[-1]+'.pdb'
        #os.rename(self.inputf+'.pdb',destf)
        shutil.move(self.inputf+'.pdb',destf)
        capped_pdbs.append(destf)
        
        folder=self.inputf.split('/')[-1].split('_complex')[0] 
        
        return capped_pdbs,folder
        
    
    def get_resid_info(self):

        #get residues, their chain ids and numbers
        struct=self.inputf
        resids = struct.get_residues()
        resid_list=list(resids)

        rnames=[resid_list[i].get_resname() for i,r in enumerate(resid_list) ]#residue number
        rchain=[resid_list[i].get_full_id()[2] for i,r in enumerate(resid_list)] # residue chain
        rnums=[resid_list[i].get_full_id()[3][1] for i,r in enumerate(resid_list) ]#residue number
        
        return  resids,resid_list,rnames,rchain,rnums

    def repl_if_single_aa(self,structure,pdbin):
    
        full_protein_residues3=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                                'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                                'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                                'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                                'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                                'SER', 'TRP', 'VAL']
                           
        resids = structure.get_residues()
        resid_list=list(resids)
        resid_prot=[r for r in resid_list if r.get_resname().strip()!='HOH']
        
        pdbout=pdbin.split('.')[0]+'_not_solv.pdb'
        io=PDBIO()
        io.set_structure(structure)
        io.save(pdbout, ResidueSelect(resids,resid_prot))
        
        pdbparser = PDBParser(PERMISSIVE=1, QUIET=1)
        structure = pdbparser.get_structure("structure", pdbout)
        resids = structure.get_residues()       
        resid_list=list(resids)
        #resid_prot=[r for r in resid_list if r.get_resname().strip()!='HOH']
        
        sep_res_info=[]
        for i,r in enumerate(resid_list):
            #print(i,r.get_resname().strip(),int(r.get_full_id()[3][1]),r.get_full_id()[2])
            rno=int(r.get_full_id()[3][1])
            rch=r.get_full_id()[2]
            rn=r.get_resname().strip()
            rinfo=[rno,rch]
            rinfo_prev=['','']
            rinfo_next=['','']
        
            if(i!=0):
               rinfo_prev=[rno-1,rch]
               rprev=resid_list[i-1]
               rprevno=int(rprev.get_full_id()[3][1])
               rprevch=rprev.get_full_id()[2]     
               rprevn=rprev.get_resname().strip()
               rprevinfo=[rprevno,rprevch] 
               rprev_aa=True
               if(rprevn.strip() not in full_protein_residues3): rprev_aa=False
            else:  
               rprevinfo=['',''] 
               rprev_aa=False
                  
            if( i<(len(resid_list)-1) ):
               rinfo_next=[rno+1,rch]
               rnext=resid_list[i+1]
               rnextno=int(rnext.get_full_id()[3][1])
               rnextch=rnext.get_full_id()[2]   
               rnextn=rnext.get_resname().strip()
               rnextinfo=[rnextno,rnextch] 
               rnextn_aa=True
               if(rnextn.strip() not in full_protein_residues3): 
                  rnextn_aa=False
                  rnextinfo=['','']
           
            else: rnextn_aa=False
                 
            if rn in full_protein_residues3: 
                if rinfo_prev!=rprevinfo and rinfo_next!=rnextinfo:
                   rinfo=[rn,str(rno),rch]
                   sep_res_info.append(rinfo)
        
       
        if(len(sep_res_info)!=0):
           file = open(pdbin, "r")
           lines = file.readlines()
           file.close()
           newlines=[]  
           for l in lines: 
              lrno=l[22:26].strip() 
              nl=l
              for s in sep_res_info:
                  x=s[0]
                  y=s[1]
                  z=s[2]
                  
                  if (x in l and y==lrno and z in l):
                      nl=l.replace(x,'UNK')
                      #print(nl)
                    
              newlines.append(nl)    
             
           file = open(pdbin, "w")
           file.writelines(newlines)
           file.close()    
        
        os.remove(pdbout)
        
        structure = pdbparser.get_structure("structure", pdbin)
        return structure
        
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
        
        structure=self.repl_if_single_aa(structure,inpdbfile)
        
        
        return structure
                        
    def parse_mmcif(self):
        # Create an MMCIFParser object
        parser = MMCIFParser(QUIET=True)

        # Parse the mmCIF file
        inpdbfile=os.path.join(self.pdbpath,self.inputf+".cif")
        structure = parser.get_structure("structure", inpdbfile)
        
        if self.save2pdb:
           pdbout=self.save_pdb(structure)
           structure=self.repl_if_single_aa(structure,pdbout)
           
           #self.inputf=pdbout.split('/')[-1].split('.')[0]
           #structure=self.parse_pdb()
        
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
           #os.rename(cifout,outdir+'/'+cifout) #move file
           shutil.move(cifout,outdir+'/'+cifout) #move file
           outf=outdir+'/'+cifout
        else:    
           #save pdb file for only selected residues
           pdbout=pdbid+"_"+site_name+'.pdb'
           io=PDBIO()
           io.set_structure(structure)
           io.save(pdbout, ResidueSelect(resids,binding_site_res))           
           #os.rename(pdbout,outdir+'/'+pdbout) #move file
           shutil.move(pdbout,outdir+'/'+pdbout) #move file
           outf=outdir+'/'+pdbout
           
           
        return outf

