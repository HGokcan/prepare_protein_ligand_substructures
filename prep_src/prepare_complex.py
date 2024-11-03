import sys,os
import numpy as np

from cap_w_pymol import cap_w_pymol
from omega_tools import omega_tools
from biopython_tools import biopython_tools
from titrate_resids import titrate_resids

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE']


                   
class prepare_protein():
    def __init__(self, inpdb,ligname=None,
                       outdir=None,cmplxdir=None,
                       disulfs=None):
                       
        self.inpdb=inpdb
        if(ligname is None):
           ligname=inpdb.split('/')[-1].split('_')[1]
           
        self.ligname=ligname
        self.prot_states={'ASP':'ASH','GLU':'GLH','LYS':'LYN',
                          'HIS':['HIE','HID','HIP'],
                          'CYS':'CYM'} #CYX for disulfide bridge, CYM for unprotonated
                              
        if(outdir is None):
           if not os.path.exists('substructures'): os.mkdir('substructures')
           self.outdir='substructures'
        else:
           self.outdir=outdir 
           
        if(cmplxdir is None):
           if not os.path.exists('substructure_complexes'): os.mkdir('substructure_complexes')
           self.cmplxdir='substructure_complexes'
        else:
           self.cmplxdir=cmplxdir 
                           
        self.disulfs=disulfs

    def remove_Hprime(self,infile):
                
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       new_lines=[l for l in lines if "H'" not in l]
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()       

        
    def replace_resname(self,infile,oldres=None,newres=None,remcap=False,newresno=None):
                
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       new_lines = []
           
       #for line in cyx_sg:
       for ii,xx in enumerate(self.disulfs):
           #SSBOND   1 CYS A   26    CYS A   84
           ds1no=xx[0][0]
           ds1ch=xx[0][1]
           ds2no=xx[1][0]
           ds2ch=xx[1][1]
           ssb='SSBOND%4s CYS%2s%5s    CYS%2s%5s\n'%(str(ii+1),ds1ch,ds1no,ds2ch,ds2no)
           new_lines.append(ssb)
      
       for line in lines:
       
           for aa_res in full_protein_residues: line=line.replace('A'+aa_res, ' '+aa_res)
           line=line.replace('CH3ANME', 'CH3 NME')
           
           lastl=line.strip().split()[-1].strip()
           
           if(lastl!='H'):
           
              if(not remcap):
                 nline=line
                 if('CH3 NME' in line):
                      nline=line.replace('CH3 NME', 'C   NME')
                 
                 if(oldres is not None and newres is not None):
                    if(oldres in line):
                      if(newresno is not None): 
                         if(len(line.strip().split())>5):
                            lrno=line.strip().split()[5]
                            if(lrno==newresno):
                               nline=line.replace(oldres, newres)  
                      else:   
                         nline=line.replace(oldres, newres)      
                 new_lines.append(nline)
                      
              else:
                 if('NME' not in line and 'ACE' not in line):
                    nline=line
                    new_lines.append(nline)

              if('END' in line): new_lines.append(line)
 
       
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()
            
    def split_resid(self,mainpdb,splitlist=None):

       substructures=[]
       inpf=mainpdb.split('/')[-1].split('.')[0]
       inpt=mainpdb.split('/')[0]
       parser=biopython_tools(inpf,pdbpath=inpt)
       structure=parser.parse_pdb()
       res_reader=biopython_tools(structure)
       resids,resid_list,rnames,rchain,rnums=res_reader.get_resid_info()
       
       resid_list_pair=[[rr.get_full_id()[3][1],rr.get_full_id()[2]] for i,rr in enumerate(resid_list)]

       ace_idx=[i for i,r in enumerate(resid_list) if r.get_resname()=='ACE']
       nme_idx=[i for i,r in enumerate(resid_list) if r.get_resname()=='NME']
       wat_idx=[r for i,r in enumerate(resid_list) if (r.get_resname()=='HOH' or r.get_resname()=='WAT')]
       
       split_list=[]
       name_list=[]
       name_list2=[]
       for _i,istart in enumerate(ace_idx):
       
           iend=nme_idx[_i]
                       
           start_rlist=np.arange(istart,iend+1,1) 

           rlist=[]
           for ii in start_rlist:
               rr=resid_list[ii]
               if(rr.get_resname().strip()!='HOH' and rr.get_resname().strip()!='WAT'):
                   rlist.append(ii)
           rlist=np.array(rlist)
           rno_list=[resid_list[x] for x in rlist]

           rcys=[[rr.get_full_id()[3][1],rr.get_full_id()[2]] for i,rr in enumerate(rno_list) if rr.get_resname()=='CYS']#residue number
           rcys_idx=[i for i,rr in enumerate(rno_list) if rr.get_resname()=='CYS']#residue number

           if(self.disulfs is not None and len(rcys)!=0):
              for _ii,_xx in enumerate(self.disulfs):
                  _ds1=[int(_xx[0][0]),_xx[0][1]]
                  _ds2=[int(_xx[1][0]),_xx[1][1]]

                  if(_ds1 in rcys): 
                      
                      addidx=resid_list_pair.index(_ds2)
                      rno_list.append(resid_list[addidx])

                  if(_ds2 in rcys): 
                      addidx=resid_list_pair.index(_ds1)
                      rno_list.append(resid_list[addidx])

           
           split_list.append(rno_list)       
           rnames=[]
           rnames2=[]
           for x in rno_list:
               xname=x.get_resname()
               xpair=[str(x.get_full_id()[3][1]),x.get_full_id()[2],xname]

               for a in self.disulfs: 
                   if xpair in a: 
                      xname='CYX'

               rno=str(x.get_full_id()[3][1])    
                
               rnames.append(xname)
               
               if(xname.strip()!='ACE' and xname.strip()!='NME'):
                   if(xname+rno not in rnames2):
                       rnames2.append(xname+rno)             
       
           name_list.append(rnames)
           name_list2.append(rnames2)
       
       if(len(wat_idx)!=0):
          split_list.append(wat_idx) 
          name_list.append(['WAT'])  
          name_list2.append(['WAT'])     

       for i,rl in enumerate(split_list):

           tailf='-'.join(name_list2[i])
           pdbp=mainpdb.split('/')[0]
           pdbn=mainpdb.split('/')[-1].split('.')[0]+'_'+tailf
                                
           saver=biopython_tools(inputf=pdbn,pdbpath=pdbp)
           saveinp=[resids,rl]
           pdbout=saver.save_pdb(structure,sel_res=saveinp)    
           #print('saved out',pdbout)                
           cap_run_success=True
           #if we had disulfides we need to add caps again
           if(self.disulfs is not None and 'CYX' in name_list[i]):
               self.replace_resname(pdbout,remcap=True) #remove H atoms
               capper=cap_w_pymol(inpdb=pdbout)
               otmp,cap_run_success=capper.run()
               
               if(cap_run_success):
                  os.rename(otmp,pdbout)
               else:
                  print('Error: capping unsuccessful for substructure with CYX: %s'%(pdbout.split('/')[-1]),file=sys.stdout , flush=True)
           if(cap_run_success):
              substructures.append(pdbout)

       
       return substructures
    
    
    def run(self):
      
        charges=dict()
        have_problems=[]

        #CAP with ACE and NME
        if(self.ligname is not None):
           capper=cap_w_pymol(self.inpdb)
           inputFile,cap_run_success=capper.run()
           
           if not cap_run_success: 
              print('Error: capping unsuccessful for substructure %s'%(self.inpdb.split('/')[-1]),file=sys.stdout , flush=True)
              return charges,self.cmplxdir,False,True,have_problems,self.outdir, self.cmplxdir
        else:
           inputFile=self.inpdb

        if(inputFile is None):
           return charges,self.cmplxdir,False,True,have_problems,self.outdir, self.cmplxdir   
         
        try:    
           oe_prepper=omega_tools(inpdb=inputFile,ligname=self.ligname,debug=False)
           cplxFile,ligFile,onlylig,noligfound=oe_prepper.prep_prot()          

        except:
           print('Error adding H atom with omega for %s'%(inputFile),file=sys.stdout , flush=True) 
           return charges,self.cmplxdir,False,True,have_problems,self.outdir, self.cmplxdir  
        
        
        if(os.path.exists(cplxFile) and not noligfound):
           #omega adds H atom to C, remove that 
           self.remove_Hprime(cplxFile)
           
           substructures=self.split_resid(cplxFile,splitlist=None)

           if(len(substructures)==0):
               return charges,self.cmplxdir,onlylig,noligfound,have_problems,self.outdir, self.cmplxdir
               
           titrater=titrate_resids(substructures,self.disulfs,self.outdir)
           newfiles=titrater.run()
           
           #split by single residue
           newfiles2=[]      
           for x in newfiles:
               parser=biopython_tools(x.split('.')[0])
               opdb=parser.split_res()
               if(len(opdb)!=0): newfiles2.extend(opdb)
                 
           if(len(newfiles2)!=0): newfiles.extend(newfiles2)
           
           for x in newfiles: 
               infnames=[x,ligFile]
               combiner=omega_tools(infnames=infnames,cmplxdir=self.cmplxdir)
               cdict,have_problem=combiner.combine_pdb()
                 
               if(have_problem): have_problems.append(x)
               if(len(list(charges.keys()))==0):
                  charges=cdict
               else:
                  charges.update(cdict)   
                  
           os.remove(cplxFile)             

        if(not noligfound):
           os.rename(ligFile,self.outdir+'/'+ligFile.split('/')[-1])
        
        
        
        return charges,self.cmplxdir,onlylig,noligfound,have_problems,self.outdir, self.cmplxdir
        
  
  
