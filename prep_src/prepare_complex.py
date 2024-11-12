import sys,os
import numpy as np
import shutil

from cap_w_pymol import cap_w_pymol
from omega_tools import omega_tools
from biopython_tools import biopython_tools
from titrate_resids import titrate_resids
from ambertools import prep_w_amber
from rdkit_tools import rdkit_tools
from xtb_gfnn import xtb_gfnn

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE']


                   
class prepare_protein():
    def __init__(self, inpdb,ligname=None,
                       outdir=None,
                       mindir='minimized_fragments',
                       substructdir='substructures',
                       disulfs=None):
                       
        self.inpdb=inpdb
        if(ligname is None):
           ligname=inpdb.split('/')[-1].split('_')[1]
           
        self.ligname=ligname
        self.prot_states={'ASP':'ASH','GLU':'GLH','LYS':'LYN',
                          'HIS':['HIE','HID','HIP'],
                          'CYS':'CYM'} #CYX for disulfide bridge, CYM for unprotonated
            
        self.substructdir= substructdir                     

        self.mindir=mindir
        if not os.path.exists(self.mindir): os.mkdir(self.mindir)

            
                                      
        self.disulfs=disulfs

    def remove_Hprime(self,infile):
                
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       new_lines=[l for l in lines if "H'" not in l]
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()       

        
    def replace_resname(self,infile,oldres=None,newres=None,remcap=False,newresno=None,connects=None,removeH=True):
                   
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       new_lines = []
       #print('infile',infile,file=sys.stdout , flush=True)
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
           
           if('OXT' not in line and 'END' not in line and 'MASTER' not in line):
             if((removeH and lastl!='H') or (not removeH)):
           
               if(not remcap):
                 nline=line
                 if('CH3 NME' in line):
                      nline=line.replace('CH3 NME', 'C   NME')
                 
                 if(oldres is not None and newres is not None):
                    if(oldres in line):
                      if(newresno is not None): 
                         if(len(line.strip().split())>5):
                            #lrno=line.strip().split()[5]
                            lrno=line[22:26].strip()
                            if(lrno==newresno):
                               nline=line.replace(oldres, newres)  
                      else:   
                         nline=line.replace(oldres, newres)      
                 new_lines.append(nline)
   
               else:
                 if('NME' not in line and 'ACE' not in line and 'END' not in line):
                    nline=line
                    new_lines.append(nline)

              #if('END' in line or 'CONECT' in line): new_lines.append(line)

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
              aidx=[l.strip().split()[1] for l in new_lines if aceline in l][0]
              ridx=[l.strip().split()[1] for l in new_lines if resline in l][0]
              conr='CONECT  %3s  %3s\n'%(str(aidx),str(ridx))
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
              #print('nmeline',nmeline,file=sys.stdout , flush=True)
              resline='C   %3s %s%4s'%(resncon,connch,resicon)
              #print('resline',resline,file=sys.stdout , flush=True)
              aidx=[l.strip().split()[1] for l in new_lines if nmeline in l][0]
              ridx=[l.strip().split()[1] for l in new_lines if resline in l][0]
              conr='CONECT  %3s  %3s\n'%(str(aidx),str(ridx))
              con_rec.append(conr)
              new_lines.append(conr)                         

       new_lines.append('END\n')
                     
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()
            
    def split_resid(self,mainpdb,splitlist=None):

       substructures=[]
       inpf=mainpdb.split('/')[-1].split('.')[0]
       #print('mainpdb',mainpdb,file=sys.stdout , flush=True)
       #import shutil
       #shutil.copy(mainpdb,mainpdb.split('.')[0]+'_before_split.pdb')
       #inpt=mainpdb.split('/')[0]
       inpt=mainpdb.split(inpf)[0]
       parser=biopython_tools(inpf,pdbpath=inpt)
       structure=parser.parse_pdb()
       res_reader=biopython_tools(structure)
       resids,resid_list,rnames,rchain,rnums=res_reader.get_resid_info()
       
       tmp=[[rr.get_full_id()[3][1],rr.get_full_id()[2]] for i,rr in enumerate(resid_list)]#residue number

       resid_list_pair=[[rr.get_full_id()[3][1],rr.get_full_id()[2]] for i,rr in enumerate(resid_list)]
       rcys=[[rr.get_full_id()[3][1],rr.get_full_id()[2]] for i,rr in enumerate(resid_list) if rr.get_resname()=='CYS']#residue number
       
       ace_idx=[i for i,r in enumerate(resid_list) if r.get_resname()=='ACE']
       nme_idx=[i for i,r in enumerate(resid_list) if r.get_resname()=='NME']
       wat_idx=[r for i,r in enumerate(resid_list) if (r.get_resname()=='HOH' or r.get_resname()=='WAT')]
       #print('ace_idx',ace_idx,file=sys.stdout , flush=True)
       #print('nme_idx',nme_idx,file=sys.stdout , flush=True)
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
               #print('xpair',xpair,file=sys.stdout , flush=True)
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
           
           #pdbp=mainpdb.split('/')[0]
           pdbn=mainpdb.split('/')[-1].split('.')[0]+'_'+tailf
           pdbp= mainpdb.split(mainpdb.split('/')[-1].split('.')[0])[0]     
           saver=biopython_tools(inputf=pdbn,pdbpath=pdbp)
           saveinp=[resids,rl]

           pdbout=saver.save_pdb(structure,sel_res=saveinp)    
           #shutil.copy(pdbout,pdbout.split('.')[0]+'_after_split.pdb')    
           cap_run_success=True
           #if we had disulfides we need to add caps again
           if(self.disulfs is not None and 'CYX' in name_list[i]):
               tailfres=pdbout.split('/')[-1].split('.')[0].split('CYX')[-1]
               headpdb=pdbout.split('CYX')[0] #6we3_EDO_1904_A_CYX1618.pdb

               #print(x,file=sys.stdout , flush=True)
               #print('pdbout',pdbout.split('/')[-1],file=sys.stdout , flush=True)
               #print('tailfres',tailfres,file=sys.stdout , flush=True)
               #print('headpdb',headpdb.split('/')[-1],file=sys.stdout , flush=True)
               #print('self.disulfs',self.disulfs,file=sys.stdout , flush=True)
               _aaa=['CYX'+dx[0][0]+'-CYX'+dx[1][0] for i,dx in enumerate(self.disulfs) for j,y in enumerate(dx) if tailfres in y]
               #print('_aaa',_aaa,file=sys.stdout , flush=True)               
               if(len(_aaa)!=0):
                  myrealn=_aaa[0] #['CYX'+dx[0][0]+'-CYX'+dx[1][0] for i,dx in enumerate(self.disulfs) for j,y in enumerate(dx) if tailfres in y][0]
                  newcyxpdb=headpdb+myrealn+'.pdb'
                  shutil.move(pdbout,newcyxpdb)
                  pdbout=newcyxpdb
               
               #else: myrealn='CYX'+tailfres

               #print('pdbout',pdbout,file=sys.stdout , flush=True)
               self.replace_resname(pdbout,oldres='CYS',newres='CYX',remcap=True,removeH=False) #remove H atoms
            
               try:
                  capper=cap_w_pymol(inpdb=pdbout)
                  otmp,cap_run_success,conn,ligresnumber=capper.run()
               except: cap_run_success=False
               
               if(cap_run_success):
                  #update connectivity for caps
                  self.replace_resname(otmp,remcap=False,connects=conn,removeH=False)
                  shutil.move(otmp,pdbout)

               else:
                  print('    Error: capping unsuccessful for substructure with CYX: %s'%(pdbout.split('/')[-1]),file=sys.stdout , flush=True)
           if(cap_run_success and pdbout not in substructures):
              #print('pdbout1',pdbout.split('/')[-1],file=sys.stdout , flush=True)
              substructures.append(pdbout)

       
       return substructures
    
    
    def run(self):
      
        charges=dict()
        charges_min=dict()
        have_problems=[]

        cap_ligresnum=None
        #print('self.inpdb',self.inpdb,file=sys.stdout , flush=True)
        starting_pdb=self.inpdb.split('.')[0]+'_starting.pdb'
        shutil.copy(self.inpdb,starting_pdb)
        
        
        #CAP with ACE and NME
        if(self.ligname is not None):
           try:
              capper=cap_w_pymol(self.inpdb)
              inputFile,cap_run_success,connects,cap_ligresnum=capper.run()
           except: cap_run_success=False
           
           #shutil.copy(inputFile,inputFile.split('.')[0]+'_after_replace.pdb')           
           
           if not cap_run_success: 
              print('    Error: capping unsuccessful for substructure %s'%(self.inpdb.split('/')[-1]),file=sys.stdout , flush=True)
              return charges,False,True,have_problems,self.substructdir, charges_min
            
           #print('inputFile',inputFile,file=sys.stdout , flush=True)   
           #print('connects',connects,file=sys.stdout , flush=True)
           #print('cap_run_success',cap_run_success,file=sys.stdout , flush=True)  
           try:  
              self.replace_resname(inputFile,remcap=False,connects=connects)
           except:  
              print('    Error: adding connectivity %s'%(self.inpdb.split('/')[-1]),file=sys.stdout , flush=True)
              #for s in connects: print(s)
              return charges,False,True,have_problems,self.substructdir, charges_min
                         
        else:
           
           inputFile=self.inpdb

        if(inputFile is None):
           return charges,False,True,have_problems,self.substructdir, charges_min   

                 
        try:    
           
           oe_prepper=omega_tools(inpdb=inputFile,ligname=self.ligname,addH=True,debug=False)
           cplxFile,ligFile,onlylig,noligfound=oe_prepper.prep_prot()      
           #print('inputFile %s'%(inputFile),file=sys.stdout , flush=True)   
           
           
        except:
           print('    Error handling with omega for %s'%(inputFile),file=sys.stdout , flush=True) 
           return charges,False,True,have_problems,self.substructdir, charges_min  
                
        
        if(os.path.exists(cplxFile) and not noligfound):
           substructures=self.split_resid(cplxFile,splitlist=None)
           if(len(substructures)==0):
               return charges,onlylig,noligfound,have_problems,self.substructdir, charges_min
               
           titrater=titrate_resids(substructures,self.disulfs,self.substructdir)
           newfiles=titrater.run()

           
           for x in newfiles: 
               infnames=[x,ligFile]                                 
               #NOW MINIMIZE THINGS
               xnew=self.mindir+'/'+x.split('/')[-1]
               shutil.copy(x,xnew) 
               ligFile_new=self.mindir+'/'+ligFile.split('/')[-1]
               shutil.copy(ligFile,ligFile_new) 
                                         
               #first minimize complex with rdkit MMFF
               
               #minimizer=rdkit_tools(inpdb=xnew,ligsdf=ligFile_new,
               #                      prevdir=x.split('/')[-2])
               #print('inpdb',xnew,file=sys.stdout , flush=True)
               minimizer=xtb_gfnn(inpdb=xnew,ligsdf=ligFile_new,
                                  lig_resno=cap_ligresnum,
                                  prevdir=x.split('/')[-2])
                                                       
               minpdb=minimizer.run_min()  
               if(self.disulfs is not None and os.path.exists(minpdb)):
                  mincyx=[y[0] for x in self.disulfs for y in x if y[0] in minpdb]
                  if(len(mincyx)!=0):
                     self.replace_resname(minpdb,oldres='CYS',newres='CYX',remcap=False,removeH=False)
                  #print('self.disulfs',self.disulfs,file=sys.stdout , flush=True)
               #shutil.copy(minpdb,minpdb.split('.')[0]+'_after_min.pdb')
               #print('minpdb',minpdb,file=sys.stdout , flush=True)  
               #we can remove original ligand sdf since we dont need now
               if(os.path.exists(ligFile_new)) : os.remove(ligFile_new)
               if(os.path.exists(xnew)) : os.remove(xnew)
               
               if(os.path.exists(minpdb)):
                  newfiles2=[]
                  minpdbn=minpdb.split('.')[0]
                  minpdbp=minpdb.split(minpdbn)[0]
                  #parser=biopython_tools(minpdb.split('.')[0])
                  parser=biopython_tools(minpdbn,pdbpath=minpdbp)
                  opdb,minsubdir=parser.split_res()

                  for oo in opdb:
                      ooc=oo.split('.')[0].split('_')[-1]
                      if(ooc=='complex'): 
                         newfiles2.append(oo)

                  #now split ligand-protein                                     
                  for mypdb in newfiles2:
                     oe_prepper=omega_tools(inpdb=mypdb,ligname=self.ligname,
                                            cmplxdir=self.mindir,addH=False,
                                            keydir=minsubdir,debug=False)
                     proteinpdb,ligandsdf,onlylig,noligfound,cdict_min,have_problem=oe_prepper.prep_prot() 
                     if(noligfound):
                        if(os.path.exists(proteinpdb)): os.remove(proteinpdb)
                        if(os.path.exists(ligandsdf)): os.remove(ligandsdf)
                     else:   
                        if(len(list(charges_min.keys()))==0):
                           charges_min=cdict_min
                        else:
                           charges_min.update(cdict_min)                
                                             

        if(not noligfound):
           #os.rename(ligFile,self.substructdir+'/'+ligFile.split('/')[-1])
           shutil.move(ligFile,self.substructdir+'/'+ligFile.split('/')[-1])
        
        starting_pdb=self.inpdb.split('.')[0]+'_starting.pdb'
        shutil.move(starting_pdb,starting_pdb.split('_starting')[0]+'.pdb')
        
        return charges,onlylig,noligfound,have_problems,self.substructdir, charges_min
        
  
  
