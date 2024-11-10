import sys,os
import shutil
from ambertools import prep_w_amber

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']

class titrate_resids():

    def __init__(self, substructures,disulfs,outdir,debug=False):
                       
        self.substructures=substructures
        self.disulfs=disulfs
        self.outdir=outdir
        self.debug=debug
        
        self.prot_states={'ASP':'ASH','GLU':'GLH','LYS':'LYN',
                          'HIS':['HIE','HID','HIP'],
                          'CYS':'CYM'} #CYX for disulfide bridge, CYM for unprotonated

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
                         #ATOM     12  CG  LEU A1398      16.259  21.541  21.366  1.00 41.26           C
                         
                         if(len(line.strip().split())>5):
                            #lrno=line.strip().split()[5]
                            lrno=line[22:26].strip()
                            if(lrno==newresno):
                               nline=line.replace(oldres, newres)  
                      else:   
                         nline=line.replace(oldres, newres)      

                      #print('in replace newline',file=sys.stdout , flush=True)
                      #print(line[20:22],file=sys.stdout , flush=True)
                      #print(line[22:26],file=sys.stdout , flush=True)
                      #print(nline,file=sys.stdout , flush=True)

                 new_lines.append(nline)
                      
              else:
                 if('NME' not in line and 'ACE' not in line):
                    nline=line
                    new_lines.append(nline)

              if('END' in line): new_lines.append(line)
 
       
       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()

    def replace_cys_cyx(self,infile):
    
       file = open(infile, "r")
       lines = file.readlines()
       file.close()
       
       new_lines = []
       for line in lines:
           mylist=line.split()

           nline=line  
           if(len(mylist)>=7):
              rname=mylist[3].strip()
              rchain=mylist[4].strip()
              rnum=mylist[5].strip()
              if(rname=='CYS'):
                 replaced=False
                 for xx in self.disulfs:
                     ds1=xx[0]
                     ds2=xx[1]
                     ds1no=ds1[0]
                     ds1ch=ds1[1]
                     ds2no=ds2[0]
                     ds2ch=ds2[1]
                     
                     if(rnum==ds1no and rchain==ds1ch):
                        nline=line.replace('CYS', 'CYX')
                        replaced=True
                     elif(rnum==ds2no and rchain==ds2ch):   
                        nline=line.replace('CYS', 'CYX')
                        replaced=True

                 if (not replaced):
                     nline=line
              else:
                 nline=line                       
   
           new_lines.append(nline)        

       file = open(infile, "w")
       file.writelines(new_lines)
       file.close()

    def get_cyx_connect(self,infile):
        file = open(infile, "r")
        lines = file.readlines()
        file.close()
       
        cyx_lines = []
        new_lines = []
        aindices=[]
        cyx_arr=[] 
        for line in lines:
            mylist=line.split()  
            if(mylist[0]!='END' and mylist[0]!='TER' and len(mylist)>5):
               aidx=mylist[1].strip()
               aname=mylist[2].strip()
               rname=mylist[3].strip()
               rchain=mylist[4].strip()
               rnum=mylist[5].strip()
               if(rname=='CYX' and aname=='SG'): 
                  cyx_lines.append(line)
                  aindices.append(aidx)
                  cyx_arr.append([rnum,rchain])
               new_lines.append(line)
               
        
        if(len(cyx_lines)==2):
           #CONECT  731 1329
           #CONECT   49   85
           txt='CONECT%5s%5s\n'%(aindices[0],aindices[1])
           new_lines.append(txt)
           
        else:
            for xx in self.disulfs:
                ds1=xx[0]
                ds2=xx[1]
                a1=None
                a2=None
                if(ds1 in cyx_arr): a1=cyx_arr.index(ds1)
                if(ds2 in cyx_arr): a2=cyx_arr.index(ds2)
                if(a1 is not None and a2 is not None):
                   txt='CONECT%5s%5s\n'%(aindices[a1],aindices[a2])
                   new_lines.append(txt)

        new_lines.append('END\n')
        
        file = open(infile, "w")
        file.writelines(new_lines)
        file.close()                                         


    def titrate_1res(self,protsubs,opdb,current_files=None):
       newfiles=[] 


       for _ii,_xx in enumerate(protsubs):
          pdbstr=opdb.split(_xx)
          x=_xx[:3]
          y=_xx.split(x)[-1]
          #print('_xx:',_xx,file=sys.stdout , flush=True)
          #print('_xx[:3]',_xx[:3],file=sys.stdout , flush=True)
          #print('_xx.split(x)[-1]',_xx.split(x)[-1],file=sys.stdout , flush=True)
          if(x=='HIS'):
             newpdb=[]
             newr=[]     
             for xx in self.prot_states[x]:
                 pdbxx= pdbstr[0]+xx+str(y)+pdbstr[1]
                 newpdb.append(pdbxx)   
                 newr.append(xx) 
                      
          else: 
             newpdb=[pdbstr[0]+self.prot_states[x]+str(y)+pdbstr[1]]
             newr=[self.prot_states[x]]   
             #print('newpdb',newpdb,file=sys.stdout , flush=True)    
             #print('newr',newr,file=sys.stdout , flush=True)   
          
          for i,pdb in enumerate(newpdb):
              outpdbf=self.outdir+'/'+pdb.split('/')[-1]
              
              pdbx=pdb.split('/')[-1].split('_')[-1].split('.')[0]
              pdby=outpdbf.split('/')[-1].split('_')[-1].split('.')[0]
              
              #print('pdb',pdb,file=sys.stdout , flush=True)
              #print('outpdbf',outpdbf,file=sys.stdout , flush=True)
              #print('pdbx',pdbx,file=sys.stdout , flush=True)
              #print('pdby',pdby,file=sys.stdout , flush=True)
              
              #print('current_files',current_files,file=sys.stdout , flush=True)
              titrate=True
              if(current_files is not None): 
                 if(pdbx in current_files): titrate=False
                 
              #print('is titrate',titrate,file=sys.stdout , flush=True)
              
              if(titrate):   
                 pdbres=pdb.split('/')[-1].split('_')[-1].split('.')[0].split('-')
                 pdbaa=[r[:3] for r in pdbres]

                 
                 if self.debug:
                    if(x=='GLU' or x=='ASP'):

                       print('pdbres:',pdbres,file=sys.stdout , flush=True)
                       print('pdbaa :',pdbaa,file=sys.stdout , flush=True)
                       print('oldres:',x,file=sys.stdout , flush=True)
                       print('newres:',newr[i],file=sys.stdout , flush=True)
                       print('newnum:',str(y),file=sys.stdout , flush=True)
                       print('-----',file=sys.stdout , flush=True)
                            
                 if(os.path.exists(opdb) and 'HIS' not in pdbaa):
                    shutil.copy(opdb,pdb)
                    #print('oldres',x,file=sys.stdout , flush=True)
                    #print('newres',newr[i],file=sys.stdout , flush=True)
                    #print('newresno',str(y),file=sys.stdout , flush=True)
                    
                    self.replace_resname(pdb,oldres=x,newres=newr[i],newresno=str(y))
                    leaper=prep_w_amber(pdb)
                    leap_success=leaper.run()
                    if(leap_success):
                       #os.rename(pdb,outpdbf)
                       shutil.move(pdb,outpdbf)
                       newmolf=outpdbf                                       
                       if(os.path.exists(newmolf)):  newfiles.append(newmolf)
                           
       return newfiles

    def run(self):
    
        prot_state_keys=list(self.prot_states.keys())
        mol2files=[]
        newfiles=[]
        
        titrated=[]
        add_h_pdb=[]
        for opdb in self.substructures:
            opdb_res=opdb.split('.')[0].split('_')[-1].split('-')         
            
            #first check for CYX
            cyxres=[x for x in opdb_res if x[:3]=='CYX']
      
            if(len(cyxres)!=0):
               self.replace_cys_cyx(opdb)               
            
            protsubs=[x for x in opdb_res if x[:3] in prot_state_keys and x[:3]!='CYX']
            
            #if(len(protsubs)==0 and len(cyxres)==0): print('titrating %s\n'%(opdb))
            #print('titrating: ',opdb,file=sys.stdout , flush=True)
            
            opdb_newfiles=[]
            
            for i,ii in enumerate(protsubs):
                #print('protsub',ii,file=sys.stdout , flush=True)
                if(i==0):
                   outfiles=self.titrate_1res(protsubs,opdb)
                   #for xxx in outfiles: print('titrate1res',xxx,file=sys.stdout , flush=True)
                   newfiles.extend(outfiles)
                   prev_outfiles=outfiles
                   for oo in newfiles: 
                       oot=oo.split('/')[-1].split('_')[-1].split('.')[0]
                       titrated.append(oot)
 
                else:
                   outappend=[]
                   for f in prev_outfiles:
                       f_res=f.split('.')[0].split('_')[-1].split('-')
                       new_protsubs=[x for x in f_res if x[:3] in prot_state_keys and x[:3]!='CYX'] 

                       if(len(new_protsubs)!=0):
                          for new_protsub in new_protsubs:
                             
                             outfiles=self.titrate_1res([new_protsub],f,current_files=titrated)
                             outappend.extend(outfiles)
                             
                             tmpnf=[oo for oo in outfiles if oo not in newfiles]
                             newfiles.extend(tmpnf)
                             for oo in newfiles:
                                 oot=oo.split('/')[-1].split('_')[-1].split('.')[0]
                                 if(oot not in titrated): titrated.append(oot)
         
                   prev_outfiles=outappend
                      
            if(len(cyxres)!=0):
                self.get_cyx_connect(opdb) #add connect to pdb 
                #os.rename(opdb,self.outdir+'/'+opdb.split('/')[-1])
                shutil.move(opdb,self.outdir+'/'+opdb.split('/')[-1])
                newmolf=self.outdir+'/'+opdb.split('/')[-1]                
                newfiles.append(newmolf)
                
            if os.path.exists(opdb):
               ores=[x[:3] for x in opdb_res]
               if('HIS' not in ores):        
                  #os.rename(opdb,self.outdir+'/'+opdb.split('/')[-1])
                  shutil.move(opdb,self.outdir+'/'+opdb.split('/')[-1])
                  newmolf=self.outdir+'/'+opdb.split('/')[-1]
                  newfiles.append(newmolf)

               else:
                  os.remove(opdb)
          
                             
        return newfiles


