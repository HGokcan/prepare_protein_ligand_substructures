from pymol import editor
from pymol import stored
from pymol import cmd
import sys,os,shutil
import numpy as np
#from Bio.PDB import PDBParser
from utils import cap_connectivity

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']


class cap_w_pymol():
    def __init__(self, inpdb,debug=False):
                       
        self.inpdb=inpdb
        self.debug=debug
        
    def cap_it(self,double_ace_skip=[],double_nme_skip=[],rerun=False):
        outpdb=self.inpdb.split('.')[0]+'_capped.pdb'
        run_success=True 
        
        cmd.reinitialize('everything')
                
                
        cmd.load(self.inpdb)       
        if(len(double_nme_skip)==0 and not rerun):    
           cmd.select('selected','resn NME')
           cmd.remove('selected')
        if(len(double_ace_skip)==0 and not rerun):  
           cmd.select('selected','resn ACE')
           cmd.remove('selected')           
                            
        #find residue number 
        cmd.select('selected','name CA')
        stored.list=[]
        
        cmd.iterate("selected","stored.list.append(resn)")
        resname=[x for x in stored.list]
        
        stored.list=[]
        cmd.iterate("selected","stored.list.append(resi)")

        try: 
           resids=[int(x) for i,x in enumerate(stored.list) if resname[i] in full_protein_residues] 
           newresname=[x for x in resname if x in full_protein_residues]      
        except:
           cmd.set('pdb_use_ter_records',1)
           cmd.select('selected','all')
           cmd.remove('selected')
           stored.list=[]
           run_success=False
           
           if self.debug: print('Have problems getting residues and residue names',file=sys.stdout , flush=True)
           
           return None,run_success,None
                
        #check OXT
        cmd.select('selected_oxt','name OXT')
        stored.list=[]
        cmd.iterate("selected_oxt","stored.list.append(resi)")
        resids_oxt=[int(x) for x in stored.list]
        if(len(resids_oxt)!=0):
            rtmp=[x for x in resids if x not in resids_oxt]
            resids=rtmp
                
        rchain=[]
        slist=[]
        chtypes=[]
        for i,r in enumerate(resids):
            myname=newresname[i]
            cmd.select('selected_ch','resi '+str(r)+' and resn '+myname)
            for ch in cmd.get_chains('selected_ch'):
               rchain.append(ch) 
               
               if self.debug: print(r,ch,myname,file=sys.stdout , flush=True)
                             
               if([r,ch,myname] not in slist): slist.append([r,ch,myname])
               if(ch not in chtypes): chtypes.append(ch)
               
        chtyp=np.sort(np.array(chtypes))
        
        #sometimes it needs sorting them by chains
        resids=[]
        rchain=[]
        resname=[]
        slist2=[]
        for i,ch in enumerate(chtyp):
            clist=[x for x in slist if x[1]==ch]
            for x in clist: 
                resids.append(x[0])
                rchain.append(x[1])
                resname.append(x[2])
                slist2.append([x[0],x[1]])
                
                if self.debug: print('for slist2',x[0],x[1],x,file=sys.stdout , flush=True)
               
                

        #find which residues needs capping
        #ACE
        is_first=[str(x) for i,x in enumerate(resids) if [(x-1),rchain[i]] not in slist2]
        is_first_ch=[rchain[i] for i,x in enumerate(resids) if [(x-1),rchain[i]] not in slist2]
        is_first_name=[resname[i] for i,x in enumerate(resids) if [(x-1),rchain[i]] not in slist2]
        #NME
        is_last=[str(x) for i,x in enumerate(resids) if [(x+1),rchain[i]] not in slist2]
        is_last_ch=[rchain[i] for i,x in enumerate(resids) if [(x+1),rchain[i]] not in slist2]
        is_last_name=[resname[i] for i,x in enumerate(resids) if [(x+1),rchain[i]] not in slist2]


        prev_resids_ace=[]
        prev_resids_nme=[] 
        ace_connect=[]
        nme_connect=[]

        if(len(double_ace_skip)==0):
           tmpl=[x for x in is_first]
           double_ace=[] #dict()
           double_ace_skip=[]
           for i,x in enumerate(is_first):
               z=[j for j,a in enumerate(tmpl) if x==a and j!=i]
               if(len(z)>0):
                  zz=[v for v in z if v not in double_ace] 
                  if i in double_ace: 
                     ss=[x,is_first_ch[i],is_first_name[i]]
                     double_ace_skip.append(ss)
                  double_ace.extend(zz)     

        if(len(double_nme_skip)==0):               
           tmpl=[x for x in is_last]
           double_nme=[] #dict()
           double_nme_skip=[]
           for i,x in enumerate(is_last):
               z=[j for j,a in enumerate(tmpl) if x==a and j!=i]
               if(len(z)>0):
                  zz=[v for v in z if v not in double_nme] 
                  if i in double_nme: 
                     ss=[x,is_last_ch[i],is_last_name[i]]
                     double_nme_skip.append(ss)
                  double_nme.extend(zz)

        try:            
           #add caps
           for i,x in enumerate(is_first): 
                
               ss=[x,is_first_ch[i],is_first_name[i]]
               
               if( (ss not in double_ace_skip and not rerun) or 
                   (ss in double_ace_skip and rerun)): 
                              
                  if self.debug: print('add ace to N-',x,is_first_ch[i],is_first_name[i],file=sys.stdout , flush=True)  
                             
                  current_cap='Cannot add ACE to %s%s%s-N'%(is_first_name[i],str(x),is_first_ch[i])
               
                  cmd.select('current_ace',"name N and resi "+x+' and chain '+is_first_ch[i])
                  #editor.attach_amino_acid("name N and resi "+x+' and chain '+is_first_ch[i], 'ace')
                  editor.attach_amino_acid("current_ace", 'ace')

                       
           for i,x in enumerate(is_last):

               ss=[x,is_first_ch[i],is_first_name[i]]
               if( (ss not in double_nme_skip and not rerun) or 
                   (ss in double_nme_skip and rerun)):
                                                   
                  if self.debug: print('add nme to C-',x,is_last_ch[i],is_last_name[i],file=sys.stdout , flush=True)
                                
                  current_cap='Cannot add NME to %s%s%s-c'%(is_last_name[i],str(x),is_last_ch[i])
                  editor.attach_amino_acid("name C and resi "+x+' and chain '+is_last_ch[i], 'nme')
                                            
        except:
           print('    Error during capping: %s'%(current_cap),file=sys.stdout , flush=True)
           run_success=False
           outpdb=None

                                   
        if(run_success):
           #cmd.set('pdb_conect_all', 'on')
           cmd.save(outpdb)
           
        cmd.set('pdb_use_ter_records',1)
                
        cmd.select('selected','all')
        cmd.remove('selected')
        
        
        cmd.delete(self.inpdb)
        cmd.delete('all')
        stored.list=[]
        
                  
        return outpdb,run_success,double_ace_skip,double_nme_skip 


    def run(self):
    
        try:
           #outpdb,run_success,connects,a,b=self.cap_it(rerun=False)
           outpdb,run_success,a,b=self.cap_it(rerun=False)
           
        except:
           run_success=False
           outpdb=None    
           #connects=None   
           #return outpdb,run_success,connects
        
        if(outpdb is None): return None,False,None

        #shutil.copy(outpdb,outpdb.split('.')[-1]+'_cap1.pdb') 
        if(len(a)!=0 or len(b)!=0):
           #print('\n',file=sys.stdout , flush=True)
           #print('a',a,file=sys.stdout , flush=True)
           #print('b',b,file=sys.stdout , flush=True)
           #print('\n',file=sys.stdout , flush=True)
           
           shutil.move(outpdb,self.inpdb)

           try:
              #outpdb,run_success,connects,_a,_b=self.cap_it(double_ace_skip=a,double_nme_skip=b,rerun=True)
              outpdb,run_success,_a,_b=self.cap_it(double_ace_skip=a,double_nme_skip=b,rerun=True)
           except:
              run_success=False
              outpdb=None  
              #connects=None  
              #return outpdb,run_success,connects  
           
           if(outpdb is None): return None,False,None

         
        if(run_success and outpdb is not None):
          if(os.path.exists(outpdb)):
            #shutil.copy(outpdb,outpdb.split('.')[-1]+'_cap2.pdb')
            connects,ligresnumber=cap_connectivity(outpdb)


           
        return outpdb,run_success,connects,ligresnumber           
        
        
        
    
