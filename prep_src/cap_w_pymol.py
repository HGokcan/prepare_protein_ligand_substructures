from pymol import editor
from pymol import stored
from pymol import cmd
import sys,os
import numpy as np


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
        
    def run(self):
        outpdb=self.inpdb.split('.')[0]+'_capped.pdb'
        run_success=True 
        
        cmd.reinitialize('everything')
                
                
        cmd.load(self.inpdb)           
        cmd.select('selected','resn NME')
        cmd.remove('selected')
        cmd.select('selected','resn ACE')
        cmd.remove('selected')           
                            
        #find residue number 
        cmd.select('selected','name CA')
        stored.list=[]
        
        cmd.iterate("selected","stored.list.append(resn)")
        resname=[x for x in stored.list]
        #print(resname)
        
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
        
        try:            
           #add caps
           for i,x in enumerate(is_first): 
                       
               if self.debug: print('add ace to N-',x,is_first_ch[i],is_first_name[i],file=sys.stdout , flush=True)  
                             
               current_cap='Cannot add ACE to %s%s%s-N'%(is_first_name[i],str(x),is_first_ch[i])
               editor.attach_amino_acid("name N and resi "+x+' and chain '+is_first_ch[i], 'ace')
               
               
               stored.list=[]
               cmd.select('selected_ace','resn ACE')
               cmd.iterate("selected_ace","stored.list.append(resi)")
               resids_ace=list(set([int(x) for x in stored.list]))
               new_ace=[rr for rr in resids_ace if rr not in prev_resids_ace]
               #print('new_ace',new_ace,is_first_name[i],str(x),is_first_ch[i])
               ace_connect.append([new_ace[-1],is_first_name[i],str(x),is_first_ch[i]])
               prev_resids_ace=[ss for ss in resids_ace]
               
               stored.list=[]

                       
           for i,x in enumerate(is_last):
                               
               if self.debug: print('add nme to C-',x,is_last_ch[i],is_last_name[i],file=sys.stdout , flush=True)
                                
               current_cap='Cannot add NME to %s%s%s-c'%(is_last_name[i],str(x),is_last_ch[i])
               editor.attach_amino_acid("name C and resi "+x+' and chain '+is_last_ch[i], 'nme')

               stored.list=[]
               cmd.select('selected_nme','resn NME')
               cmd.iterate("selected_nme","stored.list.append(resi)")
               resids_nme=list(set([int(x) for x in stored.list]))
               new_nme=[rr for rr in resids_nme if rr not in prev_resids_nme]
               
               #print('new_nme',new_nme,is_last_name[i],str(x),is_last_ch[i])
               nme_connect.append([new_nme[-1],is_last_name[i],str(x),is_last_ch[i]])
               prev_resids_nme=[ss for ss in resids_nme]
               
               stored.list=[]
               
                                            
        except:
           print('Error during capping: %s'%(current_cap),file=sys.stdout , flush=True)
           run_success=False
           outpdb=None

        if(run_success):
           #cmd.set('pdb_conect_all', 'on')
           cmd.save(outpdb)
           
        cmd.set('pdb_use_ter_records',1)

        
        #cmd.remove('selected_ace')
        #cmd.remove('selected_nme')
        #cmd.remove('selected_oxt')
                
        cmd.select('selected','all')
        cmd.remove('selected')
        
        
        cmd.delete(self.inpdb)
        cmd.delete('all')
        stored.list=[]
        
        
        connects=[ace_connect,nme_connect]
        
        return outpdb,run_success,connects                             



