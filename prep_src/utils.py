import sys,os,shutil
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import PDBParser

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE']
                       
def add_ace_conn(infile,connects=None):
            
   file = open(infile, "r")
   lines = file.readlines()
   file.close()
   new_lines = []

  
   for line in lines:
   
       for aa_res in full_protein_residues: line=line.replace('A'+aa_res, ' '+aa_res)      
       if('END' not in line and 'MASTER' not in line and 'MODEL' not in line):
          nline=line
          if('CH3 NME' in line):nline=line.replace('CH3 NME', 'C   NME')
          new_lines.append(nline)
          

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
          aidx=[l.strip().split()[1] for l in new_lines if nmeline in l][0]
          ridx=[l.strip().split()[1] for l in new_lines if resline in l][0]
          conr='CONECT  %3s  %3s\n'%(str(aidx),str(ridx))
          #print(conr)
          con_rec.append(conr)
          new_lines.append(conr)
                        

   new_lines.append('END\n')
                 
   file = open(infile, "w")
   file.writelines(new_lines)
   file.close()



def check_covalent(infile,ligname):

   iscovalent=False
   pdb_info = MMCIF2Dict(infile)
   if('_entity_poly.pdbx_seq_one_letter_code' in pdb_info.keys()):
       seq=str(pdb_info['_entity_poly.pdbx_seq_one_letter_code'])
       seq2=seq.split('(')
       if(len(seq2)>1): 
           iscovalent=True
           
   if(not iscovalent):
      if('_struct_conn.conn_type_id' in pdb_info.keys()):
         x=pdb_info['_struct_conn.id']
         y=pdb_info['_struct_conn.conn_type_id']
         z=pdb_info['_struct_conn.ptnr1_label_comp_id']
         w=pdb_info['_struct_conn.ptnr2_label_comp_id']
         for i,c in enumerate(x):
             yi=y[i]
             if('covale' in c and 'covale' in yi):
               if z[i]==ligname or w[i]==ligname:
                   iscovalent=True
                
                
   return iscovalent
  
def check_cap_lig_nums(inpdb,structure):

    resids = structure.get_residues()
    resid_list=list(resids)
    rnums=[int(r.get_full_id()[3][1]) for r in resid_list]
    acenums=[int(r.get_full_id()[3][1]) for r in resid_list if r.get_resname()=='ACE']
    nmenums=[int(r.get_full_id()[3][1]) for r in resid_list if r.get_resname()=='NME']
    
    new_ligrno=None
    ligresnumber=None
    
    LIG=[r for r in resid_list if r.get_resname().strip() not in full_protein_residues and r.get_resname().strip()!='HOH']
    #print('LIG',LIG,file=sys.stdout , flush=True)
    #print([r.get_resname() for r in resid_list])
    if(len(LIG)!=0):
       ligres=LIG[0]
       #print('ligres',ligres,file=sys.stdout , flush=True)
       ligname=ligres.get_resname().strip()
       ligrno=int(ligres.get_full_id()[3][1])
       ligresnumber=ligrno
       exist_res=[x for x in acenums if x==int(ligrno)]
       if(len(exist_res)>0):
          largest_rno=max(rnums)
          new_ligrno=largest_rno+1
          ligresnumber=new_ligrno
    
    if(new_ligrno is not None):
       print('    Ligand and a cap has same residue number',file=sys.stdout , flush=True)
       print('      replacing ligand residue number from %d to %d in %s'%(ligrno,new_ligrno,inpdb.split('/')[-1]),file=sys.stdout , flush=True)
       #shutil.copy(inpdb,inpdb.split('.')[0]+'_0.pdb')
       file = open(inpdb, "r")
       lines = file.readlines()
       file.close()
       newlines=[]
       for l in lines:
           nl=l
           if(ligname in l):
              lrno=l[22:26].strip()
              nl=l.replace(lrno,str(new_ligrno))
           newlines.append(nl)
       
       file = open(inpdb, "w")
       file.writelines(newlines)
       file.close() 

       pdbparser = PDBParser(PERMISSIVE=1, QUIET=1)
       structure = pdbparser.get_structure("structure", inpdb)
       resids = structure.get_residues()
       resid_list=list(resids)
       
    

    return  resids,resid_list,ligresnumber
    
          
def cap_connectivity(inpdb):     
              
    #shutil.copy(inpdb,inpdb.split('.')[0]+"_conn_bef.pdb")          
    pdbparser = PDBParser(PERMISSIVE=1, QUIET=1)
    structure = pdbparser.get_structure("structure", inpdb)
    
    
    resids,resid_list,ligresnumber=check_cap_lig_nums(inpdb,structure)
     
    ace_connect_res=[]          
    for i,r in enumerate(resid_list) :
        if r.get_resname()=='ACE':
            if(resid_list[i+1].get_resname() in full_protein_residues):
                rr=resid_list[i+1]  
                #print('resid_list[i+1]',rr.get_resname(),rr.get_full_id(),file=sys.stdout , flush=True)
            elif(resid_list[i+2].get_resname() in full_protein_residues):  
                rr=resid_list[i+2]
                #print('resid_list[i+2]',rr.get_resname(),rr.get_full_id(),file=sys.stdout , flush=True)
            ace_connect_res.append([rr,r])    

    nme_connect_res=[]          
    for i,r in enumerate(resid_list) :
        if r.get_resname()=='NME':
            if(resid_list[i-1].get_resname() in full_protein_residues):
                rr=resid_list[i-1]  
                #print('resid_list[i-1]',rr.get_resname(),rr.get_full_id(),file=sys.stdout , flush=True)
            elif(resid_list[i-2].get_resname() in full_protein_residues):  
                rr=resid_list[i-2]
                #print('resid_list[i-2]',rr.get_resname(),rr.get_full_id(),file=sys.stdout , flush=True)
            nme_connect_res.append([rr,r])    
                                                       
    #ace_connect_res=[ [resid_list[i+1],r] for i,r in enumerate(resid_list) if r.get_resname()=='ACE' ]
    #nme_connect_res=[ [resid_list[i-1],r] for i,r in enumerate(resid_list) if r.get_resname()=='NME']

    ace_connect=[ [str(x[1].get_full_id()[3][1]),x[0].get_resname(),str(x[0].get_full_id()[3][1]),x[0].get_full_id()[2]]  for i,x in enumerate(ace_connect_res)]
    #for i in ace_connect: print('ace_connect',i,file=sys.stdout , flush=True)
    nme_connect=[ [str(x[1].get_full_id()[3][1]),x[0].get_resname(),str(x[0].get_full_id()[3][1]),x[0].get_full_id()[2]]  for i,x in enumerate(nme_connect_res)]
    #for i in nme_connect: print('nme_connect',i,file=sys.stdout , flush=True)
    connects=[ace_connect,nme_connect]

    #shutil.copy(inpdb,inpdb.split('.')[0]+"_conn_after.pdb") 
        
    return connects,ligresnumber
    
    
            
                            
