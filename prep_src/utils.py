import sys,os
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
   
def cap_connectivity(inpdb):     
              
    pdbparser = PDBParser(PERMISSIVE=1, QUIET=1)
    structure = pdbparser.get_structure("structure", inpdb)
    resids = structure.get_residues()
    resid_list=list(resids)

    ace_connect_res=[ [resid_list[i+1],r] for i,r in enumerate(resid_list) if r.get_resname()=='ACE' ]
    nme_connect_res=[ [resid_list[i-1],r] for i,r in enumerate(resid_list) if r.get_resname()=='NME']

    ace_connect=[ [str(x[1].get_full_id()[3][1]),x[0].get_resname(),str(x[0].get_full_id()[3][1]),x[0].get_full_id()[2]]  for i,x in enumerate(ace_connect_res)]
    nme_connect=[ [str(x[1].get_full_id()[3][1]),x[0].get_resname(),str(x[0].get_full_id()[3][1]),x[0].get_full_id()[2]]  for i,x in enumerate(nme_connect_res)]
    #for i in nme_connect: print(i)
    connects=[ace_connect,nme_connect]
    
    return connects
    
    
            
                            
