import urllib.request as urllib2
import requests
import json
import argparse
import io
import os
import shutil

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']

def aimnet_handled_list():  
   #Get lists of chemical components that can be handled  
   inpath=os.path.dirname(os.path.abspath(__file__))  
   ccdpath= 'pdbx_types_chemical_components_dict' 
   chemical_components_path=os.path.join(inpath,ccdpath)

   #ions
   ions_json=os.path.join(chemical_components_path,'pdbx_type_HETAI.json') 
   #organics
   org_json=os.path.join(chemical_components_path,'pdbx_type_HETAIN.json')
   #peptide like organics
   atmp_json=os.path.join(chemical_components_path,'pdbx_type_ATOMP.json')
   
   ion_list=[]
   org_list=[]
   pep_list=[] 
       
   with open(ions_json) as json_file:
       ion_dict = json.load(json_file)
   with open(org_json) as json_file:
       org_dict = json.load(json_file)
   with open(atmp_json) as json_file:
       atomp_dict = json.load(json_file)
          
   for k,v in ion_dict.items():
       if(v['aimnet_defined']): ion_list.append(k)

   for k,v in org_dict.items():
       if(v['aimnet_defined']): org_list.append(k)

   for k,v in atomp_dict.items():
       if(v['aimnet_defined']): pep_list.append(k)    
     
       
   return  ion_list, org_list, pep_list
   



class fetch_json_mmcif():
    def __init__(self, inpdb_list,
                       pdb_outdir='mmcif_files',
                       json_out='binding_sites.json',
                       moltype='organic'):
                       
        self.pdbids=inpdb_list
        self.moltype=moltype 
        
        self.ion_list, self.org_list,self.pep_list=aimnet_handled_list()
        
        if(self.moltype=='organic'):
           self.chemical_list=self.org_list
           self.skip_list=self.ion_list
           self.skip_list.extend(self.pep_list)
           
        elif(self.moltype=='ion'):
           ion_list.append
           self.chemical_list=self.ion_list        
           self.skip_list=self.org_list
           self.skip_list.extend(self.pep_list)
                   
        elif(self.moltype=='peptide'):
           self.chemical_list=self.pep_list
           self.skip_list=self.ion_list
           self.skip_list.extend(self.org_list)
                                
        elif(self.moltype=='all'):
           self.chemical_list=org_list
           self.chemical_list.extend(self.ion_list)
           self.chemical_list.extend(self.pep_list)
           self.skip_list=[]
           
        self.chemical_list.append('HOH')
        self.chemical_list.extend(full_protein_residues)
        self.pdb_outdir=pdb_outdir
        
        self.binding_sites=dict()
        self.json_out=os.path.join(pdb_outdir,json_out)
        
        
   
    def get_mmcif(self,pdbid):
    
        redo_txt="https://pdb-redo.eu/db/"
        url=redo_txt+pdbid+'/'+pdbid+'_final.cif'
        fname=pdbid+'.cif'

        try:
            r = requests.get(url)
            text=r.text
            if('DOCTYPE html SYSTEM' not in text):
                 open(fname , 'wb').write(r.content)
                 if(not os.path.exists(self.pdb_outdir)): os.mkdir(self.pdb_outdir)
                 #os.rename(fname,self.pdb_outdir+'/'+fname)
                 shutil.move(fname,self.pdb_outdir+'/'+fname)
            else:
                 return False
        except: 
            return False

        return True 
       
    def get_sites(self,pdbid):
    
       SERVER_URL="https://www.ebi.ac.uk/pdbe/api/pdb/entry/binding_sites/"
       full_url = "%s/%s?pretty=%s" % (SERVER_URL,pdbid, str('true').lower())
       binding_sites=dict()
       
       try: 
          json_results = requests.get( full_url ).json()
          pdb_results=json_results[pdbid]
       
          for l in pdb_results:
              ligid=None
              is_aim=True
              aa_sites=[]
              
              for k,v in l.items(): 
                  
                  if(k=='ligand_residues'): 
                       ligid=v[0]['chem_comp_id']
                       ligrno=v[0]['author_residue_number']
                       ligch=v[0]['chain_id']
                      
                  #get only if ligand is organic and not ion/peptide like    
                  if(ligid in self.chemical_list):
                     is_aim=True 
                      
       
                     if(k=='site_residues'):
                       
                          for s in v: 
                              rname=s['chem_comp_id']
                              if(rname in full_protein_residues): 
                              
                                 rno=s['author_residue_number']
                                 rch=s['chain_id']
                                 if(rname in full_protein_residues or 
                                    rname not in self.skip_list):
                                        
                                       _s=[str(rname),str(rno),str(rch)]
                                       aa_sites.append(_s)                   
                           
                     if(k=='details'):
                         try:
                            SERVER_URL2 = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/summary/"
                            full_url2 = "%s/%s?pretty=%s" % (SERVER_URL2,ligid.lower(), str('true').lower()) 
                            
                            s_result = requests.get( full_url2 ).json()
                            summ=s_result[ligid][0]
                            name=summ['name']
                            chembl_id=summ['chembl_id']
                            inchi=summ['inchi']
                            inchi_key=summ['inchi_key']
                            stereoisomers=summ['stereoisomers']
                         except:
                            name=None
                            chembl_id=None
                            inchi=None
                            inchi_key=None
                            stereoisomers=None                     
       
       
                  else:  is_aim=False
       
              if(ligid is not None and is_aim):
                 ldict=dict()
                 summary=dict()
                 summary['resid_no']= str(ligrno) 
                 summary['resid_chain']= str(ligch) 
                 summary['name']=name
                 summary['chembl_id']=chembl_id
                 summary['inchi']=inchi
                 summary['inchi_key']=inchi_key
   
                 ldict['summary']=summary 
                      
                 mykey=str(ligid)+'_'+str(ligrno)+'_'+str(ligch) 
                 ldict['binding_site']= aa_sites
                  
                 binding_sites[mykey]=ldict
                        
       
       except: 
          return  binding_sites
           
       return  binding_sites  


    def save_json(self):
       
       with open(self.json_out, "w") as outfile: 
            json.dump(self.binding_sites, outfile, ensure_ascii=True, indent=4, 
                            separators=(',', ': '),sort_keys=False)
                        
       
    def run(self):
 
       for pdbid in self.pdbids:
           sites=self.get_sites(pdbid)
           if (len(sites.keys())!=0):
              have_mmcif=self.get_mmcif(pdbid)
              if(have_mmcif): 
                   self.binding_sites[pdbid]=sites      
              else:
                 redo_txt="https://pdb-redo.eu/db/"
                 url=redo_txt+pdbid+'/'+pdbid+'_final.cif'
                 print('Cannot fetch %s'%(url))
                  
       if(len(self.binding_sites.keys())==0):
           print('Cannot find any bindind site information')
           return  self.binding_sites, None
           
           
       self.save_json() 
       
       
       return self.binding_sites,self.json_out               
                
                
                    
        
