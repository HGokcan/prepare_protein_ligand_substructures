import sys,os
import json
import numpy as np
import bisect
import glob
import shutil 

#from cap_w_pymol import cap_w_pymol
from biopython_tools import biopython_tools
from prepare_complex import prepare_protein
from utils import check_covalent

full_protein_residues=['ALA', 'ASN', 'CYS', 'CYX', 'CYM', 
                       'GLU', 'GLH', 'HIS', 'HIE', 'HID',
                       'HIP', 'LEU', 'MET', 'PRO', 'THR', 
                       'TYR', 'ARG', 'ASP', 'ASH', 'GLN', 
                       'GLY', 'ILE', 'LYS', 'LYN', 'PHE', 
                       'SER', 'TRP', 'VAL', 'NME', 'ACE',
                       'HOH','WAT']
                                    
                                    
class extract_substructure():
    def __init__(self, injson,outdir=None,
                       otype='pdb',
                       inpath=None,
                       protonate=False,
                       input_type='cif',
                       mindir='minimized_fragments',
                       substructdir='substructures',
                       binding_site_pdbdir='binding_site_pdbs',
                       final_outdir='final_substructures',
                       
                       
                       debug=False):
                       
        self.injson=injson
        
        with open(self.injson) as json_file:
             self.json_data = json.load(json_file) 
        
        self.filtered=False
        self.cutoff=5.0
        
        self.final_outdir=final_outdir
        if(not os.path.exists(self.final_outdir)): os.mkdir(self.final_outdir)
                 
                 
        self.mindir=mindir
        if(not os.path.exists(self.mindir)): os.mkdir(self.mindir)
        
        self.substructdir=substructdir
        if(not os.path.exists(self.substructdir)): os.mkdir(self.substructdir)
         
        self.binding_site_pdbdir=binding_site_pdbdir
        if(not os.path.exists(self.binding_site_pdbdir)): os.mkdir(self.binding_site_pdbdir)
        
        
        if(inpath is None):
           print('please provide path for input files with inpath',file=sys.stdout , flush=True)
           sys.exit(-1)
        else:   
           self.pdbpath=inpath
        
        self.otype=otype
        self.protonate=protonate
        self.debug=debug
        
       
        self.input_type=input_type
        
           

    def save_filtered(self):
      savedir=self.final_outdir 
      new_json_name=self.injson.split('/')[-1].split('.')[0]+"_filtered.json" 
      new_json=os.path.join(savedir,new_json_name)
       
      with open(new_json, 'w+') as new_jsonf:
           json.dump(self.json_data, new_jsonf, ensure_ascii=True, indent=4, sort_keys=False)
        
      return new_json
      
              
    #compute distances between residues and check if they are far
    def is_neighbor(self,resid1,resid2,rcut):

        coord1=[atom.coord for atom in resid1]
        coord2=[atom.coord for atom in resid2]
        distances=[]
        for c1 in coord1:
            for c2 in coord2:
                diff_vector=c1-c2
                distances.append(np.sqrt(np.sum(diff_vector * diff_vector)))
       
        distances=np.array(distances)        
        if(len(distances[distances<=rcut])==0): return False,distances
        else: return True,distances 
    
    def get_liginfo(self,indict,rnums,rchain):
        #ligand/ion information from json dict
        ligno=indict['summary']['resid_no']
        ligch=indict['summary']['resid_chain']
        #find our index within the structure we parsed
        lidx=[i for i,x in enumerate(rnums) if (rchain[i]==ligch and x==int(ligno))]
        
        return ligno,ligch,lidx

    def sort_sites(self,sites,disulf_sites=[]):
    
        _a=[int(y[0]) for y in sites]
        _b=[y[1] for y in sites]
        _c=[y[2] for y in sites]
        _aa=[int(y[0]) for y in disulf_sites]
        _bb=[y[1] for y in disulf_sites]

        bdiff=[c for i,c in enumerate(_bb) if c not in _b ] 
        chains=_b

        if(len(bdiff)>0): 
            chains.extend(bdiff)
        ch_types=list(np.sort(list(set(chains))))

        _anew=[]
        _bnew=[]
        _cnew=[]  
        
        for ii,cht in enumerate(ch_types):

            atmp0=[xx for i,xx in enumerate(_a) if _b[i]==cht]
            atmp0i=[i for i,xx in enumerate(_a) if _b[i]==cht]
            atmp=list(np.sort(np.array(atmp0)))
            atmpidx=list(np.argsort(np.array(atmp0)))
            atmpi=[atmp0i[jj] for jj in atmpidx]
            
            btmp=[_b[xx] for i,xx in enumerate(atmpi)]
            ctmp=[_c[xx] for i,xx in enumerate(atmpi)]

            _anew.append(atmp)
            
            _bnew.append(btmp) 
            _cnew.append(ctmp)
            
        
        for i,cht in enumerate(ch_types):
            for ii,xx in enumerate(_aa):
                if(_bb[ii]==cht and xx not in _anew[i]):
                   bisect.insort(_anew[i], xx)
                   idx=_anew[i].index(xx)
                   _bnew[i].insert(idx, cht)
                   _cnew[i].insert(idx, 'CYS')
    
        new_sites=[]
        for i,a in enumerate(_anew):
            xx=[[str(x),_bnew[i][j],_cnew[i][j]] for j,x in enumerate(a)]
            if(xx not in new_sites):
               if self.debug:     
                  print('in sort adding: ',xx,file=sys.stdout , flush=True)
                      
               new_sites.extend(xx)
        
        return new_sites
    
    def get_if_disulf(self,resid_list,rnums,rchain,sites):

        cys_resids=[x for i,x in enumerate(resid_list) if x.get_resname()=='CYS']
        resnames=[x.get_resname() for x in resid_list]
        disulf_sites=[]
        disulf_pairs=[]

        for j,x in enumerate(sites):       
            
            _a=int(x[0]) #resnum of site
            _b=x[1] #chain of site
            _c=x[2]
                        
            nidx=[i for i,xx in enumerate(rnums) if (rchain[i]==_b and xx==_a)][0]
            
            drno=None
            if(resnames[nidx]=='CYS'):
               maincys=[str(resid_list[nidx].get_full_id()[3][1]),resid_list[nidx].get_full_id()[2],resid_list[nidx].get_resname()]   
               cysres=resid_list[nidx]

               coord0= [atom.coord for atom in cysres if atom.get_name()=='SG'][0]
               for i,r in enumerate(cys_resids):
                   if(r!=cysres):
                      coord1=[atom.coord for atom in r if atom.get_name()=='SG'][0]
                      diff_vector=coord0-coord1
                      dist=np.sqrt(np.sum(diff_vector * diff_vector))
                      if(dist<=2.1): 
                      
                         disulfide=r
                         drno=[xx.get_full_id()[3][1] for xx in resid_list if xx==disulfide][0]
                         drch=[xx.get_full_id()[2] for xx in resid_list if xx==disulfide][0]
                         dridx=[i for i,xx in enumerate(resid_list) if xx==disulfide][0]
                         disulfr=[str(drno),drch,r.get_resname()]
                         
                         disulf_sites.append(disulfr)  
                         disulf_pairs.append([maincys,disulfr])
          
        if self.debug:                 
           for ss in sites: 
               print('in disulfide',ss,file=sys.stdout , flush=True)
           for ss in disulf_sites: 
               print('in disulfide-ds',ss,file=sys.stdout , flush=True)
                 
                                
        if(len(disulf_pairs)!=0):        
           new_sites=self.sort_sites(sites,disulf_sites=disulf_sites)
        else:
           new_sites=sites
           
        if self.debug:                
           for ss in new_sites: 
               print('in disulfide after sort',ss,file=sys.stdout , flush=True)
           print('\n',file=sys.stdout , flush=True)    
                               
        return  disulf_sites,disulf_pairs,new_sites           
        
    def remove_distant_res(self,sites,rnums,rchain,resid_list,lidx):
    
        include_site_idx=[]
        existing_rnum_rch=[]
        rnames=[x.get_resname() for x in resid_list]

        for j,x in enumerate(sites):
            _a=int(x[0]) #resnum of site
            _b=x[1] #chain of site

            #find our index within the structure we parsed
            nidx=[i for i,xx in enumerate(rnums) if (rchain[i]==_b and xx==_a)]
            
            nidx=[i for i,xx in enumerate(rnums) if (rchain[i]==_b and xx==_a)]
            

            #find out if this residue is actually close enough
            isclose,distances=self.is_neighbor(resid_list[lidx[0]],resid_list[nidx[0]],self.cutoff)

            if(isclose or  [str((_a-1)),_b] in existing_rnum_rch):

                _rno=rnums[nidx[0]]
                _rch=rchain[nidx[0]]
                _rname=rnames[nidx[0]]
                existing_rnum_rch.append([_rno,_rch])
                chklist=[str(_rno),_rch,_rname]
                include_site_idx.append(chklist)

        return include_site_idx

    def add_missing_spaces(self,original_sites,rnums,resid_list):

        proline_res=[[str(r.get_full_id()[3][1]),r.get_full_id()[2],r.get_resname()] for r in resid_list if r.get_resname()=='PRO']
        proline_resi=[i for i,r in enumerate(resid_list) if r.get_resname()=='PRO']

        sites=[] 
        missing_residue=False
        for i,ss in enumerate(original_sites):

            x=ss[0]
            y=ss[1]
            z=ss[2]

            #we need to make sure x is in cif file
            #sometimes cif files from pdb-redo doesnt involve them when residue is HOH
            '''
            prev=21 x=23 space=2 add x-1=22
            prev=21 x=24 space=3 add x-1=23,x-2=22
            prev=21 x=25 space=4 add x-1=24,x-2=23,x-3=22
            '''

            if(i!=0 and int(x) in rnums and z!='HOH'):
                space=int(x)-prev_res
                 
                if( (1<space<=4) and (y==prev_chn) ):
                    
                    if(space==4):
                       myname_1=[r.get_resname() for r in resid_list if r.get_full_id()[3][1]==int(x)-3 and r.get_full_id()[2]==y]
                       if(len(myname_1)!=0):
                           
                          a1=[str(int(x)-3),y,myname_1[0]] 
                          if(a1 not in sites  and (int(x)-3) in rnums and 
                             myname_1[0] in full_protein_residues): 
                              sites.append(a1)

                       else:  missing_residue=True   
                                                                                     
                    if(space>=3):
                       myname_2=[r.get_resname() for r in resid_list if r.get_full_id()[3][1]==int(x)-2 and r.get_full_id()[2]==y]
                       if(len(myname_2)!=0):
                     
                           a2=[str(int(x)-2),y,myname_2[0]]
                           if(a2 not in sites  and (int(x)-2) in rnums and 
                               myname_2[0] in full_protein_residues): 
                               sites.append(a2)
                               
                       else:  missing_residue=True 
                                                  
                    if(space>=2):        
                       myname_3=[r.get_resname() for r in resid_list if r.get_full_id()[3][1]==int(x)-1 and r.get_full_id()[2]==y]
                       if(len(myname_3)!=0):
                           
                          a3=[str(int(x)-1),y,myname_3[0]] 
                          if(a3 not in sites  and (int(x)-1) in rnums and 
                              myname_3[0] in full_protein_residues): 
                              sites.append(a3)
                              
                       else:  missing_residue=True 
            
            if(int(x) in rnums):
               prev_res=int(x)
               prev_chn=y            
               sites.append([x,y,z])  

        #when proline is first/last in the substructure, capping has issues
        #so add prev&next to any proline in the substructure is they are not there
        for i,x in enumerate(proline_res):
            if(x in sites):
               pro_i=proline_resi[i]
               
               _r=resid_list[pro_i-1]
               _rprev=[str(_r.get_full_id()[3][1]),_r.get_full_id()[2],_r.get_resname()]
               
               _r=resid_list[pro_i+1]
               _rnext=[str(_r.get_full_id()[3][1]),_r.get_full_id()[2],_r.get_resname()]
               
               if(_rprev not in sites): sites.append(_rprev)
               if(_rnext not in sites): sites.append(_rnext)   
        
        return sites,missing_residue
                        
    def get_siteinfo(self,indict,rnums,rchain,resid_list,lidx,ligname):

        rnames=[x.get_resname() for x in resid_list]
        ligresno=str(resid_list[lidx[0]].get_full_id()[3][1])
        ligchain=resid_list[lidx[0]].get_full_id()[2]
        ligsite=[ligname,ligresno,ligchain]
        
        full_prot_sites=[]
        for i,r in enumerate(rnums):
            ss=[rnames[i],str(r),rchain[i]]
            full_prot_sites.append(ss)
        
        #information from json dict for residues that interacts with the ligand above
        original_sites0=[]
        for x in indict['binding_site']:
            if ( ( (x[0]==ligname and x==ligsite) or x[0] in full_protein_residues) and
                   x in full_prot_sites):
                   original_sites0.append([x[1],x[2],x[0]])
            
        #original_sites0= [ [x[1],x[2],x[0]] for x in indict['binding_site'] if ((x[0]==ligname and x==ligsite) or x[0] in full_protein_residues)]

        if self.debug:                 
           print('\n',file=sys.stdout , flush=True)
           print('before original loop sort',file=sys.stdout , flush=True)
           for ii,ss in enumerate(original_sites0):
               print(ss,file=sys.stdout , flush=True)    
           print('----\n',file=sys.stdout , flush=True) 
                       
                   
        original_sites=self.sort_sites(original_sites0)
        if self.debug:           
           print('\n',file=sys.stdout , flush=True)
           print('before remove loop',file=sys.stdout , flush=True)
           for ii,ss in enumerate(original_sites):
               print(ss,file=sys.stdout , flush=True)    
           print('----\n',file=sys.stdout , flush=True) 
                       
          
        #First remove distant residues
        #include_site_idx=self.remove_distant_res(original_sites,rnums,rchain,resid_list,disulf_sites,lidx)
        sites=self.remove_distant_res(original_sites,rnums,rchain,resid_list,lidx)
        original_sites=sites
        if self.debug:                
           print('\n',file=sys.stdout , flush=True)
           print('after removing distance',file=sys.stdout , flush=True)
           for ss  in original_sites: print(ss,file=sys.stdout , flush=True)
           print('\n',file=sys.stdout , flush=True)
                                
        #Now find disulfides:
        disulf_sites,disulf_pairs,sites=self.get_if_disulf(resid_list,rnums,rchain,original_sites)   
        original_sites=sites
        if self.debug:                 
           print('\n',file=sys.stdout , flush=True)
           print('after disulfide',file=sys.stdout , flush=True)
           for ss  in original_sites: print(ss,file=sys.stdout , flush=True)
           print('\n',file=sys.stdout , flush=True)                
                
        #Now add missing spaces between close residues 
        #so that we wont have clashes when we add caps
        sites,missing_residue=self.add_missing_spaces(original_sites,rnums,resid_list)
        if missing_residue: return None, None, None
        
        original_sites=self.sort_sites(sites)
        
        if self.debug:                
           print('\n',file=sys.stdout , flush=True)
           print('after adding spaces',file=sys.stdout , flush=True)
           for ss  in sites: 
               print(ss,file=sys.stdout , flush=True)
           print('\n',file=sys.stdout , flush=True)                
              
        r_indices=[] 
        include_site_idx=[]
        new_sites=[]
        for j,x in enumerate(original_sites):       
            _a=int(x[0]) #resnum of site
            _b=x[1] #chain of site

            #find our index within the structure we parsed
            nidx=[i for i,x in enumerate(rnums) if (rchain[i]==_b and x==_a)]
            r_indices.append(nidx[0])
            _rno=rnums[nidx[0]]
            _rch=rchain[nidx[0]]
            _rname=rnames[nidx[0]]
            chklist=[_rname,str(_rno),_rch]
            include_site_idx.append(chklist)

        if self.debug:                 
           print('\n',file=sys.stdout , flush=True)
           print('final resids',file=sys.stdout , flush=True)
           for ss  in include_site_idx: print(ss,file=sys.stdout , flush=True)
           print('\n',file=sys.stdout , flush=True)             

        return r_indices,include_site_idx,disulf_pairs              
                                                  
    def extract(self):
  
       _odir1=None
       
       if(self.protonate): 
          charge_dict=dict()
          charge_dict_min=dict()
       
       
       #To make sure we do not run same 
       #pdb multiple times if we have it already
       finished_list=[]
       
       #has issues with openeye 
       #such as heavy atoms too close
       #finished_list.extend(['3kw4'])
       
       #issues with initial structure
       #eg. 3t29 -> sequence is 215-216-217- missing -219-220
       #            but 217 and 219 are bonded in the structure
       finished_list.extend(['2b7d','3t29','3uuz','5zah'])  
       
       #pymol had problems such as residue numner -2
       #finished_list.extend(['4du8','5nif']) 
       #finished_list.extend(['5nif']) 

       if(os.path.exists('finished_list.txt')):
            file = open('finished_list.txt', "r")
            lines = file.readlines()
            file.close()
            for l in lines: finished_list.append(l.strip())
                   
       elif(os.path.exists('substructures/') and 
            not os.path.exists('finished_list.txt')):
            
            subdir='substructures/'
            finfiles=glob.glob(subdir+'*.pdb')
            for finfile in finfiles:
                f=finfile.split('/')[-1].split('.')[0].split('_')[0]
                if f not in finished_list: finished_list.append(f)
                
            with open('finished_list.txt', 'w') as tfile:
                for f in finished_list:
                    tfile.write(tdata)               

              
       #Read covalently bound ligands. 
       #At the moment we do not care about them
       #We need to separate this from the json file actually
       #but for now we are reading from a text file
       codep=os.path.dirname(os.path.abspath(__file__))
       covlistf=os.path.join(codep,'covalent_ligands.txt')
       if(os.path.exists(covlistf)):

          file = open(covlistf, "r")
          lines2 = file.readlines()
          file.close()
          covalent_list=[]
          for l in lines2: 
              covalent_list.append(l.strip())
       
          finished_list.extend(covalent_list)
       
       problem_cases=[]
              
       for k,v in self.json_data.items():
          pdbid=k  #keys are pdb ids  
          if(self.input_type=='cif'): 
             inpdbfile=os.path.join(self.pdbpath,pdbid+".cif")
          else:
             inpdbfile=os.path.join(self.pdbpath,pdbid+".pdb")
             
          if self.debug:
             print('%s'%('='*70),file=sys.stdout , flush=True)
             
          print("PDBID: %s"%(pdbid),file=sys.stdout , flush=True)
          

          
          if(os.path.exists(inpdbfile) and pdbid not in finished_list):
             
             if(self.input_type=='cif'):
                # Parse the mmCIF file
                parser=biopython_tools(pdbid,pdbpath=self.pdbpath,save2pdb=True)
                structure=parser.parse_mmcif()
             else:
                # Parse the PDB file
                parser=biopython_tools(pdbid,pdbpath=self.pdbpath,save2pdb=False)
                structure=parser.parse_pdb()
                                   
             res_reader=biopython_tools(structure)
             resids,resid_list,rnames,rchain,rnums=res_reader.get_resid_info()

             sites_in_struct=[ rnames[i]+'_'+str(r)+'_'+rchain[i] for i,r in enumerate(rnums) ]
                          
             for key,val in v.items():
                #we will use pdb id and binding site name for our output mmcif file
                site_name=key
                
                ligname=site_name.split('_')[0]
                iscovalent=False
                if(self.input_type=='cif'):
                   iscovalent=check_covalent(self.pdbpath+'/'+pdbid+'.cif',ligname)
                   if(iscovalent):
                      print(' Ligand %s is covalently bound. Skipping site %s.'%(ligname,site_name),file=sys.stdout , flush=True)
               
                if(not iscovalent):
                   lig_exists=True
                   if(site_name not in sites_in_struct):
                       lig_exists=False
                   
                   #I dont want to extract amino-acid as organics
                   if ligname not in full_protein_residues and lig_exists:
                      
                      #ligand/ion information from json dict
                      ligno,ligch,lidx=self.get_liginfo(val,rnums,rchain) 
                      r_indices=lidx
                      
                      if self.debug: 
                         print('\n',file=sys.stdout , flush=True)
                         print('    %s\n'%("~"*50),file=sys.stdout , flush=True)
                         print('    Getting site info for: %s \n'%(key),file=sys.stdout , flush=True)
                   
                      #information from json dict for residues that interacts with the ligand above
                      _a,_b,_c=self.get_siteinfo(val,rnums,rchain,resid_list,lidx,ligname)
                      
                      if(_a is None and _b is None and _c is None): 
                         print("Missing residue in %s for site %s"%(pdbid,key),file=sys.stdout , flush=True)
                         missing_residue=True
                      
                      if(_a is not None and _b is not None and _c is not None):
                         
                         r_indices2=_a
                         include_site_idx=_b
                         disulf_pairs=_c
                         r_indices.extend(r_indices2)
                      
                      
                         #update json data if necessary
                         if( (len(r_indices)-1) != len(val['binding_site'])):
                   
                            json_sites_list=[x for j,x in enumerate(val['binding_site']) if x in include_site_idx]
                            self.json_data[k][key]['binding_site']= json_sites_list
                            self.filtered=True
                   
                         saveinp=[resid_list,r_indices,resids,structure,pdbid,site_name,self.otype,self.binding_site_pdbdir]
                         saver=biopython_tools(inputf=saveinp)
                         outf=saver.save_out()
                   
                         if self.debug:
                            tmpres=[resid_list[i] for i in r_indices]
                            for tmp in tmpres: 
                                print('      %6s %3s %5s'%(tmp.get_full_id()[3][1],tmp.get_full_id()[2],tmp.get_resname()),file=sys.stdout , flush=True)
                            print('\n',file=sys.stdout , flush=True)
                   
                         if self.protonate:
                            #print('outf',outf,file=sys.stdout , flush=True)
                            prot_prepper=prepare_protein(outf,disulfs=disulf_pairs,ligname=ligname,
                                                         outdir=self.final_outdir,
                                                         mindir=self.mindir,
                                                         substructdir=self.substructdir)
                            charges,onlylig,noligfound,have_problem,_odir1,charges_min=prot_prepper.run()
                   
                            if self.debug:
                               if(onlylig or noligfound):
                                  print('   Error handling site %s'%(site_name),file=sys.stdout , flush=True)
                            if(len(list(charge_dict.keys()))==0):
                               charge_dict=charges
                            else:
                               charge_dict.update(charges)  
                   
                            if(len(list(charge_dict_min.keys()))==0):
                               charge_dict_min=charges_min
                            else:
                               charge_dict_min.update(charges_min) 


       if self.protonate:
          if(len(charge_dict_min.keys())!=0):
             fname=self.mindir.split('/')[-1] #self.inpdb.split('/')[-1].split('.')[0]
             fileToSave=self.mindir+'/'+fname+'_charges.json'
          
             with open(fileToSave, "w") as outfile: 
                  json.dump(charge_dict_min, outfile, ensure_ascii=True, indent=4, 
                            separators=(',', ': '),sort_keys=False)
                            
       return _odir1
       
    def run(self):
       
        _odir1=self.extract()
   
        if(self.filtered): 
            new_jsonf=self.save_filtered()
            #if(os.path.exists(new_jsonf)):
            #   destf=os.path.join(self.final_outdir,new_jsonf)
            #   os.rename(new_jsonf,destf)
        
        """
        #now move directories
        srcdir=self.binding_site_pdbdir #'binding_site_pdbs'
        shutil.move(srcdir,self.final_outdir)
           
        if(_odir1 is not None):
            shutil.move(_odir1,self.final_outdir)
    
        if(self.mindir is not None):
            shutil.move(self.mindir,self.final_outdir)
    
        """    

    
    

    
    
    
    
    
    

