import sys,os
import numpy as np
import yaml

import warnings
warnings.filterwarnings("ignore")


class run_settings():
    def __init__(self, in_config=None):
    
        self.config=in_config
        self.runtype='extract'
        self.intype='cif' 
    
        self.inpath='mmcif_files'
        
        self.injson=None
        self.outdir='final_substructures'
        self.protonate=True
        self.debug=False

        self.infile='pdbids.txt'
        self.cctype='organic'
        self.ojson='binding_sites.json'
        self.outpdbdir='mmcif_files'
        self.log='get_subs.log'
        self.inpdbs=None
        self.mindir='minimized_fragments'
        self.model='b973c'
        self.device='cpu'
        self.gpuid=0
        
        self.inpath=os.getcwd()


    def read(self):

        if(self.config is None):
           print('YOU SHOULD PROVIDE A CONFIG FILE', file=sys.stdout , flush=True)
           print('EXITING THE PROGRAM...', file=sys.stdout , flush=True)
           sys.exit(-1)
           
        config = yaml.load(open(self.config).read(), Loader=yaml.SafeLoader)

        if('runtype' in config.keys()): self.runtype=config['runtype']      
        #print(self.runtype) 
        if('intype' in config.keys()): self.intype=config['intype']    
        if('indir' in config.keys()): self.inpath=config['indir']                   
        if('injson' in config.keys()): self.injson=config['injson']          
               
        if('protonate' in config.keys()): self.protonate=config['protonate']         
        if('debug' in config.keys()): self.debug=config['debug']        
        if('infile' in config.keys()): self.infile=config['infile']          
        if('cctype' in config.keys()): self.cctype=config['cctype']       
        if('outjson' in config.keys()): self.outjson=config['outjson']
        if('outpdbdir' in config.keys()): self.outpdbdir=config['outpdbdir']
        if('logfile' in config.keys()): self.log=config['logfile']
        
        
        if('outdir' in config.keys()): self.outdir=config['outdir']  
        if('mindir' in config.keys()): 
           mindir=config['mindir']
        else:
           mindir='minimized_fragments'   
        self.mindir=os.path.join(self.outdir,mindir)
                   
        if('substructdir' in config.keys()): 
           substructdir=config['substructdir']
        else:
           substructdir='substructures'   
        self.substructdir=os.path.join(self.outdir,substructdir)
        
        if('binding_site_pdbs' in config.keys()): 
           binding_site_pdbdir=config['binding_site_pdbs']
        else:
           binding_site_pdbdir='binding_site_pdbs'   
        self.binding_site_pdbdir=os.path.join(self.outdir,binding_site_pdbdir)
        
                
        if('inpath' in config.keys()): self.inpath=config['inpath']
        if('model' in config.keys()): self.model=config['model']
        if('device' in config.keys()): self.device=config['device']           
        if('gpuid' in config.keys()): self.gpuid=int(float(config['gpuid']))
                           
        if('inpdb' in config.keys()): 
           pdbs=config['inpdb']
           if(type(pdbs)==str): self.inpdbs=[pdbs]
           else: self.inpdbs=list(pdbs)   
           #pdbs=list(config['inpdb'])
           #self.inpdbs=list(config['inpdb'])
           #print(self.inpdbs)

                
  
 



