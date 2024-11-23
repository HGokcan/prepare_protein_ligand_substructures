import sys,os
import json
import argparse
import textwrap
from extract_substructure import extract_substructure
from fetch_json_mmcif import fetch_json_mmcif
from settings import run_settings


if __name__ == '__main__':
    import textwrap
    import sys

    ht1=textwrap.dedent('''\
         yaml file for settings
         
         ''')
                                   
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('--config', type=str, default=None,help=ht1)
    args = parser.parse_args()
    if(args.config is None):
       print('a yaml file for calculation settings should be provided with --config yamlfile.yaml')
       sys.exit(-1)  
               
    settings=run_settings(in_config=args.config)
    settings.read()

    can_extract=True
    
    if settings.runtype=='fetch' or settings.runtype=='site':
       #only testing now, this should be done by infile 
       #pdbids=['5fgk','148l','154l','1bir']
       pdbids=[]
       if(os.path.exists(settings.infile)):

          file = open(settings.infile, "r")
          lines = file.readlines()
          file.close()
          for l in lines: 
              p=l.strip().split(',')
              pdbids.extend(p)

          fetcher=fetch_json_mmcif(pdbids,
                                   pdb_outdir=settings.outpdbdir,
                                   json_out=settings.outjson,
                                   moltype=settings.cctype)
             
          binding_sites,settings.injson=fetcher.run()
          inpath=settings.outpdbdir #outpdbdir
          settings.intype='cif'
          if(settings.injson is not None): can_extract=True
          else: can_extract=False
          
       else:  
          can_extract=False
          print('Cannot locate %s'%(settings.infile))  
    
    #print('can_extract',can_extract)
    if settings.runtype=='extract' or (settings.runtype=='site' and can_extract):
       
       old_stdout = sys.stdout
       log_file = open(settings.log,"w")
       sys.stdout = log_file 
    
       #print('settings.mindir',settings.mindir,file=sys.stdout , flush=True)
       #print('settings.binding_site_pdbdir',settings.binding_site_pdbdir,file=sys.stdout , flush=True)
       #print('settings.substructdir',settings.substructdir,file=sys.stdout , flush=True)
       #print('settings.outdir',settings.outdir,file=sys.stdout , flush=True)
       prepper=extract_substructure(settings.injson,
                                    inpath=settings.inpath,
                                    protonate=settings.protonate,
                                    input_type=settings.intype,
                                    mindir=settings.mindir,
                                    substructdir=settings.substructdir,
                                    binding_site_pdbdir=settings.binding_site_pdbdir,
                                    final_outdir=settings.outdir,
                                    debug=settings.debug)
       prepper.run()
 

       sys.stdout = old_stdout
       log_file.close()  
           

    if settings.runtype=='sanity':
       from sanity_and_get_pickled_data import generate_dataset
       generator=generate_dataset(settings.inpath,
                                  settings.injson,
                                  settings.outjson,
                                  print_info=False)
       generator.run()     
    

    if settings.runtype=='energy':
       from compute_energies import get_eners
       calculator=get_eners(settings.injson,
                            outf=settings.outjson,  
                            device=settings.device,
                            gpuid=settings.gpuid,
                            model=settings.model)

       calculator.run()               


    if settings.runtype=='cap':    
    
       from utils import add_ace_conn
       
       if(settings.inpdbs is not None):
          from cap_w_pymol import cap_w_pymol
          for inpdb in settings.inpdbs:
             capper=cap_w_pymol(inpdb,debug=False)
             inputFile,cap_run_success,conn,ligresnumber=capper.run()
             if(cap_run_success):  
                add_ace_conn(inputFile,connects=conn)
                print('Capped file : %s'%(inputFile))

       else:
          print('Please provide input pdb with inpdb: PDBFILE')      
    
    
    
    
    

