import sys,os
import json
import argparse
import textwrap
from extract_substructure import extract_substructure
from fetch_json_mmcif import fetch_json_mmcif

""" 
if(sys.argv[1]=='-h'):
    print('\n')
    print('Run as python prepare_substructures.py example.json mmcif_files')
    print('example.json: contains dictionary of binding sites')
    print('mmcif_files : directory containing cif files for keys in example.json')
    print('\n')
else:    
   injson=sys.argv[1]
   if(len(sys.argv)<3):
      print('\n')
      print('please provide directory path for cif files')
      print('\n')
      sys.exit(-1)
      
   inpath=sys.argv[2]

   prepper=extract_substructure(injson,inpath=inpath,protonate=True,debug=False)
   prepper.run()
    
"""
if __name__ == '__main__':
    #https://github.com/derekeder/csv-to-html-table
    import textwrap
    import sys

              
    ht1=textwrap.dedent('''\
         Run type. 
         Default is  : extract 
         Can be also : cap
         
         ''')

    ht2=textwrap.dedent('''\
         Input type for crystal. 
         Default is cif
         Later will include pdb  
         
         These files should not include unnatural amino acids
                
         ''')

    ht3=textwrap.dedent('''\
         Input directory containing crystal structures
         Default is mmcif_files
                         
         ''')
         
    ht4=textwrap.dedent('''\
         Output directory 
         Default is final_substructures
                         
         ''')
                  
    ht5=textwrap.dedent('''\
         json file containing dictionary for binding sites 
         in the form of 
            {
               "PDB_ID": {
                   "BINDING_SITE_MOLECULE": {
                       "summary": {
                           "resid_no": "RES_NUMBER",
                           "resid_chain": "CHIAN"
                       },
                       "binding_site": [
                           [
                               "RES_NAME1",
                               "RES_NUMBER",
                               "CHAIN"
                           ],
                           [
                               "RES_NAME2",
                               "RES_NUMBER",
                               "CHAIN"
                           ]
                   }
               }                
            }

         BINDING_SITE_MOLECULE is the ligand. 
         This ligand should not be covalently bound.
         
         binding_site is the residues interacting with this ligand.
         It should not include any unnatural amino acids 
         
         ''')

    ht6=textwrap.dedent('''\
         Add hydrogens. Default is True
         
         ''')

    ht7=textwrap.dedent('''\
         Input pdb/cif file when run is cap
         
         ''')
         
    ht8=textwrap.dedent('''\
         Log file. Default is get_subs.log
         
         ''')
         
         
    ht9=textwrap.dedent('''\
         Debug. Default is False
         
         ''')

                                                               
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter)
    #parser.add_argument('--how2', action='store_true',help=ht0)
    parser.add_argument('--run', type=str, default='extract',help=ht1)
    parser.add_argument('--intype', type=str, default='cif',help=ht2)
    parser.add_argument('--indir', type=str, default='mmcif_files',help=ht3)
    parser.add_argument('--outdir', type=str, default='final_substructures', help=ht4)
    parser.add_argument('--json', type=str, help=ht5)
    parser.add_argument('--protonate', action='store_false',help=ht6)
    parser.add_argument('--inpdb', type=str,default=None,help=ht7)
    
    
    parser.add_argument('--log', type=str, default='get_subs.log',help=ht8)
    parser.add_argument('--debug', action='store_true',help=ht9)
    
    parser.add_argument('--infile', type=str, default='pdbids.txt',help=ht9)
    parser.add_argument('--opdbdir', type=str, default='mmcif_files', help=ht9)
    parser.add_argument('--cctype', type=str, default='organic',help=ht9)
    parser.add_argument('--ojson', type=str, default='binding_sites.json',help=ht9)


    args = parser.parse_args()
    
    runtype=args.run
    intype=str(args.intype)
    
    inpath=args.indir
    injson=args.json
    outdir=args.outdir
    protonate=args.protonate
    debug=args.debug

    infile=args.infile 
    cctype=args.cctype
    ojson=args.ojson
    opdbdir=args.opdbdir
    can_extract=True
    
    if runtype=='fetch' or runtype=='site':
       #only testing now, this should be done by infile 
       #pdbids=['5fgk','148l','154l','1bir']
       pdbids=[]
       if(os.path.exists(infile)):

          file = open(infile, "r")
          lines = file.readlines()
          file.close()
          for l in lines: 
              p=l.strip().split(',')
              pdbids.extend(p)

          fetcher=fetch_json_mmcif(pdbids,
                                   pdb_outdir=opdbdir,
                                   json_out=ojson,
                                   moltype=cctype)
             
          binding_sites,injson=fetcher.run()
          inpath=opdbdir
          intype='cif'
          if(injson is not None): can_extract=True
          else: can_extract=False
          
       else:  
          can_extract=False
          print('Cannot locate %s'%(infile))  
    
    
    if runtype=='extract' or (runtype=='site' and can_extract):
       
       old_stdout = sys.stdout
       log_file = open(args.log,"w")
       sys.stdout = log_file 
    
       prepper=extract_substructure(injson,inpath=inpath,
                                    protonate=protonate,
                                    final_out=outdir,
                                    input_type=intype,
                                    debug=debug)
       prepper.run()
 

       sys.stdout = old_stdout
       log_file.close()  
       
    if runtype=='cap':    
       if(args.inpdb is not None):
          from cap_w_pymol import cap_w_pymol
          capper=cap_w_pymol(args.inpdb,debug=False)
          inputFile,cap_run_success=capper.run()
          print('Capped file : %s'%(inputFile))
       else:
          print('Please provide input pdb with --inpdb PDBFILE')   
    

    
    

    
    

    
    
    
    
    
    

