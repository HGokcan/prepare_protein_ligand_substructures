import sys,os,shutil
import subprocess as sp
from parmed.tools import addPDB,parmout
from parmed.amber import AmberParm

#for this to work install ambertools to conda env

class prep_w_amber():
    def __init__(self, inpdb):
                       
        self.inpdb=inpdb
 
    def pdb4amber_it(self):
       #use pdb4amber to generate initial connectivity data especially for CYX
       opdbf=self.inpdb.split('.')[0]+'_pdb4amber.pdb'
       p4amber="pdb4amber -i" + self.inpdb +" -l pdb4amber.log > "+opdbf
       p=sp.call(p4amber,shell=True) 

       os.remove('pdb4amber.log')
       os.remove('stdout_renum.txt')
       os.remove('stdout_nonprot.pdb')
       os.remove('stdout_sslink')
              
       return opdbf
    
    def tleap_it(self,opdbf):
    
       #TLEAP to add H atoms
       ff_p="source leaprc.protein.ff19SB \n"
       ff_w="source leaprc.water.tip3p \n"
       ff_small="source leaprc.gaff2 \n"
       prot="protein = loadpdb "+opdbf+" \n"
       chk="check protein \n"
       svp='saveamberparm protein P.top P.rst \n'
       lstr='quit \n'
    
       #write tleap file 
       if os.path.exists("tleap.in"): os.remove("tleap.in")
       
        
       in_file = open("tleap.in", 'a')
       in_file.write(ff_p)
       in_file.write(ff_w)
       in_file.write(ff_small)
       in_file.write(prot)
       in_file.write(chk) 
       in_file.write(svp)
       in_file.write(lstr)
       in_file.close()
    
       #run tleap
       p = sp.call('tleap -s -f tleap.in > tleap.log', shell=True)  
       
       outfiles=['P.top','P.rst']
       
       #if(not os.path.exists('P.rst')): os.rename('tleap.log',opdbf.split('.')[0]+'_tleap.log')
       if(not os.path.exists('P.rst')): shutil.move('tleap.log',opdbf.split('.')[0]+'_tleap.log')
       
       if os.path.exists("tleap.in"): os.remove('tleap.in')
       if os.path.exists("tleap.log"): os.remove('tleap.log') 
       if os.path.exists("leap.log"): os.remove("leap.log")
        
       if not os.path.exists('P.rst') or not os.path.exists('P.top'): 
          return []
       else:
          return outfiles   
       
    def parm_it(self,top):

        top2='protein2.top'
        parm = AmberParm(top)
        action = addPDB(parm,self.inpdb)
        action.execute()
        action = parmout(parm,top2)
        action.execute()

        if not os.path.exists(top2):
          return None
          
        return top2 
                  
    def parm_it0(self,top):
    
       top2='protein2.top'
       #parm it to add original PDB info (residue number etc) to topology
       prm1='parm '+top+' \n'
       prm2='addPDB '+self.inpdb+' \n'
       prm3='outparm '+top2+' \n'
       prm4='quit\n'

       in_file=open('parmin.in','a')
       in_file.write(prm1)
       in_file.write(prm2)
       in_file.write(prm3)
       in_file.write(prm4)
       in_file.close()
       p = sp.call('parmed -i parmin.in --logfile parmed.log', shell=True)  

       os.remove('parmin.in')
       os.remove('parmed.log') 
              
       if not os.path.exists(top2):
          return None
          
       return top2      
              
    def run(self):            

       
       opdbf=self.pdb4amber_it()

       #add missing atoms
       _o=self.tleap_it(opdbf)
       if(len(_o)==0): return False
  
       top=_o[0]  
       rst=_o[1]
       
       #add original residue numbers etc to topology
       top2=self.parm_it(top)
       if(not os.path.exists(top2)): return False
           
       #generate PDB from topology and rst files        
       apdb='ambpdb -ext -p protein2.top -c P.rst > protein.pdb'
       p=sp.call(apdb,shell=True)
       
       #os.rename('protein.pdb',self.inpdb)
       shutil.move('protein.pdb',self.inpdb)
       #print(self.inpdb,opdbf)
       
       #clean thing up
       if os.path.exists(opdbf): os.remove(opdbf) 
       os.remove('P.top')
       os.remove('P.rst')
       os.remove('protein2.top')
            
            
       return  True    

     
