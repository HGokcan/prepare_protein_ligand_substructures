import sys,os,shutil
from openeye import oechem
from openeye import oespruce
#for this to work install omegatoolkit to conda env and make sure to have license

aa_charge_dict = {'ALA': 0, 'ASN': 0, 'CYS': 0, 'CYX': 0, 'CYM':-1, 
                  'GLU':-1, 'GLH': 0, 'HIS': 0, 'HIE': 0, 'HID': 0,
                  'HIP': 1, 'LEU': 0, 'MET': 0, 'PRO': 0, 'THR': 0, 
                  'TYR': 0, 'ARG': 1, 'ASP':-1, 'ASH': 0, 'GLN': 0, 
                  'GLY': 0, 'ILE': 0, 'LYS': 1, 'LYN': 0, 'PHE': 0, 
                  'SER': 0, 'TRP': 0, 'VAL': 0, 'NME': 0, 'ACE': 0}

class omega_tools():
    def __init__(self, inpdb=None, ligname=None,infnames=[],
                 cmplxdir=None,addH=False,keydir=None,
                 debug=False):
                       
        self.inpdb=inpdb
        self.debug=debug
        if(ligname is None and inpdb is not None):
           ligname=inpdb.split('/')[-1].split('_')[1]
        
        self.ligname=ligname 
        self.infnames=infnames 
        self.addH=addH
        self.keydir=keydir

        self.cmplxdir=cmplxdir 
           
            
    def prep_prot(self):

        filelist=self.inpdb.split('.')[0].split('_')
        if('capped' in filelist):
           cplxFile=self.inpdb.split('.')[0].split('_capped')[0]+'.pdb' # Only protein
           
        elif('complex' in filelist):
           cplxFile=self.inpdb.split('.')[0].split('_complex')[0]+'.pdb'
        
        if (self.keydir is not None):
           cplxFile=cplxFile.split('.')[0]+'_protein.pdb'
           
           
        aa_total_chg=None
        oe_total_chg=None
        aa_pdbchg=None
        oe_pdbchg=None
        ligchg=None
        have_problem=False
                
        onlylig=False
        noligfound=False
        
        ligFile=None

        if(self.ligname is not None and 'capped' in filelist):
           ligFile=self.inpdb.split('.')[0].split('_capped')[0]+'_ligand.sdf'  

        elif(self.ligname is not None and 'complex' in filelist):
           ligFile=self.inpdb.split('.')[0].split('_complex')[0]+'_ligand.sdf' 
           
            
        """  
        if(self.addH):
           inpdbcopy=cplxFile.split('.')[0]+'_capped_complex.pdb'
           shutil.copy(self.inpdb,inpdbcopy)
           print('omega files copy self.inpdb',inpdbcopy,file=sys.stdout , flush=True)
           
           print('omega files self.inpdb',self.inpdb,file=sys.stdout , flush=True)  
           print('omega files ligFile',ligFile,file=sys.stdout , flush=True)  
           print('omega files cplxFile',cplxFile,file=sys.stdout , flush=True)     
           print('\n',file=sys.stdout , flush=True)   
        """
                 
        altProcess = "occupancy" #itf.GetString("-alts")
        keepAlts = (altProcess != "a")
        highestOcc = (altProcess == "occupancy")
        compareAlts = (altProcess == "compare")
    
        allSites = True 
        otherModel = False 
        placeHyd = self.addH 
    
        watProcessName = "fullsearch" 
        waterProcess=oechem.OEPlaceHydrogensWaterProcessing_FullSearch
    
        standardize = True 
        badclash = 0.4 
        flipbias = 1.0 
        maxStates = 1.0e8 
        
        flavor = oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_DATA
        ims = oechem.oemolistream()
        ims.SetFlavor(oechem.OEFormat_PDB, flavor)    

        if not ims.open(self.inpdb):
            oechem.OEThrow.Fatal("Unable to open %s for reading." % self.inpdb)
    
        if not oechem.OEIs3DFormat(ims.GetFormat()):
            oechem.OEThrow.Fatal("%s is not in a 3D format." % self.inpdb)
            
        inftype = oechem.OEGetFileType(oechem.OEGetFileExtension(self.inpdb))
        if (inftype == oechem.OEFormat_PDB) and not keepAlts:
            oechem.OEThrow.Verbose("Default processing of alt locations (keep just 'A' and ' ').")

        if(self.ligname is not None):
           #print('self.ligname',self.ligname)
           sopt = oechem.OESplitMolComplexOptions(self.ligname)
    
        inmol = oechem.OEGraphMol()
        if not oechem.OEReadMolecule(ims, inmol):
            oechem.OEThrow.Fatal("Unable to read %s." % self.inpdb)
    
        ims.close()
    
        if (inmol.NumAtoms() == 0):
            oechem.OEThrow.Fatal("Input molecule %s contains no atoms." % self.inpdb)
    
        if inmol.GetTitle() == "":
            inmol.SetTitle("input mol")

        oechem.OEThrow.Verbose("Processing %s." % inmol.GetTitle())
    
        if not oechem.OEHasResidues(inmol):
            oechem.OEPerceiveResidues(inmol, oechem.OEPreserveResInfo_All)
    
        outmol = oechem.OEGraphMol()
        if allSites:
            outmol = inmol
        else:
            oechem.OEThrow.Verbose("Splitting out selected complex.")
    
            soptSiteSel = oechem.OESplitMolComplexOptions(sopt)
            soptSiteSel.SetSplitCovalent(False)  # do any cov lig splitting later
    
            frags = oechem.OEAtomBondSetVector()
            if not oechem.OEGetMolComplexFragments(frags, inmol, soptSiteSel):
                oechem.OEThrow.Fatal("Unable to fragment %s." % inmol.GetTitle())

            howManySites = oechem.OECountMolComplexSites(frags)
            if howManySites < siteNum:
                oechem.OEThrow.Warning(("Binding site count (%d) " +
                                       "less than requested site (%d) in %s.") %
                                       (howManySites, siteNum, inmol.GetTitle()))
                exit(0)

            if not oechem.OECombineMolComplexFragments(outmol, frags, soptSiteSel):
                oechem.OEThrow.Fatal("Unable to collect fragments from %s." % inmol.GetTitle())

            if (outmol.NumAtoms() == 0):
                oechem.OEThrow.Fatal("No fragments selected from %s." % inmol.GetTitle())

        if placeHyd:
            oechem.OEThrow.Verbose("Adding hydrogens to complex.")
    
            hopt = oechem.OEPlaceHydrogensOptions()
            hopt.SetAltsMustBeCompatible(compareAlts)
            hopt.SetStandardizeBondLen(standardize)
            hopt.SetWaterProcessing(waterProcess)
            hopt.SetBadClashOverlapDistance(badclash)
            hopt.SetFlipBiasScale(flipbias)
            hopt.SetMaxSubstateCutoff(maxStates)
            try:
              if self.debug:
                  details = oechem.OEPlaceHydrogensDetails()
                  if not oechem.OEPlaceHydrogens(outmol, details, hopt):
                      oechem.OEThrow.Warning("Unable to place hydrogens and get details on %s."
                                         % inmol.GetTitle())
                  oechem.OEThrow.Verbose(details.Describe())
              else:
                  if not oechem.OEPlaceHydrogens(outmol, hopt):
                      oechem.OEThrow.Warning("Unable to place hydrogens on %s." % inmol.GetTitle())
            except:
               return cplxFile,ligFile,onlylig,True
                
        oms1 = oechem.oemolostream()
        
        if not oms1.open(cplxFile):
            oechem.OEThrow.Fatal("Unable to open %s for writing." % cplxFile)
            
        if self.ligname:
            oechem.OEThrow.Verbose("Splitting ligand from complex.")

            returnAllSites = 0
    
            frags = oechem.OEAtomBondSetVector()
            if not oechem.OEGetMolComplexFragments(frags, outmol, sopt):
                oechem.OEThrow.Fatal("Unable to fragment complex from %s." % inmol.GetTitle())
    
            lfilter = sopt.GetLigandFilter()
    
            protComplex = oechem.OEGraphMol()
            if not oechem.OECombineMolComplexFragments(protComplex,
                                                   frags,
                                                   sopt,
                                                   oechem.OENotRoleSet(lfilter)):
                oechem.OEThrow.Fatal("Unable to collect complex from %s." % inmol.GetTitle())

            if (protComplex.NumAtoms() == 0):
                oechem.OEThrow.Warning("No complex identified in %s." % inmol.GetTitle())
                onlylig=True
                
            else:
                oechem.OEWriteMolecule(oms1, protComplex)

            lig = oechem.OEGraphMol()
            if not oechem.OECombineMolComplexFragments(lig, frags, sopt, lfilter):
                oechem.OEThrow.Fatal("Unable to collect ligand from %s." % inmol.GetTitle())

            if (lig.NumAtoms() == 0):
                oechem.OEThrow.Warning("No ligand identified in %s." % inmol.GetTitle())
                noligfound=True 
            else:
                oms2 = oechem.oemolostream()
                if self.ligname:
                    if not oms2.open(ligFile):
                        oechem.OEThrow.Fatal("Unable to open %s for writing." % ligFile)

                oechem.OEThrow.Verbose("Ligand: %s" % lig.GetTitle())
                oechem.OEWriteMolecule(oms2, lig)
                oms2.close()
                
                #if('complex' in filelist):
                #print('computing lig charge')
                ligchg=oechem.OENetCharge(lig)
                #print('ligchg',ligchg)
                
        else:
            if not onlylig:
                oechem.OEWriteMolecule(oms1, outmol)
    
        #print('computing charge1')
        oe_pdbchg=oechem.OENetCharge(protComplex)
        #print('oe_pdbchg',oe_pdbchg)
        aa_pdbchg=self.get_pdb_charge(protComplex)
        #print('aa_pdbchg',aa_pdbchg)
        oe_total_chg=oechem.OENetCharge(inmol)
        #print('oe_total_chg',oe_total_chg)
        
        oms1.close()
        
        if(onlylig):
           if(os.path.exists(cplxFile)): os.remove(cplxFile)
               
        if(noligfound):
           if(os.path.exists(ligFile)): os.remove(ligFile)   

        #now we are done remove temporary pdb from pymol
        #shutil.copy(self.inpdb,self.inpdb.split('.')[0]+'_after_omega.pdb')
        if(self.ligname is not None and 'capped' in filelist): 
           os.remove(self.inpdb)


        if not placeHyd:
           if(oe_pdbchg is None or oe_total_chg is None or 
              aa_pdbchg is None or ligchg is None): 
                  have_problem=True  
                  return cplxFile,ligFile,onlylig,True,None,True
           else:   
             aa_total_chg=aa_pdbchg+ligchg
             mykey=self.inpdb.split('/')[-1].split('.')[0].split('_complex')[0]
             if(self.keydir is not None):
                mykey=self.keydir+'/'+mykey
             #mykey=self.infnames[0].split('/')[-1].split('.')[0]
             x={'complex':[aa_total_chg,oe_total_chg],
                'protein':[aa_pdbchg,oe_pdbchg],
                'ligand':ligchg}

             chg_dict={mykey:x}
             #print('chg_dict',chg_dict)
             return cplxFile,ligFile,onlylig,noligfound,chg_dict,have_problem
         
        """  
        if(self.addH):
            cplxFile_copy=cplxFile.split('.')[0]+'_capped_protein_H.pdb'
            print('omega files copy cplxFile',cplxFile,file=sys.stdout , flush=True)
            shutil.copy(cplxFile,cplxFile_copy)
        """                             
        return cplxFile,ligFile,onlylig,noligfound

    def get_pdb_charge(self,oemol):
    
        ca_atoms=[atom for atom in oemol.GetAtoms() if atom.GetName().strip()=='CA']

        chg=0
        for atom in ca_atoms:
            thisRes = oechem.OEAtomGetResidue(atom)
            rname=thisRes.GetName().strip()
            chg=chg+aa_charge_dict[rname]
            
        return chg 
     
        
    def combine_pdb(self,otype='pdb'): 

       chg_dict=dict() 
       have_problem=False
        
       if(len(self.infnames)!=2):
           return chg_dict,True
       
       pdbchg=None 
       ligchg=None

       outfname=self.cmplxdir+'/'+self.infnames[0].split('/')[-1].split('.')[0]+'_complex.'+otype
       
       omol = oechem.OEGraphMol()
       for fname in self.infnames:
           ifs = oechem.oemolistream()
           if ifs.open(fname):
               for imol in ifs.GetOEGraphMols():
                   if(fname.split('/')[-1].split('.')[0].split('_')[-1]=='ligand'):
                      ligchg=oechem.OENetCharge(imol)
                      #print(fname,ligchg)
                   else:
                      #print(fname)
                      aa_pdbchg=self.get_pdb_charge(imol)
                      oe_pdbchg=oechem.OENetCharge(imol)
                      #print('charges',aa_pdbchg,oechem.OENetCharge(imol))    
                   oechem.OEAddMols(omol, imol)
           else:
               oechem.OEThrow.Warning("Unable to open %s for reading" % fname)

       ofs = oechem.oemolostream()
       if not ofs.open(outfname):
           oechem.OEThrow.Warning("Unable to open %s for writing" % outfname)

       oechem.OEWriteMolecule(ofs, omol)  

       oe_total_chg=oechem.OENetCharge(omol)
       
       
       if(aa_pdbchg is None or ligchg is None):
          if(os.path.exists(outfname)): os.remove(outfname)
          have_problem=True
          
       else:   
          aa_total_chg=aa_pdbchg+ligchg
          
          mykey=self.infnames[0].split('/')[-1].split('.')[0]
          x={'complex':[aa_total_chg,oe_total_chg],
             'protein':[aa_pdbchg,oe_pdbchg],
             'ligand':ligchg}

          chg_dict={mykey:x}
          #print('chg_dict',chg_dict)
       
       return chg_dict,have_problem    

