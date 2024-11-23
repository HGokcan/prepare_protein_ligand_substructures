import sys,os
import numpy as np
import json
import pickle

import torch
from torch import nn, Tensor
from datetime import datetime
from time import perf_counter
import psutil

kcal2ev=1/23.06
hartree2ev = 27.211386245988
ev2hatree=1/hartree2ev
hartree2kcal=627.51

#####################################################################################
class get_aimnet_models():  
    def __init__(self, in_model="b973c",device='cpu',gpuid=0):
                       
        self.in_model = in_model 
        self.gpuid=gpuid
        
        if(device=='cpu'):
             batchsize=1024
             self.device=torch.device(f"{device}")
             t = int(psutil.virtual_memory().total/(batchsize**3))
             self.batchsize_atoms = batchsize * t
       
        if(device=='gpu'):
             self.device=torch.device(f"cuda:{self.gpuid}")
             self.batchsize_atoms=24576 
      
    def run(self):    

         root=os.path.dirname(os.path.abspath(__file__))
         model_path=os.path.join(root,'aimnet_models')

         if(self.in_model=='b973c'):
            model_head='aimnet2_b973c_'
         elif(self.in_model=='wb97m'):
            model_head='aimnet2_wb97m-d3_'   
         
         #load models and put them in a list
         device=self.device
         model_files=[os.path.join(model_path,model_head+str(i)+'.jpt')  for i in range(4)]
         models=[torch.jit.load(m, map_location=device) for m in model_files]

             
         return models,self.batchsize_atoms

#####################################################################################

class EnGrad_AIMNet(nn.Module):
    """Wrapper for AIMNet"""
    def __init__(self, model):
        super().__init__()
        self.module = model

    def forward(self, coord, numbers, charge):
        coord.requires_grad_(True)
        _in = dict(coord=coord, numbers=numbers, charge=charge)
        with torch.jit.optimized_execution(False):
            _out = self.module(_in)
            e = _out['energy']
            if 'disp_energy' in _out:
                e = e + _out['disp_energy']
            if 'forces' not in _out:
                g = torch.autograd.grad([e.sum()], [coord])[0]
                assert g is not None
                f = -g
            else:
                f = _out['forces']
            _partial_c= _out['charges']   
        coord.requires_grad_(False)
        
        return e.to(torch.double), f, _partial_c

#####################################################################################

class BatchInst:
    """ Instantaneous energy and force calculation for small molecules with neural network potentials."""

    def __init__(self, engrad_fn, coordinates, atomic_numbers, molecular_charge, 
                       batchsize_atoms=24576, 
                       model="AIMNET"):
        """Args
            engrad_fn: torch.nn.Module with forward signature `forward(coordinates, atomic_numbers, molecular_charge) -> energy, forces`
            coordinates: np.array for torch.Tensor of shape (B, N, 3), in Angstrom
            atomic_numbers: np.array for torch.Tensor of shape (B, N)
            molecular_charge: np.array for torch.Tensor of shape (B, )
                where B is number for molecules, and N is number of atoms in the molecules.
            batchsize_atoms: will always try to run NNP model in batches. Batch size would be calculates as `floor(batchsize_atoms/(B*N))`
        """
        
        self.engrad_fn = engrad_fn
        device = next(engrad_fn.parameters()).device
        # convert input data to tensors and place on device
        self.data = dict(coord=coordinates, numbers=atomic_numbers, charge=molecular_charge)
        for k, v in self.data.items():
            self.data[k] = torch.from_numpy(v).to(device)
        # AIMNet does this internally. To be safe, convert to right dtype for ANI 
        self.data['coord'] = self.data['coord'].to(torch.float32)
        self.data['numbers'] = self.data['numbers'].to(torch.long)
        self.data['charge'] = self.data['charge'].to(torch.float32)  # yup, charge could be non-integer. But it must not be.
        self._natom = self.data['numbers'].shape[1]
        self.batchsize_atoms = batchsize_atoms
        # init masks for molecules
        self.mask = torch.ones_like(self.data['charge'], dtype=torch.bool)

        self.model=model
        
    def _calc_engrad(self, mask):
        _n = (mask.sum() * self._natom).item()
        if _n > self.batchsize_atoms:
            # evaluate model on batches
            #e, f = [], []
            e, f, pc = [], [], []
            _idx = torch.where(mask)[0]
            for batch_idx in _idx.split(int(np.ceil(self.batchsize_atoms / self._natom))):
                _inp = (self.data[k][batch_idx] for k in ('coord', 'numbers', 'charge'))
                _e, _f, _pc = self.engrad_fn(*_inp)
                e.append(_e)
                f.append(_f)
                pc.append(_pc)
            e = torch.cat(e)
            f = torch.cat(f)   
            pc= torch.cat(pc)
        else:
            # we can do all at once
            _inp = (self.data[k][mask] for k in ('coord', 'numbers', 'charge'))
            e, f,pc = self.engrad_fn(*_inp)
            
        return e, f,pc        

    def run(self):     
        if(self.model=="AIMNET"):
          with torch.enable_grad():
              e, f, partial_c = self._calc_engrad(self.mask)
        else:
          partial_c=torch.full_like(self.data['numbers'], 0.0, dtype=torch.float64)
          with torch.enable_grad():
              e, f = self._calc_engrad(self.mask)

        e = e.detach().cpu().numpy() * 23.06
        f = f.detach().cpu().numpy()
        partial_c = partial_c.detach().cpu().numpy()  
                                                
        return e,f,partial_c
           
#####################################################################################

class get_molecules():

    def __init__(self,inpickle):

       self.pf=inpickle
       with open(self.pf, 'rb') as handle:
           self.moldata = pickle.load(handle)

    def get_charges(self):       

       ligand_charges=[v['ligand']['charge'] for k,v in  self.moldata.items()]
       protein_charges=[v['protein']['charge'] for k,v in  self.moldata.items()]
       complex_charges=[c+ligand_charges[i] for i,c in enumerate(protein_charges)]

       return np.array(ligand_charges), np.array(protein_charges), np.array(complex_charges)
       
    def get_numbers(self):       

       ligand_numbers=[v['ligand']['atomic_numbers'] for k,v in  self.moldata.items()]
       protein_numbers=[v['protein']['atomic_numbers'] for k,v in  self.moldata.items()]
       
       #prepare complex numbers by simply appending
       complex_numbers=[]
       for i,nums in enumerate(protein_numbers):
           a=[c for c in nums]
           a.extend(ligand_numbers[i])
           complex_numbers.append(a)
       
       return ligand_numbers, protein_numbers, complex_numbers
              
    def get_coord(self):       

       ligand_coords=[v['ligand']['coord'] for k,v in  self.moldata.items()]
       protein_coords=[v['protein']['coord'] for k,v in  self.moldata.items()]
       complex_coords=[]
       #prepare complex coordinates by simply appending
       for i,crd in enumerate(protein_coords):
           a=[c for c in crd]
           a.extend(ligand_coords[i])
           complex_coords.append(a)
       
       return ligand_coords, protein_coords, complex_coords

    def padding_species(self,lists, pad_value=-1):
        lengths = [len(lst) for lst in lists]
        max_length = max(lengths)
        pad_length = [max_length - len(lst) for lst in lists]
        assert (len(pad_length) == len(lists))

        lists_padded = []
        for i in range(len(pad_length)):
            lst_i = lists[i]
            pad_i = [pad_value for _ in range(pad_length[i])]
            lst_i_padded = lst_i + pad_i
            lists_padded.append(lst_i_padded)
        return lists_padded
    
    def padding_coords(self,lists, pad_value=0.0):
        lengths = [len(lst) for lst in lists]
        max_length = max(lengths)
        pad_length = [max_length - len(lst) for lst in lists]
        assert (len(pad_length) == len(lists))

        lists_padded = []
        for i in range(len(pad_length)):
            lst_i = lists[i]
            pad_i = [(pad_value, pad_value, pad_value) for _ in range(pad_length[i])]
            lst_i_padded = lst_i + pad_i
            lists_padded.append(lst_i_padded)
        return lists_padded
    
    def pad_arrays(self,mols_coords,mols_numbers):
       
      if(len(set(len(crd) for crd in mols_coords)) !=1):
         #from auto3d
         coord_padded = self.padding_coords(mols_coords, 0)
         numbers_padded = self.padding_species(mols_numbers, 0)
                     
         _mols_coords=np.array(coord_padded)
         _mols_numbers=np.array(numbers_padded)

      else:
         _mols_coords=np.array(mols_coords)
         _mols_numbers=np.array(mols_numbers)
      
      return _mols_coords,_mols_numbers
      
         
    def run(self):
    
        ligand_coords, protein_coords, complex_coords=self.get_coord()
        ligand_numbers, protein_numbers, complex_numbers=self.get_numbers()
        ligand_charges, protein_charges, complex_charges=self.get_charges()
        
        #we need to pad arrays in case they dont have the same size (different number of atoms)
        ligand_coords_padded,ligand_numbers_padded=self.pad_arrays(ligand_coords,ligand_numbers)
        protein_coords_padded,protein_numbers_padded=self.pad_arrays(protein_coords,protein_numbers)
        complex_coords_padded,complex_numbers_padded=self.pad_arrays(complex_coords,complex_numbers)
        
        ligand_arrs=[ligand_coords_padded,ligand_numbers_padded,ligand_charges]
        protein_arrs=[protein_coords_padded,protein_numbers_padded,protein_charges]
        complex_arrs=[complex_coords_padded,complex_numbers_padded,complex_charges]
        
        return ligand_arrs,protein_arrs,complex_arrs
                
#####################################################################################
        
class batched_instantatenous(object):
    def __init__(self, in_f,  
                       batchsize_atoms=24576,
                       in_models=[],
                       model_name=None):
                       
        self.in_f = in_f
        self.batchsize_atoms=batchsize_atoms
        self.in_models=in_models
        self.model_name=model_name
        self.engrad_fn_list=[]
        with open(self.in_f, 'rb') as handle:
           self.moldata = pickle.load(handle)
     
    def update_moldata(self,ligand_e,protein_e,complex_e,key,i):
    
        idx=0
        
        for k,v in self.moldata.items():

            v['ligand'][key]=ligand_e[idx]*kcal2ev*ev2hatree
            v['protein'][key]=protein_e[idx]*kcal2ev*ev2hatree
            
            if('complex' not in v.keys()):
               self.moldata[k]['complex']=dict()
            self.moldata[k]['complex'][key]=complex_e[idx]*kcal2ev*ev2hatree
            
            if('interaction' not in v.keys()):
               self.moldata[k]['interaction']=dict()
            einter=complex_e[idx]*kcal2ev*ev2hatree-((protein_e[idx]*kcal2ev*ev2hatree)+(ligand_e[idx]*kcal2ev*ev2hatree))   
            self.moldata[k]['interaction'][key]=einter
  
            #compute standard deviation
            if(i==len(self.engrad_fn_list)-1):
               ekeys=["E"+str(j) for j in range(len(self.engrad_fn_list))]
               
               _d=[v['ligand'][k] for k in ekeys]
               v['ligand']['std_kcal']=np.std(_d)*hartree2kcal
               
               _d=[v['protein'][k] for k in ekeys]
               v['protein']['std_kcal']=np.std(_d)*hartree2kcal
                              
               _d=[v['complex'][k] for k in ekeys]
               v['complex']['std_kcal']=np.std(_d)*hartree2kcal 
               
               _d=[v['interaction'][k] for k in ekeys]
               v['interaction']['std_kcal']=np.std(_d)*hartree2kcal                                
               
            idx=idx+1      
             
    def run(self):
    
        if(len(self.in_models)==0):
           if(self.model_name is None):
              print('Please provide which model you want. b973c or wb97m')
              sys.exit(-1)
           else:   
              model_reader=get_aimnet_models(in_model=self.model_name)
              self.in_models,self.batchsize_atoms=model_reader.run()
        
        for m in self.in_models:
            for p in m.parameters(): p.requires_grad_(False)
            engrad_fn = EnGrad_AIMNet(m)
            self.engrad_fn_list.append(engrad_fn)
                           
        
        # read all molecules from pickle/json dict
        generator=get_molecules(self.in_f)
        ligand_arrs,protein_arrs,complex_arrs=generator.run()
        
        ligand_coords=ligand_arrs[0]
        ligand_numbers=ligand_arrs[1]
        ligand_charges=ligand_arrs[2]
        
        protein_coords=protein_arrs[0]
        protein_numbers=protein_arrs[1]
        protein_charges=protein_arrs[2]
        
        complex_coords=complex_arrs[0]
        complex_numbers=complex_arrs[1]
        complex_charges=complex_arrs[2]            
        
        
        #We will compute energies for ligands, proteins, and protein-ligand complexes
        #We will loop over each model in the ensemble
        ligand_energies=[]
        protein_energies=[]
        complex_energies=[]
        for i,engrad_fn in enumerate(self.engrad_fn_list):
           #run for ligand
           instant_vals=BatchInst(engrad_fn, 
                                  ligand_coords, ligand_numbers, ligand_charges, 
                                  batchsize_atoms=self.batchsize_atoms,
                                  model="AIMNET")    
                                                      
           ligand_e,ligand_f,ligand_partial_charges=instant_vals.run()
           ligand_energies.append(ligand_e)
        
           #run for protein
           instant_vals=BatchInst(engrad_fn, 
                                  protein_coords, protein_numbers, protein_charges, 
                                  batchsize_atoms=self.batchsize_atoms,
                                  model="AIMNET")       
                                                   
           protein_e,protein_f,protein_partial_charges=instant_vals.run()
           protein_energies.append(protein_e)
        
           #run for complex
           instant_vals=BatchInst(engrad_fn, 
                                  complex_coords, complex_numbers, complex_charges, 
                                  batchsize_atoms=self.batchsize_atoms,
                                  model="AIMNET")    
                                                      
           complex_e,complex_f,complex_partial_charges=instant_vals.run()
           complex_energies.append(complex_e)
           
           key="E"+str(i)
           self.update_moldata(ligand_e,protein_e,complex_e,key,i)
         
        return  self.moldata
        
#####################################################################################

class get_eners():
    def __init__(self, in_f,
                       outf=None,  
                       device='cpu',
                       gpuid=0,
                       model='b973c'):
                       
        self.in_f = in_f
        self.model=model
        self.device=device
        self.gpuid=gpuid
        self.outf=outf
        if(outf is None):
           self.in_f.split('.')[0]+'_'+model+self.in_f.split('.')[-1]
        
    def save_json(self,_dict):     
       with open(self.outf, "w") as outfile: 
            json.dump(_dict, outfile, ensure_ascii=True, indent=4, 
                      separators=(',', ': '),sort_keys=False)
                            
    def save_pickle(self,_dict):
       with open(self.outf, 'wb') as handle:
            pickle.dump(_dict, handle, protocol=pickle.HIGHEST_PROTOCOL)
                   
                           
    def run(self):

        model_reader=get_aimnet_models(in_model=self.model, 
                                       device=self.device,
                                       gpuid=self.gpuid)
                                       
        models,batchsize_atoms=model_reader.run()

        calculator=batched_instantatenous(self.in_f,  
                                          batchsize_atoms=batchsize_atoms,
                                          in_models=models,
                                          model_name=self.model)         
        moldata=calculator.run()
        
        if(self.outf.split('.')[-1]=='json'):
           self.save_json(moldata)
        
        if(self.outf.split('.')[-1]=='pickle'):
           self.save_pickle(moldata)                                                    












    
  
