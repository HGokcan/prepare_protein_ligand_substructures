cd extract_test

#from cif file
python ../../prep_src/get_substructures.py --config extract_from_cif.yaml
#from pdb file
python ../../prep_src/get_substructures.py --config extract_from_pdb.yaml
cd ../

cd capping_test

python ../../prep_src/get_substructures.py --config cap_single.yaml
python ../../prep_src/get_substructures.py --config cap_multiple.yaml
cd ../

cd fetch_test/

python ../../prep_src/get_substructures.py --config fetch.yaml

cd ../

cd fetch_and_extract_test

python ../../prep_src/get_substructures.py --config fetch_and_extract.yaml

cd ../

cd sanity_and_get_dataset

python ../../prep_src/get_substructures.py --config sanity_and_get_json.yaml
python ../../prep_src/get_substructures.py --config sanity_and_get_pickle.yaml

cd ../

