cd extract_test

python ../../prep_src/get_substructures.py --intype cif --json test.json --indir mmcif_files \
       --outdir cif_extract_final_results --log extract_from_cif.log
python ../../prep_src/get_substructures.py --intype pdb --json test.json --indir pdb_files \
       --outdir pdb_extract_final_results --log extract_from_pdb.log

cd ../

cd capping_test

python ../../prep_src/get_substructures.py --run cap --inpdb 1bir.pdb
python ../../prep_src/get_substructures.py --run cap --inpdb 1bir_2GP_106_A.pdb
python ../../prep_src/get_substructures.py --run cap --inpdb 3lau_OFI_1_A.pdb

cd ../

cd fetch_test/

python ../../prep_src/get_substructures.py --run fetch --infile pdbids.txt \
       --opdbdir mmcif_files --ojson sites.json --cctype organic

cd ../

cd fetch_and_extract_test

python ../../prep_src/get_substructures.py --run site --infile pdbids.txt \
       --opdbdir mmcif_files --ojson sites.json --cctype organic \
       --outdir cif_extract_final_results --log extract_from_cif.log

cd ../

