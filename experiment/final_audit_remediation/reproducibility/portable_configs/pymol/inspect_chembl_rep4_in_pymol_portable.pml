# Run PyMOL from the repository root directory (relative paths, OS-portable)
# PyMOL script to inspect the 4 representative Option C BACE1 candidates in 5HU1 (closed) and 4DJV (open)
load ./experiment/docking_prep/receptors/5HU1_ASP93m_ASP289H.pdb, rec_5HU1_closed
load ./experiment/docking_prep/receptors/4DJV_aligned_ASP93H_ASP289m.pdb, rec_4DJV_open
hide everything
show cartoon, rec_5HU1_closed or rec_4DJV_open
color slate, rec_5HU1_closed
color wheat, rec_4DJV_open
set cartoon_transparency, 0.45
select cat_asp_5hu1, rec_5HU1_closed and resi 93+289
select flap_tyr_5hu1, rec_5HU1_closed and resi 132
select flap_tyr_4djv, rec_4DJV_open and resi 132
show sticks, cat_asp_5hu1 or flap_tyr_5hu1 or flap_tyr_4djv
color tv_blue, flap_tyr_5hu1
color tv_orange, flap_tyr_4djv
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL6193479_5HU1.sdf, CHEMBL6193479_5HU1
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL6193479_4DJV.sdf, CHEMBL6193479_4DJV
show sticks, CHEMBL6193479_5HU1 or CHEMBL6193479_4DJV
util.cbab CHEMBL6193479_5HU1
util.cbao CHEMBL6193479_4DJV
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL4209360_5HU1.sdf, CHEMBL4209360_5HU1
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL4209360_4DJV.sdf, CHEMBL4209360_4DJV
show sticks, CHEMBL4209360_5HU1 or CHEMBL4209360_4DJV
util.cbab CHEMBL4209360_5HU1
util.cbao CHEMBL4209360_4DJV
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL5925403_5HU1.sdf, CHEMBL5925403_5HU1
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL5925403_4DJV.sdf, CHEMBL5925403_4DJV
show sticks, CHEMBL5925403_5HU1 or CHEMBL5925403_4DJV
util.cbab CHEMBL5925403_5HU1
util.cbao CHEMBL5925403_4DJV
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL3965121_5HU1.sdf, CHEMBL3965121_5HU1
load ./experiment/final_candidates_optionC/poses/per_compound/CHEMBL3965121_4DJV.sdf, CHEMBL3965121_4DJV
show sticks, CHEMBL3965121_5HU1 or CHEMBL3965121_4DJV
util.cbab CHEMBL3965121_5HU1
util.cbao CHEMBL3965121_4DJV
zoom cat_asp_5hu1, 8
bg_color white
set ray_opaque_background, on
