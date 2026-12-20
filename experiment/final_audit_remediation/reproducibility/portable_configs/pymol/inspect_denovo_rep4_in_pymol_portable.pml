# Run PyMOL from the repository root directory (relative paths, OS-portable)
# PyMOL 3D inspection script for 4 representative REINVENT4 Novel Tier C1 BACE1 inhibitors
load ./experiment/docking_prep/receptors/5HU1_ASP93m_ASP289H.pdb, rec_5HU1
load ./experiment/docking_prep/receptors/4DJV_aligned_ASP93H_ASP289m.pdb, rec_4DJV
hide everything; show cartoon, rec_5HU1 rec_4DJV
color gray80, rec_5HU1; color palecyan, rec_4DJV
show sticks, (rec_5HU1 or rec_4DJV) and resi 93+289+132
color tv_red, resi 93+289 and name OD*
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_21483_5HU1.sdf, DENOVO_21483_5HU1
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_21483_4DJV.sdf, DENOVO_21483_4DJV
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_19966_5HU1.sdf, DENOVO_19966_5HU1
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_19966_4DJV.sdf, DENOVO_19966_4DJV
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_18642_5HU1.sdf, DENOVO_18642_5HU1
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_18642_4DJV.sdf, DENOVO_18642_4DJV
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_21341_5HU1.sdf, DENOVO_21341_5HU1
load ./experiment/reinvent4_expansion/final_denovo_optionC/poses/per_compound/DENOVO_21341_4DJV.sdf, DENOVO_21341_4DJV
zoom resi 93+289, 10
