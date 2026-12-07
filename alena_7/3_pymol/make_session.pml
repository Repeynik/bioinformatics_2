# PyMOL: визуализация jCE-суперпозиции ESMFold (цепь A) и AlphaFold2 (цепь B)
load ../2_alignment_jCE/jCE_superposition_ESMFold_A_AF2_B.pdb, jCE_aln
hide everything
show cartoon
set cartoon_transparency, 0
bg_color white
color orange, jCE_aln and chain A
color skyblue, jCE_aln and chain B
# участки, которые jCE поставил в соответствие (из rcsb_jCE_response.json)
select aligned_ESM, chain A and resi 50-83+87-92
select aligned_AF2, chain B and resi 14-28+43-67
set cartoon_tube_radius, 0.6
show sticks, (aligned_ESM or aligned_AF2) and name CA
set stick_radius, 0.35
deselect
orient jCE_aln
set ray_opaque_background, 1
