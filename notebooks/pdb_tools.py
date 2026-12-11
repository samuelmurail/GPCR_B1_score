import os
import pdb_cpp
from pdb_cpp import rcsb, core, alignment, geom
from pdb_cpp.core import tmalign_ca


def load_pdb_assembly(pdb_id, pdb_path):
    pdb_id = pdb_id.lower()
    pdb_file_path = os.path.join(pdb_path, f"{pdb_id}-assembly1.cif")
    if not os.path.exists(pdb_file_path):
        rcsb.download_structure(
            pdb_id,
            structure="biological_assembly",
            file_format='cif',
            assembly_id=1,
            cache_dir=pdb_path,
            force_download=False)
    return pdb_cpp.Coor(pdb_file_path)


def align_coor(prot_coor, ref_coor, chain_1, chain_2):
    # Align the protein coordinates to the reference coordinates
    
    # rmsd_list, align_idx_1, align_idx_2 = core.align_seq_based(
    #     prot_coor, ref_coor, chain_1=chain_1, chain_2=chain_2
    # )

    tm = tmalign_ca(
        prot_coor,
        ref_coor,
        chain_1=chain_1,
        chain_2=chain_2,
        mm=0,
        include_transform=True,
    )

    R = tm.rotation
    t = tm.translation

    # Apply x' = R x + t to the mobile structure coordinates
    prot_coor.xyz = geom.apply_transform(prot_coor.xyz, R, t)

    # print(f"L_ali={tm.L_ali}, RMSD={tm.rmsd:.3f}, TM1={tm.TM1:.4f}, TM2={tm.TM2:.4f}")
    return tm.rmsd, tm.L_ali, tm.TM1, tm.TM2


def compute_identity(seq1, seq2, print_alignment=False):
    align_seqs = pdb_cpp.alignment.align_seq(seq1, seq2)
    if print_alignment:
        pdb_cpp.alignment.print_align_seq(align_seqs[0], align_seqs[1])
    assert len(align_seqs[0]) == len(align_seqs[1]), "Sequences must be of the same length"

    id_num = 0
    insert_num_1 = 0
    insert_num_2 = 0
    for i in range(len(align_seqs[0])):
        if align_seqs[0][i] == align_seqs[1][i]:
            id_num += 1
        elif align_seqs[0][i] == '-':
            insert_num_1 += 1
        elif align_seqs[1][i] == '-':
            insert_num_2 += 1

    identity = id_num / min(len(align_seqs[0]) - insert_num_1, len(align_seqs[1]) - insert_num_2)
    # coverage = (len(seq1) - insert_num_1) / len(seq1)
    return identity