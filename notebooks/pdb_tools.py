import os
import sys
import re
from tqdm import tqdm
import inspect

import pdb_cpp
from pdb_cpp import rcsb, core, alignment, geom
from pdb_cpp.core import tmalign_ca

_ENTRY_METADATA_FIELDS = [
    "rcsb_accession_info.initial_release_date",
    "rcsb_entry_info.resolution_combined",
    "rcsb_entry_info.experimental_method",
    "exptl.method",
    "polymer_entities.rcsb_polymer_entity_container_identifiers.asym_ids",
    "polymer_entities.rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name",
    "polymer_entities.rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
    "polymer_entities.entity_poly.rcsb_entity_polymer_type",
    "polymer_entities.entity_poly.pdbx_seq_one_letter_code",
]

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
    """Identity of seq1 to the reference seq2, normalised by the REFERENCE length.

    Normalising by min(len(seq1), len(seq2)) lets a short chain that happens to match a
    subsequence of the reference score near 1.0: an 11-residue peptide outscored the
    receptor chain for 7KNU, and four 49-residue chains outscored it for 6E3Y/6UUN/
    6UUS/6UVA. Dividing by the reference length makes the score a coverage-weighted
    identity, so a fragment can never beat a full-length receptor chain.
    """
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

    identity = id_num / (len(align_seqs[1]) - insert_num_2)
    # coverage = (len(seq1) - insert_num_1) / len(seq1)
    return identity



def _resolve_response(response):
    """rcsbapi returns a coroutine in Jupyter on Python 3.14+; run it off the notebook's event loop."""
    if not inspect.isawaitable(response):
        return response

    async def _await():
        return await response

    with ThreadPoolExecutor(max_workers=1) as executor:
        return executor.submit(asyncio.run, _await()).result()


def _entry_data_from_record(data):
    resolution = data.get("rcsb_entry_info", {}).get("resolution_combined") or []
    methods = data.get("exptl", [])
    metadata = {
        "release_date": data.get("rcsb_accession_info", {}).get("initial_release_date"),
        "resolution": resolution[0] if resolution else None,
        "method": methods[0].get("method") if methods else data.get("rcsb_entry_info", {}).get("experimental_method"),
    }
    chains = {}
    for entity in data.get("polymer_entities", []):
        polymer = entity.get("entity_poly", {})
        identifiers = entity.get("rcsb_polymer_entity_container_identifiers", {})
        reference_sequences = identifiers.get("reference_sequence_identifiers") or []
        uniprot_ids = [
            reference.get("database_accession")
            for reference in reference_sequences
            if (reference.get("database_name") or "").lower() == "uniprot"
            and reference.get("database_accession")
        ]
        sequence = polymer.get("pdbx_seq_one_letter_code", "")
        sequence_length_aa = len(re.findall(r"\([^)]*\)|[A-Z]", sequence))
        polymer_type = polymer.get("rcsb_entity_polymer_type", "")
        has_non_canonical_residues = (
            polymer_type.lower() == "protein"
            and bool(re.search(r"\([^)]*\)", sequence))
        )
        for asym_id in identifiers.get("asym_ids", []):
            chains[asym_id] = {
                "chain_type": 5 if polymer_type.lower() == "protein" else 7,
                "polymer_type": polymer_type,
                "entity_id": str(identifiers.get("entity_id", "")),
                "uniprot_ids": uniprot_ids,
                "sequence_length_aa": sequence_length_aa,
                "has_non_canonical_residues": has_non_canonical_residues,
                "unprocessed_entity_non_canonical_sequence": sequence,
            }
    return metadata, chains


def fetch_entry_data(pdb_ids, batch_size=250):
    """Fetch entry metadata and polymer sequences in bounded RCSB GraphQL batches."""
    from rcsbapi.data import DataQuery

    results = {}
    batches = [
        [str(pdb_id).upper() for pdb_id in pdb_ids[start : start + batch_size]]
        for start in range(0, len(pdb_ids), batch_size)
    ]
    batch_iterator = tqdm(
        batches,
        desc="Fetching RCSB metadata",
        unit="batch",
        file=sys.stderr,
        disable=False,
        mininterval=0,
        miniters=1,
    )

    for batch in batch_iterator:
        response = _resolve_response(DataQuery(
            input_type="entries",
            input_ids=batch,
            return_data_list=_ENTRY_METADATA_FIELDS,
        ).exec(batch_size=batch_size))
        for entry in response.get("data", {}).get("entries", []):
            pdb_id = entry.get("rcsb_id")
            if pdb_id:
                results[pdb_id.upper()] = _entry_data_from_record(entry)
    return results
